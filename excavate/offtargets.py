"""
GuideScan2-based off-target counting for EXCAVATE-HT

Appends, per guide, the number of genome sites at each mismatch distance (0..N) and, for 20-nt SpCas9 guides only,
the GuideScan2 specificity score. Requires the `guidescan` executable (bioconda package `guidescan`).

Assumptions:
- df has column 'gRNA'
- cas_obj has fields: pam_three_prime, pam_five_prime, is_three_prime, is_five_prime, name
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import warnings
from itertools import product
from pathlib import Path
from typing import List, Optional

import pandas as pd

# get chromosome name for column and file naming
def chrom_name_from_fasta(fasta_path: str) -> str:
    """
    Extract chromosome/contig name from first FASTA header.

    Example header:
        >chr1
        >chr1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF

    Returns:
        chr1
    """
    with open(fasta_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                # take everything after '>' up to first whitespace
                return line[1:].split()[0]

    raise ValueError(f"No FASTA header found in {fasta_path}")
# ----------------------------
# PAM expansion + target generation
# ----------------------------

def _strip_named_groups(pat: str) -> str:
    # "(?P<p0>...)" -> "..."
    return re.sub(r"\(\?P<[^>]+>([^)]+)\)", r"\1", pat)


def expand_pam_regex(pam_regex: str) -> List[str]:
    """
    Expand regex-like PAM strings into concrete PAMs.
    Supports:
      - bracket classes [ACGT], [AG], [TGC], etc.
      - literals
      - top-level | alternatives
      - named groups (?P<p0>...)
    """
    pam_regex = _strip_named_groups(pam_regex)
    alts = pam_regex.split("|")

    out = set()
    for alt in alts:
        alt = alt.strip()
        tokens: List[List[str]] = []
        i = 0
        while i < len(alt):
            if alt[i] == "[":
                j = alt.index("]", i)
                tokens.append(list(alt[i + 1 : j]))
                i = j + 1
            else:
                tokens.append([alt[i]])
                i += 1

        for tup in product(*tokens):
            out.add("".join(tup).upper())

    return sorted(out)


# ----------------------------
# GuideScan2
# ----------------------------

_INDEX_SUFFIXES = ("forward", "reverse", "gs")


def _require_guidescan() -> str:
    exe = shutil.which("guidescan")
    if exe is None:
        raise RuntimeError(
            "The 'guidescan' executable was not found on PATH. Install it with: conda install -c bioconda guidescan"
        )
    return exe


def guidescan_index_exists(prefix: str) -> bool:
    return all(os.path.exists(f"{prefix}.{s}") for s in _INDEX_SUFFIXES)


def read_index_contigs(index_prefix: str) -> dict:
    """Contig name -> length, from the plain-text <prefix>.gs file (alternating name / length lines)."""
    with open(f"{index_prefix}.gs") as f:
        lines = [l.strip() for l in f if l.strip()]
    return {lines[i]: int(lines[i + 1]) for i in range(0, len(lines) - 1, 2)}


def check_assembly_matches(index_prefix: str, chrom_name: str, chrom_length: int) -> None:
    """
    Raise if the index and the chromosome sequence look like different assemblies: the chromosome (matched by name,
    with or without 'chr') must have the same length in the index, or, if no name matches, some contig must have
    exactly that length (e.g. NC_000016.10 in the index vs chr16 in the locus).
    """
    contigs = read_index_contigs(index_prefix)
    if len(contigs) == 1:
        warnings.warn(
            "The GuideScan2 index has a single contig, so off-target counts are NOT genome-wide. "
            "Use a whole-genome index (build one with --genome_fa)."
        )
    bare = chrom_name[3:] if chrom_name.startswith("chr") else chrom_name
    for name in (chrom_name, bare, "chr" + bare):
        if name in contigs:
            if contigs[name] != chrom_length:
                raise ValueError(
                    f"Index and sequence look like different assemblies: {name} is {contigs[name]:,} bp in the "
                    f"GuideScan2 index but the sequence for {chrom_name} is {chrom_length:,} bp."
                )
            return
    if chrom_length not in contigs.values():
        raise ValueError(
            f"No contig in the GuideScan2 index has the length of the sequence for {chrom_name} "
            f"({chrom_length:,} bp); the index and sequence look like different assemblies."
        )


def ensure_guidescan_index(fasta_path: Optional[str], index_prefix: str) -> None:
    """Build a GuideScan2 index at index_prefix from fasta_path unless it already exists."""
    exe = _require_guidescan()
    if guidescan_index_exists(index_prefix):
        return
    if not fasta_path:
        raise FileNotFoundError(
            f"No GuideScan2 index found at '{index_prefix}' and no --genome_fa was given to build one."
        )
    Path(index_prefix).parent.mkdir(parents=True, exist_ok=True)
    print(f"Building GuideScan2 index from {fasta_path} (a whole human genome takes ~30 min and ~13 GB RAM)...")
    subprocess.run([exe, "index", "--index", str(index_prefix), str(fasta_path)], check=True)


def add_guidescan_offtargets(
    df: pd.DataFrame,
    cas_obj,
    index_prefix: str,
    *,
    mismatches: int = 3,
    threads: int = 4,
    tmp_dir: str = "tmp_offtargets",
    chunk_size: int = 200,
) -> pd.DataFrame:
    """
    Add offtargets_0mm..offtargets_<mismatches>mm (sites per mismatch distance, both strands; 0mm includes the
    guide's own site) and `specificity` (GuideScan2 score; added only for SpCas9 with 20-nt guides).
    """
    exe = _require_guidescan()
    tmp = Path(tmp_dir)
    tmp.mkdir(parents=True, exist_ok=True)

    pams = expand_pam_regex(cas_obj.pam_three_prime if cas_obj.is_three_prime else cas_obj.pam_five_prime)
    guides = list(dict.fromkeys(df["gRNA"]))
    counts = {g: [0] * (mismatches + 1) for g in guides}
    spec = {}

    for start in range(0, len(guides), chunk_size):
        chunk = guides[start:start + chunk_size]
        kmers, out = tmp / "kmers.csv", tmp / "guidescan_out.csv"
        with open(kmers, "w") as f:
            f.write("id,sequence,pam,chromosome,position,sense\n")
            for i, g in enumerate(chunk):
                f.write(f"{i},{g.upper()},{pams[0]},chr1,1,+\n")
        cmd = [exe, "enumerate", str(index_prefix), "-f", str(kmers), "-o", str(out), "--format", "csv",
               "--mode", "complete", "-m", str(mismatches), "-t", "-1", "--max-off-targets", "-1",
               "-n", str(threads)]
        if cas_obj.is_five_prime:
            cmd.append("--start")
        if len(pams) > 1:
            cmd += ["-a"] + pams[1:]
        subprocess.run(cmd, check=True, capture_output=True)

        for part in pd.read_csv(out, keep_default_na=False, chunksize=1_000_000,
                                usecols=["id", "match_chrm", "match_distance", "specificity"],
                                dtype={"match_chrm": str}):
            for gid, sp in part.groupby("id")["specificity"].first().items():
                spec.setdefault(chunk[int(gid)], sp)
            hit = part[part["match_chrm"] != "NA"]  # a guide with no hits is written as one NA row
            for (gid, d), n in hit.groupby(["id", "match_distance"]).size().items():
                counts[chunk[int(gid)]][int(d)] += int(n)
        kmers.unlink()
        out.unlink()
    if not any(tmp.iterdir()):  # remove the temporary folder once empty (kept if anything unexpected is left in it)
        tmp.rmdir()

    result = df.copy()
    for d in range(mismatches + 1):
        result[f"offtargets_{d}mm"] = result["gRNA"].map(lambda g: counts[g][d])
    if cas_obj.name == "SpCas9" and any(len(g) == 20 for g in guides):
        result["specificity"] = result["gRNA"].map(
            lambda g: pd.to_numeric(spec.get(g), errors="coerce") if len(g) == 20 else float("nan"))
    else:
        warnings.warn("The specificity column was not added: the GuideScan2 score only applies to SpCas9 with 20-nt guides.")

    if "present allele" in result.columns:
        ref_zero = result[result["present allele"].astype(str).str.contains("(ref)", regex=False)
                          & (result["offtargets_0mm"] == 0)]
        if len(ref_zero):
            warnings.warn(
                f"{len(ref_zero)} reference-allele guide(s) have 0 exact matches in the index, which should not happen "
                "if the index and sequence are the same assembly (unless the guide also carries another variant's "
                f"alt allele). First: {ref_zero['gRNA'].iloc[0]}"
            )
    return result
