import random
import shutil
import tempfile
from pathlib import Path

import pandas as pd
import pytest

from excavate import ap
from excavate import offtargets as ot

pytestmark = pytest.mark.skipif(shutil.which("guidescan") is None, reason="guidescan not installed")

MAX_D = 3


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def brute_force(genome, cas, guide):
    pams = set(ot.expand_pam_regex(cas.pam_three_prime if cas.is_three_prime else cas.pam_five_prime))
    n, p = len(guide), cas.pam_length
    counts = [0] * (MAX_D + 1)
    for seq in (genome, rc(genome)):
        for i in range(len(seq) - n - p + 1):
            if cas.is_three_prime:
                proto, pam = seq[i:i + n], seq[i + n:i + n + p]
            else:
                pam, proto = seq[i:i + p], seq[i + p:i + p + n]
            d = sum(a != b for a, b in zip(guide, proto))
            if pam in pams and d <= MAX_D:
                counts[d] += 1
    return counts


@pytest.mark.parametrize("cas", [ap.SpCas9, ap.SpCas9_NG, ap.SaCas9, ap.enAsCas12a])
def test_counts_match_brute_force(cas):
    rng = random.Random(cas.name)
    genome = [rng.choice("ACGT") for _ in range(5000)]
    guide = "".join(rng.choice("ACGT") for _ in range(20))
    pam = ot.expand_pam_regex(cas.pam_three_prime if cas.is_three_prime else cas.pam_five_prime)[0]
    mutated = list(guide)
    mutated[3] = "A" if guide[3] != "A" else "C"
    for pos, proto in ((500, guide), (2000, "".join(mutated))):  # exact site and a 1-mismatch site
        site = proto + pam if cas.is_three_prime else pam + proto
        genome[pos:pos + len(site)] = site
    genome = "".join(genome)

    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        fa = d / "genome.fa"
        fa.write_text(f">chr1\n{genome}\n")
        prefix = str(d / "idx" / "toy")
        ot.ensure_guidescan_index(str(fa), prefix)
        out = ot.add_guidescan_offtargets(pd.DataFrame({"gRNA": [guide.lower()]}), cas, prefix,
                                          mismatches=MAX_D, threads=1, tmp_dir=str(d / "tmp"))

    got = [int(out[f"offtargets_{k}mm"].iloc[0]) for k in range(MAX_D + 1)]
    assert got == brute_force(genome, cas, guide)
    assert got[0] >= 1 and got[1] >= 1
    assert ("specificity" in out.columns) == (cas.name == "SpCas9" and len(guide) == 20)


@pytest.fixture(scope="module")
def toy_index():
    rng = random.Random(1)
    genome = "".join(rng.choice("ACGT") for _ in range(3000))
    with tempfile.TemporaryDirectory() as d:
        fa = Path(d) / "genome.fa"
        fa.write_text(f">chrT\n{genome}\n")
        prefix = str(Path(d) / "toy")
        ot.ensure_guidescan_index(str(fa), prefix)
        yield prefix, len(genome)


def test_assembly_check(toy_index):
    prefix, n = toy_index
    with pytest.warns(UserWarning, match="single contig"):
        ot.check_assembly_matches(prefix, "chrT", n)
    ot.check_assembly_matches(prefix, "NC_other", n)  # different name, same length
    with pytest.raises(ValueError):
        ot.check_assembly_matches(prefix, "chrT", n + 1)
    with pytest.raises(ValueError):
        ot.check_assembly_matches(prefix, "NC_other", n + 1)


def test_reference_guide_with_no_match_warns(toy_index):
    prefix, _ = toy_index
    df = pd.DataFrame({"gRNA": ["ACGT" * 5], "present allele": ["A (ref)"]})
    with tempfile.TemporaryDirectory() as d, pytest.warns(UserWarning, match="reference-allele"):
        ot.add_guidescan_offtargets(df, ap.SpCas9, prefix, mismatches=0, threads=1, tmp_dir=d)
