import random

import pandas as pd
import pytest
from Bio.Seq import Seq

from excavate import ap
from excavate import ontarget as on

# 30-mers (4 nt + 20-nt guide + NGG + 3 nt) and their scores from the original rs3 package (v0.0.18)
CONTEXTS = [
    "GGATCACAGTCTACACTGCTCACTCGGCAA",
    "CCCCGGCCCCTGAGTCCGAGGAGAGGGGGT",
    "GCTTCAGAGTATGTATACCACTGGGGGTAG",
    "GATAGGGGGGGGGGGGGGGGGGGGTGGCGG",
]
RS3 = {
    "Hsu2013": [-0.700309715, 0.377750564, 0.935530622, -2.15664897],
    "Chen2013": [-0.310375466, 0.133890361, 0.645977792, -2.188701298],
}

rc = lambda s: str(Seq(s).reverse_complement())
rng = random.Random(3)
_chrom = [rng.choice("ACGT") for _ in range(300)]
_chrom[142:145], _chrom[152:155] = "CCT", "CGG"  # a minus-strand PAM (CCN) and a plus-strand PAM (NGG) around the SNP at 150
CHROM = Seq("".join(_chrom))
GENS = pd.DataFrame({"chrom": ["chr1"], "pos": [150], "snp_id": ["rs1"], "ref": [CHROM[149]], "alt": ["A" if CHROM[149] != "A" else "C"],
                     "alt AF": [0.3], "present alleles": [(f"{CHROM[149]}(ref)", "x(alt)")]})


def test_find_guides_context_matches_genome_on_both_strands():
    guides = ap.find_guides(GENS, CHROM, ap.SpCas9, 10, 20, context=True)
    assert set(guides["strand"]) == {"+", "-"}
    chrom = str(CHROM)
    for g in guides.itertuples():
        site = g.gRNA + g.PAM
        if g.strand == "+":
            i = chrom.index(site)
            expected = chrom[i - 4:i] + site + chrom[i + 23:i + 26]
        else:
            i = chrom.index(rc(site))
            expected = rc(chrom[i - 3:i + 27])
        assert g.rs3_30mer_context == expected


def test_context_only_added_on_request_and_does_not_split_duplicates():
    assert "rs3_30mer_context" not in ap.find_guides(GENS, CHROM, ap.SpCas9, 10, 20).columns
    guides = ap.find_guides(GENS, CHROM, ap.SpCas9, 10, 20, context=True)
    other = guides.assign(rs3_30mer_context="A" * 30)  # same guides seen on another haplotype, different flanks
    merged = ap.all_guides_var_info({"gens_df_cell-line": GENS}, pd.concat([guides, other], ignore_index=True))
    assert len(merged) == len(guides)


def test_scores_match_original_rs3():
    pytest.importorskip("lightgbm")
    pytest.importorskip("seqfold")
    df = pd.DataFrame({"gRNA": [c[4:24] for c in CONTEXTS], "rs3_30mer_context": CONTEXTS})
    out = on.add_rs3_scores(df, ap.SpCas9, "both")
    for tracr, expected in RS3.items():
        assert out[f"rs3_score_{tracr}"].tolist() == pytest.approx(expected, abs=1e-8)


def test_non_spcas9_unchanged_and_missing_context_blank():
    pytest.importorskip("lightgbm")
    df = pd.DataFrame({"gRNA": ["A" * 20], "rs3_30mer_context": [None]})
    with pytest.warns(UserWarning):
        assert on.add_rs3_scores(df, ap.enAsCas12a).equals(df)
    with pytest.warns(UserWarning):
        assert on.add_rs3_scores(df, ap.SpCas9)["rs3_score_Hsu2013"].isna().all()
