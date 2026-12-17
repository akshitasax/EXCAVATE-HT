"""
Rule Set 3 on-target scoring for EXCAVATE-HT (SpCas9 NGG, 20-nt guides only; other enzymes are left unscored).

Adds rs3_score_<tracr> columns (SpCas9 only). Requires lightgbm and seqfold.

Model and featurization are from Rule Set 3 (DeWeirdt et al. 2022, Nat Commun; https://github.com/gpp-rnd/rs3,
Apache-2.0) and sglearn (MIT). The model in data/rs3_model.txt.gz is the original RuleSet3.pkl re-exported as a
LightGBM text model; scores are identical to the rs3 package.

Assumptions:
- df has an 'rs3_30mer_context' column (from ap.find_guides(..., context=True)): 4 nt + 20-nt guide + PAM + 3 nt
"""

from __future__ import annotations

import gzip
import math
import warnings
from itertools import product
from pathlib import Path

import numpy as np
from Bio.SeqUtils import MeltingTemp

NTS = "ACTG"  # fixes the feature order the model was trained on
TRACRS = ("Hsu2013", "Chen2013")
MODEL = Path(__file__).parent / "data" / "rs3_model.txt.gz"


def _features(ctx, tracr):
    from seqfold import dg

    g = ctx[4:24]
    two = ["".join(p) for p in product(NTS, repeat=2)]
    f = [(g.count("G") + g.count("C")) / 20]
    f += [g.count(n) / 20 for n in NTS] + [g.count(m) / 19 for m in two]
    f += [int(ctx[i] == n) for i in range(30) for n in NTS]
    f += [int(ctx[i:i + 2] == m) for i in range(29) for m in two]
    f += [int(ctx[24] == a and ctx[27] == b) for a, b in product(NTS, repeat=2)]
    fold = dg(g.replace("T", "U"))
    fold = {-math.inf: -20, math.inf: 8, 1600: 7}.get(fold, fold)
    rd = MeltingTemp.R_DNA_NN1
    f += [MeltingTemp.Tm_NN(g), MeltingTemp.Tm_NN(g, nn_table=rd), fold,
          MeltingTemp.Tm_NN(g[:10], nn_table=rd), MeltingTemp.Tm_NN(g[10:], nn_table=rd)]
    f += [_max_run(g, n) for n in NTS]
    return f + [int(tracr == t) for t in TRACRS]


def _max_run(seq, nt):
    best = run = 0
    for c in seq:
        run = run + 1 if c == nt else 0
        best = max(best, run)
    return best


def add_rs3_scores(df, cas_obj, tracr="Hsu2013"):
    """Add rs3_score_<tracr> (tracr is Hsu2013, Chen2013 or both); blank for non-20-nt guides. Non-SpCas9: df unchanged."""
    import lightgbm as lgb

    if cas_obj.name != "SpCas9":
        warnings.warn(f"--on-target only supports SpCas9; no RS3 scores added for {cas_obj.name}.")
        return df
    result = df.copy()
    result["rs3_30mer_context"] = result.pop("rs3_30mer_context")  # place it after any off-target columns, before the scores
    ctx = [c if len(g) == 20 and isinstance(c, str) and len(c) == 30 and set(c) <= set("ACGT") else None
           for c, g in zip(result["rs3_30mer_context"], result["gRNA"])]
    missing = sum(c is None for c, g in zip(ctx, result["gRNA"]) if len(g) == 20)
    if missing:
        warnings.warn(f"{missing} guide(s) too close to the sequence end or containing N have no RS3 score.")

    unique = sorted({c for c in ctx if c})
    model = lgb.Booster(model_str=gzip.open(MODEL, "rt").read()) if unique else None
    for t in (TRACRS if tracr == "both" else (tracr,)):
        scores = dict(zip(unique, model.predict(np.array([_features(c, t) for c in unique])))) if unique else {}
        result[f"rs3_score_{t}"] = [scores.get(c, np.nan) for c in ctx]
    return result
