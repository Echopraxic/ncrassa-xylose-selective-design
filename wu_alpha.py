#!/usr/bin/env python3
"""
wu_alpha.py -- compute CCR repression strengths (alpha) from Wu et al. 2020 Dataset S1
(normalized counts, 40 carbon sources, triplicates; cells pre-grown on sucrose then SHIFTED
to each carbon source for 4 h).

alpha_g = 1 - mean(expr on sucrose) / mean(expr on xylose)       (clipped to [0,1])
  i.e. the fraction of xylose-induced expression that is absent under a repressing sugar.
Bootstrap over replicate triplets gives an interval; genes where xylose expression is not
clearly above the no-carbon baseline are flagged (alpha is then not meaningful).
"""
import re
import sys
import numpy as np
import pandas as pd

CSV = "external_data/wu2020_csv/pnas.1915611117.sd01__Dataset_2_Normalized_counts.csv.csv"
GENES = {"NCU00821": "xylose transporter (CRE-1 bound)", "NCU01132": "xat-1", "NCU05627": "xyt-1 / ght-1?",
         "NCU08114": "cdt-2", "NCU02188": "lat-1", "NCU00891": "xdh-1 (xylitol DH?)",
         "NCU04527": "manuscript's 'absent' xylose transporter", "NCU04537": "monosaccharide transporter (Wu text)",
         "NCU10021": "hgt-1 (glucose, CRE-1 bound)", "NCU04963": "glt-1 (high-affinity glucose)",
         "NCU08136": "cre-1", "NCU00801": "cdt-1"}


def cond_of(col):
    return re.sub(r"\s+\d+$", "", col)


def main():
    d = pd.read_csv(CSV, low_memory=False)
    d = d.set_index("GeneID")
    ann = d["annotation"]
    num = d.drop(columns=["annotation"]).apply(pd.to_numeric, errors="coerce")
    conds = {}
    for c in num.columns:
        conds.setdefault(cond_of(c), []).append(c)
    print(f"genes: {len(num)} | sample columns: {num.shape[1]} | conditions: {len(conds)}")
    print("conditions:", sorted(conds))
    xyl = [k for k in conds if k.lower().strip() in ("xylose", "2mm xylose", "2% xylose") or "xylose" in k.lower()]
    suc = [k for k in conds if "sucrose" in k.lower()]
    nc_ = [k for k in conds if "no carbon" in k.lower()]
    glu = [k for k in conds if "glucose" in k.lower()]
    print("xylose conds:", xyl, "| sucrose:", suc, "| no carbon:", nc_, "| glucose:", glu)

    rng = np.random.default_rng(0)
    rows = []
    for g, role in GENES.items():
        if g not in num.index:
            rows.append({"gene": g, "role": role, "in_dataset": False})
            continue
        def vals(keys):
            return np.concatenate([num.loc[g, conds[k]].values.astype(float) for k in keys])
        x, s, n0 = vals(xyl[:1]), vals(suc[:1]), vals(nc_[:1])
        def alpha(xx, ss):
            return float(np.clip(1 - ss.mean() / xx.mean(), 0, 1)) if xx.mean() > 0 else np.nan
        boots = [alpha(rng.choice(x, len(x)), rng.choice(s, len(s))) for _ in range(2000)]
        r = {"gene": g, "role": role, "in_dataset": True, "annotation": str(ann[g])[:40],
             "xylose_mean": x.mean(), "sucrose_mean": s.mean(), "nocarbon_mean": n0.mean(),
             "fold_xyl_vs_suc": x.mean() / max(s.mean(), 1e-9),
             "alpha": alpha(x, s), "alpha_lo": float(np.nanpercentile(boots, 2.5)), "alpha_hi": float(np.nanpercentile(boots, 97.5)),
             "xyl_induced_vs_nocarbon": x.mean() > 2 * n0.mean()}
        for gk in glu[:1]:
            r["glucose_mean"] = vals([gk]).mean()
        rows.append(r)
    T = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    cols = [c for c in ["gene", "role", "in_dataset", "xylose_mean", "sucrose_mean", "nocarbon_mean", "fold_xyl_vs_suc",
                        "alpha", "alpha_lo", "alpha_hi", "xyl_induced_vs_nocarbon"] if c in T.columns]
    print(T[cols].round(3).to_string(index=False))
    T.to_csv("wu_alpha_results.csv", index=False)


if __name__ == "__main__":
    main()
