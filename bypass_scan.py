#!/usr/bin/env python3
"""
bypass_scan.py -- systematic scan for annotated enzymes that could bypass the
convergence-point block, generalising the manuscript's single NCU09470 case.

Referee point (Critique 2, 3.6): the manuscript tests one aldolase-like candidate
absent from the model and argues it is unimportant. "How many additional errors
remain undetected?" This scans every gene in the N. crassa transcriptome for
annotations that could relieve the D1 / D2' block, states how many exist, which
are absent from iJDZ836, and what their expression is on the relevant carbon
sources.

Four bypass classes are scanned, chosen because each would defeat the designs:
  aldolase   another fructose-1,6-bisphosphate aldolase would restore the
             lower-glycolytic exit that D2' removes
  pfk        another phosphofructokinase -- including a PPi-dependent
             phosphofructokinase (PFP), which is a distinct gene family -- would
             restore the exit that D1 removes
  g6pdh      another glucose-6-phosphate dehydrogenase would restore the
             oxidative pentose phosphate exit that BOTH designs remove
  phosphoketolase  F6P -> acetyl phosphate + erythrose-4-phosphate bypasses the
             hexose-phosphate pool entirely, defeating both designs without
             touching either blocked step. Not considered in the manuscript.

Source: Wu et al. (2020) Dataset S1 normalised counts, which carries both the
annotation string and expression on 40 carbon sources in triplicate.

Output: bypass_scan_results/
  candidates.csv   every matching gene, with in_model flag and expression
  summary.json     counts per class, and the absent-from-model shortlist
"""
import json
import logging
import os
import re

import numpy as np
import pandas as pd

CSV = "external_data/wu2020_csv/pnas.1915611117.sd01__Dataset_2_Normalized_counts.csv.csv"
OUT = "bypass_scan_results"

# Patterns are deliberately broad; every hit is listed for manual reading rather
# than silently filtered. Negative patterns remove families that share a word but
# cannot catalyse the bypass.
CLASSES = {
    "aldolase": (
        r"fructose[- ]?(1,6[- ]?)?bis?phosphate aldolase|fructose[- ]?bisphosphate aldolase|"
        r"\bFBA\b|aldolase class (I|II)|fructose 1,6-bisphosphate aldolase",
        r"transaldolase|deoxyribose|2-dehydro-3-deoxy|sialic|dihydrodipicolinate|"
        r"hydroxymethylglutaryl|citrate|oxaloacetate",
    ),
    "pfk": (
        r"phosphofructokinase|fructose[- ]?6[- ]?phosphate 1[- ]?phosphotransferase|"
        r"6-phosphofructo|diphosphate[-: ]*fructose|pyrophosphate[-: ]*fructose",
        r"2-kinase|fructose-2,6|bisphosphatase",
    ),
    "g6pdh": (
        r"glucose[- ]?6[- ]?phosphate (1[- ])?dehydrogenase|\bzwf\b|G6PD",
        r"6-phosphogluconate|gluconolactonase|glucose-1-|mannose",
    ),
    "phosphoketolase": (
        r"phosphoketolase|phosphoketolase family|xylulose[- ]?5[- ]?phosphate phosphoketolase|\bxfp\b",
        r"",
    ),
}

# carbon sources of interest among the Wu column headers
WANT = {"xylose": r"xylose", "glucose": r"glucose", "sucrose": r"sucrose",
        "no_carbon": r"no carbon", "avicel": r"avicel"}


def norm(gid):
    return str(gid).strip().upper().split(".")[0]


def main():
    os.makedirs(OUT, exist_ok=True)
    logging.disable(logging.CRITICAL)
    import ncrassa_common as nc
    m = nc.load_model()
    in_model = {norm(g.id) for g in m.genes}

    D = pd.read_csv(CSV)
    D["gene"] = D["GeneID"].map(norm)
    ann = D["annotation"].fillna("").astype(str)

    expr_cols = {k: [c for c in D.columns if re.search(v, str(c), re.I)]
                 for k, v in WANT.items()}
    for k, cols in expr_cols.items():
        D[f"expr_{k}"] = D[cols].mean(axis=1) if cols else np.nan

    rows = []
    for cls, (pos, neg) in CLASSES.items():
        hit = ann.str.contains(pos, case=False, regex=True, na=False)
        if neg:
            hit &= ~ann.str.contains(neg, case=False, regex=True, na=False)
        for _, r in D[hit].iterrows():
            rows.append({
                "class": cls, "gene": r["gene"], "annotation": r["annotation"],
                "in_model": r["gene"] in in_model,
                **{f"expr_{k}": round(float(r[f"expr_{k}"]), 1) for k in WANT},
            })
    C = pd.DataFrame(rows).sort_values(["class", "in_model", "expr_xylose"],
                                       ascending=[True, False, False])
    C.to_csv(os.path.join(OUT, "candidates.csv"), index=False)

    summary = {"source": CSV, "n_genes_in_dataset": int(len(D)),
               "n_model_genes": len(in_model), "classes": {}}
    for cls in CLASSES:
        c = C[C["class"] == cls]
        absent = c[~c["in_model"]]
        summary["classes"][cls] = {
            "n_hits": int(len(c)),
            "n_in_model": int(c["in_model"].sum()),
            "n_absent_from_model": int(len(absent)),
            "in_model_genes": sorted(c[c["in_model"]]["gene"].tolist()),
            "absent_from_model": [
                {"gene": r["gene"], "annotation": r["annotation"],
                 "expr_xylose": r["expr_xylose"], "expr_glucose": r["expr_glucose"],
                 "expr_sucrose": r["expr_sucrose"], "expr_no_carbon": r["expr_no_carbon"]}
                for _, r in absent.iterrows()],
        }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    for cls, v in summary["classes"].items():
        print(f"{cls:16s} hits={v['n_hits']:3d}  in model={v['n_in_model']:3d}  "
              f"absent={v['n_absent_from_model']:3d}")
        for a in v["absent_from_model"]:
            print(f"    {a['gene']}  xyl={a['expr_xylose']:>8}  glc={a['expr_glucose']:>8}  "
                  f"noC={a['expr_no_carbon']:>8}  {a['annotation'][:70]}")
    print(f"\nwrote {OUT}/candidates.csv and summary.json")


if __name__ == "__main__":
    main()
