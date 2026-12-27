#!/usr/bin/env python3
"""
carrillo_check.py -- test iJDZ836 single-knockout predictions against measured
deletion-mutant growth (Carrillo et al. 2020, BMC Genomics 21:755, Additional file 1).

Measured: basal-hyphae growth rate (mm/day) on Vogel's minimal medium (sucrose +
citrate); normal = 70-85 mm/day.  Predicted: FBA growth of the single knockout on the
UNMODIFIED stock model medium (sucrose 1.5, citrate open), relative to wild type.

Caveat built into the design: the collection contains homokaryotic deletions only, so
genes whose deletion is lethal are largely ABSENT.  Presence of a gene the model calls
essential is therefore direct evidence of a model false-lethal; absence is uninformative.
"""
import logging
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import ncrassa_common as nc

CLEAN = "external_data/carrillo_clean.csv"
PROD = "external_data/carrillo2020_csv/12864_2020_7131_MOESM1_ESM__Product_descriptions.csv"
OUT = "carrillo_results"

DESIGN_GENES = {
    "NCU00629.5": "PFK (6-phosphofructokinase)", "NCU07807.5": "aldolase (FBA)",
    "NCU09111.5": "G6PDH subunit (model)", "NCU07483.5": "G6PDH subunit (model)",
    "G2T-7": "G6PDH subunit (model)", "G2T-8": "G6PDH subunit (model)",
    "NCU00837.5": "oxPPP step (RXN-3341/9952)", "NCU03100.5": "oxPPP step (RXN-3341/9952)",
    "NCU03922.5": "HMG-CoA synthase (artifact)", "NCU01830.5": "HPPD (artifact)",
    "NCU05499.5": "HGD (artifact)", "NCU05537.5": "FAH (artifact)",
}


def main():
    os.makedirs(OUT, exist_ok=True)
    logging.disable(logging.CRITICAL)
    obs = pd.read_csv(CLEAN)
    obs["gene"] = obs["ncu"] + ".5"
    m = nc.load_model()                          # stock medium on purpose
    wt = m.slim_optimize()
    print(f"WT growth on stock medium: {wt:.4f} h-1  (1/h*ln2 -> doubling {np.log(2)/wt*60:.0f} min)")
    ids = {g.id for g in m.genes}
    obs["in_model"] = obs["gene"].isin(ids)
    print(f"Carrillo mutants: {len(obs)} | present in iJDZ836: {int(obs.in_model.sum())}")

    rows = []
    for g in obs.loc[obs.in_model, "gene"]:
        with m:
            m.genes.get_by_id(g).knock_out()
            rows.append((g, m.slim_optimize(error_value=0.0) / wt))
    pred = pd.DataFrame(rows, columns=["gene", "pred_rel"])
    d = obs.merge(pred, on="gene", how="inner")
    d["obs_rel"] = d["growth_mm_day"] / 77.5          # midpoint of the 70-85 mm/day normal range
    d.to_csv(os.path.join(OUT, "carrillo_vs_model.csv"), index=False)

    print("\n--- 1. Overall agreement (genes in both) ---")
    print("n =", len(d))
    rho, p = spearmanr(d.pred_rel, d.obs_rel)
    print(f"Spearman rho (pred rel growth vs observed growth rate) = {rho:.3f}  (p={p:.3g})")
    print("predicted-growth distribution:", d.pred_rel.round(2).value_counts().head(6).to_dict())

    impaired_pred = d.pred_rel < 0.95
    impaired_obs = d.growth_mm_day < 70
    tp = int((impaired_pred & impaired_obs).sum()); fp = int((impaired_pred & ~impaired_obs).sum())
    fn = int((~impaired_pred & impaired_obs).sum()); tn = int((~impaired_pred & ~impaired_obs).sum())
    print(f"\nImpaired = predicted <0.95 of WT vs observed <70 mm/day:  TP={tp} FP={fp} FN={fn} TN={tn}")
    print(f"  base rate of observed impairment: {impaired_obs.mean():.1%}")
    if tp + fp:
        print(f"  precision {tp/(tp+fp):.1%} | recall {tp/max(tp+fn,1):.1%}")

    print("\n--- 2. Model false-lethals: predicted <5% of WT but a viable homokaryon exists ---")
    fl = d[d.pred_rel < 0.05]
    print(f"genes predicted lethal that are in the (viable-deletion) collection: {len(fl)}")
    if len(fl):
        viable = fl[fl.growth_mm_day >= 60]
        print(f"  of those, growing near-normally (>=60 mm/day): {len(viable)}")
        print(fl.sort_values("growth_mm_day", ascending=False)[["gene", "name", "pred_rel", "growth_mm_day"]]
              .head(12).round(2).to_string(index=False))

    print("\n--- 3. Metabolic-gene subset (genes whose deletion the model can affect: pred <0.95) ---")
    sub = d[impaired_pred]
    print(f"n={len(sub)}; median observed growth {sub.growth_mm_day.median():.1f} mm/day "
          f"vs {d[~impaired_pred].growth_mm_day.median():.1f} for model-silent genes")

    print("\n--- 4. Genes used in the proposed designs ---")
    prod = pd.read_csv(PROD, skiprows=1)
    prod["gene"] = prod["NCU Number"].astype(str) + ".5"
    rows = []
    for g, role in DESIGN_GENES.items():
        r = obs[obs.gene == g]
        with m:
            if g in ids:
                m.genes.get_by_id(g).knock_out()
                pr = m.slim_optimize(error_value=0.0) / wt
            else:
                pr = np.nan
        rows.append({"gene": g, "role": role, "in_collection": len(r) > 0,
                     "obs_growth_mm_day": float(r.growth_mm_day.iloc[0]) if len(r) else np.nan,
                     "pred_rel_stock_medium": round(pr, 3)})
    T = pd.DataFrame(rows)
    print(T.to_string(index=False))
    T.to_csv(os.path.join(OUT, "design_genes_in_carrillo.csv"), index=False)

    print("\n--- 5. Keyword search of the collection's product descriptions (genes the model may call differently) ---")
    for kw in ["phosphofructokinase", "fructose-1,6-bisphosphate aldolase", "fructose-bisphosphate aldolase",
               "glucose-6-phosphate 1-dehydrogenase", "glucose-6-phosphate dehydrogenase",
               "6-phosphogluconate", "6-phosphogluconolactonase", "hydroxymethylglutaryl",
               "hexokinase", "glucokinase", "fructokinase", "transaldolase", "transketolase"]:
        h = prod[prod["Product Description"].astype(str).str.contains(kw, case=False, regex=False)]
        if len(h):
            for _, r in h.iterrows():
                g = obs[obs.ncu == r["NCU Number"]]
                gr = float(g.growth_mm_day.iloc[0]) if len(g) else np.nan
                inm = (r["NCU Number"] + ".5") in ids
                print(f"  {kw[:34]:34s} {r['NCU Number']} {str(r['Consolidated Gene Names'])[:10]:10s} "
                      f"growth={gr:5.1f} mm/day | in model: {inm}")
        else:
            print(f"  {kw[:34]:34s} (no mutant in collection)")


if __name__ == "__main__":
    main()
