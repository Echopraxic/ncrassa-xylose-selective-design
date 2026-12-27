#!/usr/bin/env python3
"""
li_quant_check.py -- quantitative test of iJDZ836 single-knockout predictions against Li et al. 2026
Supplemental Table S4 (mycelial dry mass per replicate, deletion strains vs WT, per carbon source).

Observed ratio = mean mass of the deletion strain / mean mass of WT, computed within the same sheet and
mating type.  Predicted ratio = FBA growth of the single knockout on the same sugar (carbon-normalised) / WT.
Classes: severe <0.2, reduced 0.2-0.8, mild 0.8-0.95, none >=0.95 (observed ratios can exceed 1).
Only genes present in the model and sugars the model can take up (glucose, xylose, galactose) are scorable.
"""
import logging
import numpy as np, pandas as pd
import ncrassa_common as nc
from scipy.stats import spearmanr

SHEETS = {"Glucose": ("external_data/li2026_csv/mmc6__Glucose.csv", "sugar:beta-glucose"),
          "Xylose": ("external_data/li2026_csv/mmc6__Xylose.csv", "target:xylose"),
          "Galactose": ("external_data/li2026_csv/mmc6__Galactose.csv", "sugar:galactose")}


def cls(r):
    return "severe" if r < 0.2 else "reduced" if r < 0.8 else "mild" if r < 0.95 else "none"


def main():
    logging.disable(logging.CRITICAL)
    m = nc.load_model(); nc.set_minimal_base(m)
    rates, conds = nc.carbon_rates(m), nc.all_conditions()
    wt = nc.growth_all_conditions(m, rates)
    ids = {g.id for g in m.genes}
    rows = []
    for name, (path, cond) in SHEETS.items():
        d = pd.read_csv(path)
        d = d.iloc[:, :4]; d.columns = ["gene", "mat", "carbon", "mass"]
        d["gene"] = d["gene"].astype(str).str.strip(); d["mass"] = pd.to_numeric(d["mass"], errors="coerce")
        d = d.dropna(subset=["mass"])
        w = d[d.gene == "WT"].groupby("mat").mass.mean()
        for (g, mat), x in d[d.gene != "WT"].groupby(["gene", "mat"]):
            if mat not in w.index or w[mat] <= 0:
                continue
            obs = x.mass.mean() / w[mat]
            gx = nc.resolve_gene_id(m, g); gid = gx.id if gx else g + ".5"
            if gid in ids:
                with m:
                    m.genes.get_by_id(gid).knock_out()
                    nc.apply_carbon(m, conds[cond][1], rates[cond])
                    pred = m.slim_optimize(error_value=0.0) / wt[cond]
            else:
                pred = np.nan
            rows.append({"carbon": name, "gene": g, "mat": mat, "n_rep": len(x), "obs_ratio": round(obs, 3),
                         "pred_ratio": round(pred, 3) if pred == pred else np.nan, "in_model": gid in ids})
    R = pd.DataFrame(rows)
    # average over mating types
    A = R.groupby(["carbon", "gene", "in_model"], as_index=False).agg(obs_ratio=("obs_ratio", "mean"), pred_ratio=("pred_ratio", "mean"), n=("n_rep", "sum"))
    A["obs_class"] = A.obs_ratio.map(cls)
    A["pred_class"] = A.pred_ratio.map(lambda v: cls(v) if v == v else "n/a")
    A["match"] = A.obs_class == A.pred_class
    import os; A.to_csv(os.environ.get("LI_OUT", "li_quant_check.csv"), index=False)
    pd.set_option("display.width", 220)
    S = A[A.in_model]
    print("scorable gene x sugar observations:", len(S), "of", len(A))
    print(S.sort_values(["carbon", "obs_ratio"]).round(2).to_string(index=False))
    print("\nclass concordance by sugar:")
    print(S.groupby("carbon").match.agg(["sum", "count"]).to_string())
    for c, g in S.groupby("carbon"):
        if len(g) > 3:
            print(f"  {c}: Spearman rho = {spearmanr(g.obs_ratio, g.pred_ratio)[0]:.2f} (n={len(g)})")
    print("\nnot in model:", sorted(A[~A.in_model].gene.unique()))

if __name__ == "__main__":
    main()
