#!/usr/bin/env python3
"""Validate the new Li pathways: wild-type growth on rhamnose / galacturonate / mannose, then single-deletion predictions versus
Li et al. 2026 Table S4 (mycelial mass relative to WT within the same mating type).  Full variant only (tier C)."""
import logging, sys
import numpy as np, pandas as pd
import cobra
sys.path.insert(0, ".")
import ncrassa_common as nc
logging.disable(logging.CRITICAL)
SH = {"Rhamnose": ("external_data/li2026_csv/mmc6__Rhamnose.csv", "RHAMNOSE-TRANS-RXN-R2L", 6),
      "Galacturonic Acid": ("external_data/li2026_csv/mmc6__Galacturonic_Acid.csv", "D-GALACTURONATE-TRANS-RXN-R2L", 6),
      "Mannose": ("external_data/li2026_csv/mmc6__Mannose.csv", "MANNOSE-TRANS-RXN-R2L", 6)}
NAMES = {"NCU09034": "lrd-1", "NCU03605": "lrl-1", "NCU09035": "lra-1", "NCU03086": "LKA cand.", "NCU02734": "ccl-1", "NCU05897": "sut-28",
         "NCU09533": "gar-1", "NCU01906": "gcy-2/gar-2", "NCU09532": "lga-1", "NCU07064": "LGD", "NCU01905": "sodh-1", "NCU02542": "emp-1 (hxk)"}
m = cobra.io.read_sbml_model("merge/ncrassa_merged_v0.1_full.xml")
nc.set_minimal_base(m)
print("WT growth, 50 mmol C gDW-1 h-1 of each sugar (xylose reference 0.854):")
rates = {}
for name, (path, ex, nC) in SH.items():
    rates[name] = 50.0 / nC
    with m:
        m.reactions.get_by_id(ex).lower_bound = -rates[name]; print(f"   {name:18s} {m.slim_optimize(error_value=0):.4f}")
rows = []
for name, (path, ex, nC) in SH.items():
    d = pd.read_csv(path).iloc[:, :4]; d.columns = ["gene", "mat", "carbon", "mass"]
    d["gene"] = d.gene.astype(str).str.strip(); d["mass"] = pd.to_numeric(d.mass, errors="coerce"); d = d.dropna(subset=["mass"])
    w = d[d.gene == "WT"].groupby("mat").mass.mean()
    with m:
        m.reactions.get_by_id(ex).lower_bound = -rates[name]; wt = m.slim_optimize(error_value=0)
    for (g, mat), x in d[d.gene != "WT"].groupby(["gene", "mat"]):
        if mat not in w.index or w[mat] <= 0: continue
        obs = x.mass.mean() / w[mat]
        pred = np.nan
        if g in m.genes:
            with m:
                m.reactions.get_by_id(ex).lower_bound = -rates[name]; m.genes.get_by_id(g).knock_out(); pred = m.slim_optimize(error_value=0) / wt
        rows.append({"sugar": name, "gene": g, "name": NAMES.get(g, ""), "mat": mat, "n": len(x), "obs": obs, "pred": pred, "in_model": g in m.genes})
R = pd.DataFrame(rows).groupby(["sugar", "gene", "name", "in_model"], as_index=False).agg(obs=("obs", "mean"), pred=("pred", "mean"), n=("n", "sum"))
def cls(v): return "none" if v >= 0.95 else "mild" if v >= 0.8 else "reduced" if v >= 0.2 else "severe"
R["obs_class"] = R.obs.map(cls); R["pred_class"] = R.pred.map(lambda v: cls(v) if v == v else "n/a"); R["match"] = R.obs_class == R.pred_class
pd.set_option("display.width", 200)
print("\n" + R.round(2).to_string(index=False))
S = R[R.in_model]
print("\nscorable:", len(S), "| exact class match:", int(S.match.sum()), "| within 0.25 of predicted:", int(((S.obs - S.pred).abs() <= 0.25).sum()))
R.to_csv("merge/li_pathway_validation.csv", index=False)
