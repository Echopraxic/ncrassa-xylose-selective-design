"""Essentiality on defined minimal sucrose (carbon-normalised) vs Ahn 2026; ROC/AUC; false-negative classification."""
import logging, sys, cobra, numpy as np, pandas as pd
from cobra.flux_analysis import single_gene_deletion
sys.path.insert(0, "."); logging.disable(logging.CRITICAL)
import ncrassa_common as nc
G = pd.read_csv("external_data/ahn2026_csv/Data_S1_-_Knockout_Recovery_G3-2026-407212__gene_master.csv", skiprows=2, low_memory=False).set_index("ncu_id")
m = cobra.io.read_sbml_model("merge/ncrassa_merged_v0.1_core.xml")
cd = nc.all_conditions()
with m:
    nc.set_minimal_base(m); r = nc.carbon_rates(m); nc.apply_carbon(m, cd["sugar:sucrose"][1], r["sugar:sucrose"])
    wt = m.slim_optimize(); res = single_gene_deletion(m, processes=1)
res["gene"] = res["ids"].apply(lambda s: list(s)[0]); res["rel"] = res["growth"].fillna(0) / wt
s = res.set_index("gene")["rel"]
d = pd.DataFrame({"rel": s}).join(G[["ko_gene_status"]]); d = d[d.ko_gene_status.isin(["homokaryon_available", "heterokaryon_only"])]
d["het"] = d.ko_gene_status == "heterokaryon_only"
print("n scored", len(d), "heterokaryon-only", int(d.het.sum()))
for t in (0.05, 0.25, 0.5, 0.9, 0.99):
    pe = d.rel < t; tp = (pe & d.het).sum(); fp = (pe & ~d.het).sum(); fn = (~pe & d.het).sum(); tn = (~pe & ~d.het).sum()
    print(f"thr {t}: sens {tp/(tp+fn):.3f} spec {tn/(tn+fp):.3f} (TP {tp} FP {fp} FN {fn} TN {tn})")
from itertools import product
sc = 1 - d.rel; pos = sc[d.het]; neg = sc[~d.het]
auc = np.mean([(p > n) + 0.5 * (p == n) for p, n in product(pos, neg)]); print("AUC", round(auc, 3))
# false negatives: any effect at all?
fn = d[(d.rel >= 0.05) & d.het]; print("FN", len(fn), "of which rel<0.99:", int((fn.rel < 0.99).sum()), "| rel>=0.99 (knockout has no growth effect):", int((fn.rel >= 0.99).sum()))
# how many FN genes have no reaction at all in the model's gene->reaction map or only blocked ones
d.to_csv("accuracy/essentiality_minimal_sucrose.csv")
