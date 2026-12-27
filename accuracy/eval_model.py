"""Evaluate a model file: growth over conditions (supported count), essentiality on minimal sucrose vs Ahn 2026 (all genes + seeded 50/50 split), designs."""
import logging, sys, cobra, numpy as np, pandas as pd
from itertools import product
from cobra.flux_analysis import single_gene_deletion
sys.path.insert(0, "."); logging.disable(logging.CRITICAL)
import ncrassa_common as nc
G = pd.read_csv("external_data/ahn2026_csv/Data_S1_-_Knockout_Recovery_G3-2026-407212__gene_master.csv", skiprows=2, low_memory=False).set_index("ncu_id")
def essentiality(m, cond="sugar:sucrose"):
    cd = nc.all_conditions()
    with m:
        nc.set_minimal_base(m); r = nc.carbon_rates(m); nc.apply_carbon(m, cd[cond][1], r[cond])
        wt = m.slim_optimize(); res = single_gene_deletion(m, processes=1)
    res["gene"] = res["ids"].apply(lambda s: list(s)[0]); res["rel"] = res["growth"].fillna(0) / wt
    return res.set_index("gene")["rel"], wt
def score(s, genes=None):
    d = pd.DataFrame({"rel": s}).join(G[["ko_gene_status"]]); d = d[d.ko_gene_status.isin(["homokaryon_available", "heterokaryon_only"])]
    if genes is not None: d = d[d.index.isin(genes)]
    d["het"] = d.ko_gene_status == "heterokaryon_only"; pe = d.rel < 0.05
    tp = (pe & d.het).sum(); fp = (pe & ~d.het).sum(); fn = (~pe & d.het).sum(); tn = (~pe & ~d.het).sum()
    sc = (1 - d.rel).round(6)  # round: ~500 genes sit at rel ~ 1, and solver noise (1e-9) otherwise breaks the ties at random (AUC drifted 0.66-0.68)
    auc = np.mean([(p > n) + .5 * (p == n) for p, n in product(sc[d.het], sc[~d.het])])
    return dict(n=len(d), TP=int(tp), FP=int(fp), FN=int(fn), TN=int(tn), sens=round(tp / (tp + fn), 3), spec=round(tn / (tn + fp), 3), AUC=round(auc, 3))
def split_genes(index, seed=7):
    rng = np.random.RandomState(seed); idx = sorted(index); rng.shuffle(idx); h = len(idx) // 2
    return set(idx[:h]), set(idx[h:])
if __name__ == "__main__":
    path = sys.argv[1]; m = cobra.io.read_sbml_model(path)
    with m:
        nc.set_minimal_base(m); r = nc.carbon_rates(m); wt = nc.growth_all_conditions(m, r)
    print(path, "| conditions supporting growth:", sum(v >= 0.01 for v in wt.values()), "| sucrose mu", round(wt["sugar:sucrose"], 4), "| xylose", round(wt["target:xylose"], 4))
    s, w = essentiality(m); A, B = split_genes(s.index)
    print("all  ", score(s)); print("halfA", score(s, A)); print("halfB", score(s, B))
