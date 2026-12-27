"""In-silico accuracy experiments: gene-essentiality concordance with Ahn 2026 under model variants (stock medium, core merged model)."""
import logging, sys, cobra, pandas as pd
from cobra.flux_analysis import single_gene_deletion
sys.path.insert(0, "."); logging.disable(logging.CRITICAL)
G = pd.read_csv("external_data/ahn2026_csv/Data_S1_-_Knockout_Recovery_G3-2026-407212__gene_master.csv", skiprows=2, low_memory=False).set_index("ncu_id")
def ess(m):
    wt = m.slim_optimize(); r = single_gene_deletion(m, processes=1)
    r["gene"] = r["ids"].apply(lambda s: list(s)[0]); r["rel"] = r["growth"].fillna(0) / wt
    return r.set_index("gene")["rel"], wt
def score(s):
    tp = fp = fn = tn = 0; fns = []
    for g, rel in s.items():
        if g not in G.index: continue
        st = G.loc[g, "ko_gene_status"]
        if st not in ("homokaryon_available", "heterokaryon_only"): continue
        pe, oe = rel < 0.05, st == "heterokaryon_only"
        tp += pe and oe; fp += pe and not oe; fn += (not pe) and oe; tn += (not pe) and not oe
        if (not pe) and oe: fns.append(g)
    return tp, fp, fn, tn, fns
def variant(name):
    m = cobra.io.read_sbml_model("merge/ncrassa_merged_v0.2_core.xml")
    if name == "no_biomass_FADH2":
        b = m.reactions.get_by_id("biomass")
        b.subtract_metabolites({m.metabolites.FADH2: -1.0, m.metabolites.FAD: 1.0})
    return m
out = {}
for v in ("core", "no_biomass_FADH2"):
    m = variant(v); s, wt = ess(m); tp, fp, fn, tn, fns = score(s)
    print(f"{v}: WT {wt:.4f} | essential {(s<0.05).sum()} | TP {tp} FP {fp} FN {fn} TN {tn} | sens {tp/(tp+fn):.3f} spec {tn/(tn+fp):.3f}", flush=True)
    out[v] = (s, fns)
s0, f0 = out["core"]; s1, f1 = out["no_biomass_FADH2"]
d = pd.concat([s0, s1], axis=1, keys=["core", "noFADH2"]); d = d[(d.core < .05) != (d.noFADH2 < .05)]
print("calls changed by removing biomass FADH2:", len(d)); print(d.join(G[["ko_gene_status"]]).to_string())
pd.DataFrame({"gene": f0}).to_csv("accuracy/false_negatives_core.csv", index=False)
