"""In-silico experiment: add cofactor/vitamin demands (0.001 mmol per unit biomass, order-of-magnitude pools) to the biomass reaction,
and re-score essentiality vs Ahn 2026 on minimal sucrose. Not tuned to Ahn: the cofactor list is fixed a priori."""
import logging, re, sys, cobra, numpy as np, pandas as pd
from itertools import product
from cobra.flux_analysis import single_gene_deletion
sys.path.insert(0, "."); logging.disable(logging.CRITICAL)
import ncrassa_common as nc
G = pd.read_csv("external_data/ahn2026_csv/Data_S1_-_Knockout_Recovery_G3-2026-407212__gene_master.csv", skiprows=2, low_memory=False).set_index("ncu_id")
m0 = cobra.io.read_sbml_model("merge/ncrassa_merged_v0.1_core.xml")
def find(pats):
    out = []
    for p in pats:
        hit = [x.id for x in m0.metabolites if "[" not in x.id and re.search(p, x.id + " " + (x.name or ""), re.I)]
        out.append((p, hit[:6]))
    return out
for p, h in find(["thiamin", "pyridoxal.*phosph|PLP", "biotin", "lipoyl|lipoate", "heme.?a|HEME_A", "5-methyl-THF", "folate"]): print("search", p, h)
IDS = ["CO-A", "NAD", "NADP", "FMN", "FAD", "THF", "PROTOHEME", "UBIQUINONE-9", "S-ADENOSYLMETHIONINE"]
IDS = [i for i in IDS if i in m0.metabolites]
cd = nc.all_conditions()
def run(variant):
    m = m0.copy(); b = m.reactions.biomass
    b.subtract_metabolites({m.metabolites.FADH2: -1.0, m.metabolites.FAD: 1.0})   # drop the inherited FADH2 artefact in both variants
    if variant == "cofactors_gapfilled":
        # stand-ins for two gaps found by infeasibility (not by Ahn data): cytosolic Fe2+ has no import route; beta-alanine cannot be made on minimal medium
        for met in ("FE+2", "B-ALANINE"):
            m.add_boundary(m.metabolites.get_by_id(met), type="sink", reaction_id="GAPFILL_" + met, lb=0.0, ub=1000.0)
            m.reactions.get_by_id("GAPFILL_" + met).bounds = (-1000.0, 0.0)   # supply into the model
        b.add_metabolites({m.metabolites.get_by_id(i): -0.001 for i in IDS})
    with m:
        nc.set_minimal_base(m); r = nc.carbon_rates(m); nc.apply_carbon(m, cd["sugar:sucrose"][1], r["sugar:sucrose"])
        wt = m.slim_optimize(); res = single_gene_deletion(m, processes=1)
    res["gene"] = res["ids"].apply(lambda s: list(s)[0]); res["rel"] = res["growth"].fillna(0) / wt
    return res.set_index("gene")["rel"], wt
def score(s):
    d = pd.DataFrame({"rel": s}).join(G[["ko_gene_status"]]); d = d[d.ko_gene_status.isin(["homokaryon_available", "heterokaryon_only"])]; d["het"] = d.ko_gene_status == "heterokaryon_only"
    pe = d.rel < 0.05; tp = (pe & d.het).sum(); fp = (pe & ~d.het).sum(); fn = (~pe & d.het).sum(); tn = (~pe & ~d.het).sum()
    sc = 1 - d.rel; auc = np.mean([(p > n) + .5 * (p == n) for p, n in product(sc[d.het], sc[~d.het])])
    return tp, fp, fn, tn, auc, d
res = {}
for v in ("base", "cofactors_gapfilled"):
    s, wt = run(v); tp, fp, fn, tn, auc, d = score(s); res[v] = s
    print(f"{v}: WT mu {wt:.4f} | TP {tp} FP {fp} FN {fn} TN {tn} | sens {tp/(tp+fn):.3f} spec {tn/(tn+fp):.3f} AUC {auc:.3f}", flush=True)
j = pd.concat(res, axis=1); ch = j[(j.base < .05) != (j.cofactors_gapfilled < .05)].join(G[["ko_gene_status"]])
print("calls changed:", len(ch), "| newly essential, heterokaryon-only:", int(((ch.cofactors_gapfilled < .05) & (ch.ko_gene_status == "heterokaryon_only")).sum()),
      "| newly essential, homokaryon:", int(((ch.cofactors_gapfilled < .05) & (ch.ko_gene_status == "homokaryon_available")).sum()), "| no record:", int(((ch.cofactors_gapfilled < .05) & ch.ko_gene_status.isna()).sum()))
ch.to_csv("accuracy/cofactor_gapfilled_changes.csv")
