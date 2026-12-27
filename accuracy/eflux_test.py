"""Item 5: E-Flux-style expression capacity constraints (Wu 2020 counts) on the v0.2 core model, sucrose and xylose.
capacity_r = VMAX * min(1, expr_r / (Q * q-th percentile of expressed genes)); AND = min, OR = sum of genes in branch. Two settings, not tuned."""
import ast, logging, sys, cobra, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, "."); sys.path.insert(0, "accuracy"); logging.disable(logging.CRITICAL)
import ncrassa_common as nc, eval_model as ev
W = pd.read_csv("external_data/wu2020_csv/pnas.1915611117.sd01__Dataset_2_Normalized_counts.csv.csv", low_memory=False).set_index("GeneID").drop(columns=["annotation"]).apply(pd.to_numeric, errors="coerce")
def cond_expr(prefix): return W[[c for c in W.columns if c.lower().startswith(prefix)]].mean(axis=1)
def eval_rule(node, ex):
    if isinstance(node, ast.Name): return ex.get(node.id, np.nan)
    v = [eval_rule(x, ex) for x in node.values]; v = [x for x in v if not np.isnan(x)]
    if not v: return np.nan
    return min(v) if isinstance(node.op, ast.And) else sum(v)
def constrain(m, ex, vmax, pct):
    gset = [ex.get(g.id, np.nan) for g in m.genes]; ref = np.nanpercentile([x for x in gset if not np.isnan(x)], pct)
    n = 0
    for r in m.reactions:
        if r.boundary or not r.gene_reaction_rule: continue
        e = eval_rule(r.gpr.body, ex)
        if np.isnan(e): continue
        cap = vmax * min(1.0, e / ref)
        if cap < r.upper_bound: r.upper_bound = max(cap, 0.0); n += 1
        if cap < -r.lower_bound: r.lower_bound = -max(cap, 0.0)
    return n, ref
if __name__ == "__main__":
    base = cobra.io.read_sbml_model("merge/ncrassa_merged_v0.2_core.xml"); cd = nc.all_conditions()
    for label, (vmax, pct) in {"none": (None, None), "Vmax100,median": (100.0, 50), "Vmax20,p75": (20.0, 75)}.items():
        m = base.copy(); ex = cond_expr("2% sucrose"); ex = {k: v for k, v in ex.items()}
        if vmax:
            n, ref = constrain(m, ex, vmax, pct)
        wt = nc.growth_all_conditions(m, nc.carbon_rates(m)) if False else None
        s, w = ev.essentiality(m); A, B = ev.split_genes(s.index)
        print(label, "| WT mu on sucrose %.3f" % w, "| all", ev.score(s), "| halfA sens/spec", ev.score(s, A)["sens"], ev.score(s, A)["spec"], "| halfB", ev.score(s, B)["sens"], ev.score(s, B)["spec"], flush=True)
