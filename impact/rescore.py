"""Rescore every design found in the paper's searches (pairs, triples, quad) on merged v0.1 and v0.2 (core) models.
Phenotype per design: xylose rel, worst sugar rel, mean amino-acid rel, mean organic-acid rel (carbon-normalised minimal media)."""
import logging, sys, cobra, numpy as np, pandas as pd
sys.path.insert(0, "."); logging.disable(logging.CRITICAL)
import ncrassa_common as nc
def prep(path):
    m = cobra.io.read_sbml_model(path)
    with m:
        nc.set_minimal_base(m); r = nc.carbon_rates(m); wt = nc.growth_all_conditions(m, r)
    return m, r, wt
def phen(m, r, wt, genes):
    cd = nc.all_conditions(); ids = []
    for g in genes:
        x = nc.resolve_gene_id(m, g)
        if x is None: return None
        ids.append(x.id)
    sug = [c for c in cd if c.startswith("sugar:") and wt[c] > 0.01]; aa = [c for c in cd if c.startswith("aa:") and wt[c] > 0.01]; org = [c for c in cd if c.startswith("organic:") and wt[c] > 0.01]
    def g_(c):
        with m:
            nc.set_minimal_base(m)
            for i in ids: m.genes.get_by_id(i).knock_out()
            nc.apply_carbon(m, cd[c][1], r[c]); return m.slim_optimize(error_value=0) / wt[c]
    x = g_("target:xylose"); s = max(g_(c) for c in sug); a = float(np.mean([g_(c) for c in aa])); o = float(np.mean([g_(c) for c in org]))
    cls = "none" if (x < .5) else ("sugar-selective" if s <= 0.05 else "no-selectivity")
    if cls == "sugar-selective": cls = "sugar-null" if (a >= .5 and o >= .5) else ("xylose-only" if (a < .1 and o < .1) else "mixed")
    return dict(xylose=round(x, 3), worst_sugar=round(s, 3), aa=round(a, 3), organic=round(o, 3), cls=cls)
if __name__ == "__main__":
    designs = {}
    for _, r in pd.read_csv("triples_results/triples.csv").iterrows(): designs[tuple(r.genes.replace(".5", "").split(";"))] = "triple"
    for _, r in pd.read_csv("enum_results/hits_pairs.csv").iterrows(): designs[tuple(sorted([r.gene1.replace(".5", ""), r.gene2.replace(".5", "")]))] = "pair"
    for _, r in pd.read_csv("designs4_results/triples.csv").iterrows(): designs[tuple(r.genes.replace(".5", "").split(";"))] = "quad"
    for k, v in {("NCU00629", "NCU09111"): "D1", ("NCU07807", "NCU04401", "NCU09111"): "D2prime", ("NCU07807", "NCU09111"): "D2"}.items(): designs[k] = v
    out = []
    for name, path in (("v0.1", "merge/ncrassa_merged_v0.1_core.xml"), ("v0.2", "merge/ncrassa_merged_v0.2_core.xml")):
        m, r, wt = prep(path)
        for genes, kind in designs.items():
            p = phen(m, r, wt, genes)
            out.append(dict(model=name, kind=kind, genes=";".join(genes), **(p or dict(cls="gene absent"))))
    d = pd.DataFrame(out); d.to_csv("impact/rescore_designs.csv", index=False)
    print(d.groupby(["model", "kind", "cls"]).size().to_string())
    print(d[d.kind.isin(["D1", "D2prime", "D2"])].to_string(index=False))
