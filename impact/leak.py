"""Leak tolerance of D1 and D2' (residual fraction of the reference flux through every reaction the deleted genes disable) on v0.1 vs v0.2."""
import logging, sys, cobra, numpy as np, pandas as pd
from cobra.flux_analysis import pfba
sys.path.insert(0, "."); logging.disable(logging.CRITICAL)
import ncrassa_common as nc
D = {"D1": ["NCU00629", "NCU09111"], "D2prime": ["NCU07807", "NCU04401", "NCU09111"]}
rows = []
for name, path in (("v0.1", "merge/ncrassa_merged_v0.1_core.xml"), ("v0.2", "merge/ncrassa_merged_v0.2_core.xml")):
    m = cobra.io.read_sbml_model(path); nc.set_minimal_base(m); r = nc.carbon_rates(m); cd = nc.all_conditions(); wt = nc.growth_all_conditions(m, r)
    sugs = [c for c in cd if c.startswith("sugar:") and wt[c] > .01]; aa = [c for c in cd if c.startswith("aa:") and wt[c] > .01]; org = [c for c in cd if c.startswith("organic:") and wt[c] > .01]
    with m:
        nc.apply_carbon(m, cd["sugar:beta-glucose"][1], r["sugar:beta-glucose"]); ref = pfba(m).fluxes.to_dict()
    for dn, gl in D.items():
        gs = [nc.resolve_gene_id(m, g).id for g in gl]; rx = sorted({x.id for g in gs for x in m.genes.get_by_id(g).reactions})
        for f in (0, 0.01, 0.05, 0.10, 0.25):
            res = {}
            for c in sugs + ["target:xylose"] + aa + org:
                with m:
                    for rid in rx:
                        x = m.reactions.get_by_id(rid); v = abs(ref.get(rid, 0.0)) or 10.0
                        x.upper_bound = min(x.upper_bound, f * v); x.lower_bound = max(x.lower_bound, -f * v)
                    nc.apply_carbon(m, cd[c][1], r[c]); res[c] = m.slim_optimize(error_value=0.0) / wt[c]
            rows.append(dict(model=name, design=dn, residual=f, xylose=round(res["target:xylose"], 3), sugar_max=round(max(res[c] for c in sugs), 3),
                             aa_mean=round(float(np.mean([res[c] for c in aa])), 3), organic_mean=round(float(np.mean([res[c] for c in org])), 3)))
d = pd.DataFrame(rows); d.to_csv("impact/leak_tolerance.csv", index=False); print(d.to_string(index=False))
