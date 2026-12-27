"""Would D2' survive if the unmodelled gene NCU09470 (listed by Li 2026 at the aldolase step; function unknown; Wu counts ~0; Ahn: homokaryon available) were an extra aldolase isozyme?
Adds it as an isozyme to every aldolase reaction in memory only, then re-scores designs (relative growth, carbon-normalised media)."""
import logging, sys
import numpy as np, pandas as pd, cobra
sys.path.insert(0, ".")
import ncrassa_common as nc
logging.disable(logging.CRITICAL)
G = {"G6PDH": "NCU09111", "PFK": "NCU00629", "fba1": "NCU07807", "fba2": "NCU04401", "fba3": "NCU09470"}
DES = {"WT": [], "D1 (PFK+G6PDH)": ["PFK", "G6PDH"], "fba1+fba2": ["fba1", "fba2"],
       "D2' (fba1+fba2+G6PDH)": ["fba1", "fba2", "G6PDH"], "D2'+NCU09470 (4 genes)": ["fba1", "fba2", "G6PDH", "fba3"]}
rows = []
for variant in ("as_built", "NCU09470_added_as_isozyme"):
    m = cobra.io.read_sbml_model("merge/ncrassa_merged_v0.1_core.xml")
    if variant != "as_built":
        for r in m.reactions:
            if r.gene_reaction_rule.strip() == "NCU07807 or NCU04401":
                r.gene_reaction_rule = "NCU07807 or NCU04401 or NCU09470"
    with m:
        nc.set_minimal_base(m); r_ = nc.carbon_rates(m); cd = nc.all_conditions(); wt = nc.growth_all_conditions(m, r_)
    sug = [c for c in cd if c.startswith("sugar:") and wt[c] > 0.01]; aa = [c for c in cd if c.startswith("aa:") and wt[c] > 0.01]
    org = [c for c in cd if c.startswith("organic:") and wt[c] > 0.01]
    for dn, gl in DES.items():
        if "fba3" in gl and "NCU09470" not in m.genes: continue
        def g_(c):
            with m:
                nc.set_minimal_base(m)
                for g in gl: m.genes.get_by_id(G[g]).knock_out()
                nc.apply_carbon(m, cd[c][1], r_[c]); return m.slim_optimize(error_value=0) / wt[c]
        rows.append({"variant": variant, "design": dn, "xylose": round(g_("target:xylose"), 2), "worst_sugar": round(max(g_(c) for c in sug), 2),
                     "mean_aa": round(float(np.mean([g_(c) for c in aa])), 2), "mean_organic": round(float(np.mean([g_(c) for c in org])), 2)})
df = pd.DataFrame(rows); print(df.to_string(index=False)); df.to_csv("merge/paralog_sensitivity.csv", index=False)
