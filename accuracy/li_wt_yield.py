"""Item 4: does predicted WT growth per unit carbon rank Li 2026 WT mycelial mass across carbon sources?  Then test GAM/NGAM variation."""
import logging, sys, cobra, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, "."); logging.disable(logging.CRITICAL)
import ncrassa_common as nc
SHEETS = {"Glucose": "sugar:beta-glucose", "Xylose": "target:xylose", "Galactose": "sugar:galactose", "Arabinose": None, "Mannose": None, "Rhamnose": None, "Galacturonic_Acid": None, "Glucuronic_Acid": None}
wtmass = {}
for k in SHEETS:
    d = pd.read_csv(f"external_data/li2026_csv/mmc6__{k}.csv").iloc[:, :4]; d.columns = ["gene", "mat", "carbon", "mass"]
    d["mass"] = pd.to_numeric(d["mass"], errors="coerce"); w = d[d.gene.astype(str).str.strip() == "WT"].mass.dropna()
    wtmass[k] = (w.mean(), len(w))
print({k: (round(v[0], 3), v[1]) for k, v in wtmass.items()})
m0 = cobra.io.read_sbml_model(sys.argv[1] if len(sys.argv) > 1 else "merge/ncrassa_merged_v0.2_core.xml")
cd = nc.all_conditions(); print([c for c in cd if any(t in c.lower() for t in ("arab", "mann", "rham", "galacturon", "glucuron"))])
EX = {"Glucose": "GLC-TRANS-RXN-R2L", "Xylose": "XYLOSE-TRANS-RXN-R2L", "Galactose": "GALACTOSE-TRANS-RXN-R2L", "Arabinose": "BETA-L-ARABINOSE-TRANS-RXN-R2L",
      "Mannose": "MANNOSE-TRANS-RXN-R2L", "Rhamnose": "RHAMNOSE-TRANS-RXN-R2L", "Galacturonic_Acid": "D-GALACTURONATE-TRANS-RXN-R2L"}
print({k: (v in m0.reactions) for k, v in EX.items()})
def predict(m, gam=None, ngam_mult=None):
    out = {}
    for k, ex in EX.items():
        if ex not in m.reactions: out[k] = np.nan; continue
        with m:
            nc.set_minimal_base(m)
            if gam is not None:
                b = m.reactions.biomass; b.add_metabolites({m.metabolites.ATP: -(gam - 48.0), m.metabolites.ADP: (gam - 48.0), m.metabolites.Pi: (gam - 48.0), m.metabolites.WATER: -(gam - 48.0)})
            nc.apply_carbon(m, ex, nc.C_BUDGET / nc.n_carbon(m, ex)); out[k] = m.slim_optimize(error_value=0.0)
    return out
base = predict(m0)
obs = {k: v[0] for k, v in wtmass.items() if k != "Glucuronic_Acid"}
tab = pd.DataFrame({"obs_mass": obs, "pred_mu": base}); print(tab.round(3).to_string())
ok = tab.dropna(); rho = spearmanr(ok.obs_mass, ok.pred_mu); print("Spearman WT mass vs predicted growth, n=%d: rho %.2f p %.3f" % (len(ok), rho.correlation, rho.pvalue))
for gam in (24, 36, 48, 60, 72, 96):
    p = predict(m0, gam=gam); t = pd.DataFrame({"o": obs, "p": p}).dropna(); print("GAM", gam, "rho %.2f" % spearmanr(t.o, t.p).correlation, {k: round(v, 3) for k, v in p.items()})
tab.to_csv("accuracy/li_wt_yield.csv")
