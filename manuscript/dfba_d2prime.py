import logging, warnings; logging.disable(logging.CRITICAL); warnings.filterwarnings("ignore")
import numpy as np, sys
sys.path.insert(0,".")
import dfba_ccr as d, ncrassa_common as nc
m=nc.load_model(); nc.set_minimal_base(m)
for rid in ("F16ALDOLASE-RXN-L2R","F16ALDOLASE-RXN-R2L"): m.reactions.get_by_id(rid).gene_reaction_rule="NCU07807.5 or NCU04401.5"
a=float(np.median([0.757,0.989,0.874,0.998,0.999,0.954])); ko=["NCU04401.5","NCU07807.5","NCU09111.5"]
for name,cre in [("D2p_cre1",False),("D2p_dcre1",True)]:
    df=d.simulate(m,ko,cre,a,3.0); df.to_csv(f"manuscript/data/traj_{name}.csv",index=False); s=d.summarise(df,name)
    print(name,"t_xyl90",s["t_xyl_90pct_gone"],"| xylose used %.0f%%"%s["xyl_consumed_pct"],"| glucose used %.0f%%"%s["glc_consumed_pct"],"| biomass %.2f"%s["biomass_final"],flush=True)
