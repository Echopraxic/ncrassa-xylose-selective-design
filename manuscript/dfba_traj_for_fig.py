import logging, warnings; logging.disable(logging.CRITICAL); warnings.filterwarnings("ignore")
import numpy as np, sys
sys.path.insert(0,".")
import dfba_ccr as d, ncrassa_common as nc
m=nc.load_model(); nc.set_minimal_base(m)
a=float(np.median([0.757,0.989,0.874,0.998,0.999,0.954]))
for name,ko,cre in [("WT",[],False),("D1_cre1",d.STRAINS["D1"],False),("D1_dcre1",d.STRAINS["D1"],True)]:
    df=d.simulate(m,ko,cre,a,3.0); df.to_csv(f"manuscript/data/traj_{name}.csv",index=False); print(name,len(df),flush=True)
