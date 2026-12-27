#!/usr/bin/env python3
"""
ccr_panel_data.py -- one internally consistent dataset for the Fig. 5d panel.

The coarse sweep (ccr_phase_sweep.py) ran a 96 h horizon and the refinement
(ccr_boundary_refine.py) ran 480 h over a narrow alpha range, so the two cannot be
plotted on one axis without mixing horizons. This runs the full alpha range at a
single 480 h horizon so the panel shows true completion times, and repeats three
alpha values at tau = 0 and 6 h to evidence the tau-independence at that horizon.

Output: ccr_sweep_results/panel.csv
"""
import logging
import multiprocessing as mp
import os
import time
import warnings

import pandas as pd

ALPHAS = [round(0.50 + 0.025 * i, 3) for i in range(21)]
TAU_MAIN = 3.0
TAU_CHECK = [0.0, 6.0]
ALPHA_CHECK = [0.80, 0.90, 0.95]
HORIZON = 480.0
STRAINS = {"D1": ["NCU00629.5", "NCU09111.5"],
           "D2prime": ["NCU04401.5", "NCU07807.5", "NCU09111.5"],
           "WT": []}
_W = {}


def _init():
    logging.disable(logging.CRITICAL)
    warnings.filterwarnings("ignore")
    import ncrassa_common as nc
    m = nc.load_model()
    nc.set_minimal_base(m)
    for rid in ("F16ALDOLASE-RXN-L2R", "F16ALDOLASE-RXN-R2L"):
        m.reactions.get_by_id(rid).gene_reaction_rule = "NCU07807.5 or NCU04401.5"
    _W["m"] = m


def _job(task):
    strain, alpha, tau, cre1_del = task
    import dfba_ccr as d
    old = d.TMAX
    try:
        d.TMAX = HORIZON
        df = d.simulate(_W["m"], STRAINS[strain], cre1_del, alpha, tau)
        s = d.summarise(df, "x")
    finally:
        d.TMAX = old
    return {"strain": strain, "alpha": alpha, "tau": tau,
            "cre1": "deleted" if cre1_del else "intact", "horizon_h": HORIZON,
            "t_xyl90": s["t_xyl_90pct_gone"], "xyl_pct": s["xyl_consumed_pct"],
            "biomass": s["biomass_final"]}


def main(out="ccr_sweep_results", workers=None):
    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    os.makedirs(out, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.FileHandler(os.path.join(out, "panel.log"), mode="w"),
                                  logging.StreamHandler()])
    t0 = time.time()
    tasks = [(s, a, TAU_MAIN, False) for s in ("D1", "D2prime") for a in ALPHAS]
    tasks += [(s, a, t, False) for s in ("D1", "D2prime")
              for a in ALPHA_CHECK for t in TAU_CHECK]
    tasks += [(s, 0.0, 0.0, True) for s in STRAINS]
    tasks += [("WT", a, TAU_MAIN, False) for a in ALPHAS]
    logging.info("simulations: %d on %d workers (horizon %g h)", len(tasks), workers, HORIZON)
    with mp.Pool(workers, initializer=_init) as P:
        rows = P.map(_job, tasks, chunksize=1)
    D = pd.DataFrame(rows)
    D.to_csv(os.path.join(out, "panel.csv"), index=False)
    m = D[(D.strain == "D2prime") & (D.cre1 == "intact") & (D.tau == TAU_MAIN)]
    logging.info("D2prime tau=3: %s", m[["alpha", "t_xyl90", "xyl_pct"]].to_string(index=False))
    logging.info("DONE %.1f min", (time.time() - t0) / 60)


if __name__ == "__main__":
    mp.freeze_support()
    main()
