#!/usr/bin/env python3
"""
ccr_boundary_refine.py -- locate the stall boundary in alpha precisely, and test
whether the "stall" is a true stall or only slower than the 96 h simulation window.

Why: the coarse sweep (ccr_phase_sweep.py) puts the boundary between alpha = 0.95
(reaches 90% xylose, 29-92 h) and alpha = 0.975 (does not reach it in 96 h). The
measured median repression strength is 0.9715, i.e. ON the boundary, so the whole
"both designs stall" conclusion turns on where exactly it falls and on the
simulation horizon. Mechanistically the designs are never permanently blocked:
they assimilate glucose slowly up to the biomass carbohydrate demand, so glucose
falls below the sensing threshold eventually and repression lifts. Whether that
happens inside 96 h is a horizon question, and the manuscript must say which it
means.

Grid: alpha 0.950-1.000 step 0.005, tau = 3 h (the boundary was tau-independent in
the coarse sweep), for D1 and D2'. Each point is run at the 96 h horizon the
manuscript uses AND at a 480 h horizon to separate "stalled" from "slow".

Output: ccr_sweep_results/boundary.csv, boundary.json
"""
import json
import logging
import multiprocessing as mp
import os
import time
import warnings

import pandas as pd

ALPHAS = [round(0.950 + 0.005 * i, 4) for i in range(11)]    # 0.950 .. 1.000
TAU = 3.0
HORIZONS = [96.0, 480.0]
STRAINS = {"D1": ["NCU00629.5", "NCU09111.5"],
           "D2prime": ["NCU04401.5", "NCU07807.5", "NCU09111.5"]}
MEASURED_MEDIAN = 0.9715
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
    strain, alpha, tmax = task
    import dfba_ccr as d
    old = d.TMAX
    try:
        d.TMAX = tmax
        df = d.simulate(_W["m"], STRAINS[strain], False, alpha, TAU)
        s = d.summarise(df, f"{strain} a={alpha} T={tmax}")
    finally:
        d.TMAX = old
    return {"strain": strain, "alpha": alpha, "horizon_h": tmax,
            "t_xyl90": s["t_xyl_90pct_gone"], "xyl_pct": s["xyl_consumed_pct"],
            "glc_pct": s["glc_consumed_pct"], "biomass": s["biomass_final"],
            "hours_repressed": s["hours_repressed"], "t_end": s["t_end"]}


def main(out="ccr_sweep_results", workers=None):
    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    os.makedirs(out, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.FileHandler(os.path.join(out, "boundary.log"), mode="w"),
                                  logging.StreamHandler()])
    t0 = time.time()
    tasks = [(s, a, T) for s in STRAINS for a in ALPHAS for T in HORIZONS]
    logging.info("simulations: %d on %d workers", len(tasks), workers)
    with mp.Pool(workers, initializer=_init) as P:
        rows = P.map(_job, tasks, chunksize=1)
    D = pd.DataFrame(rows).sort_values(["strain", "horizon_h", "alpha"])
    D.to_csv(os.path.join(out, "boundary.csv"), index=False)

    summ = {"alphas": ALPHAS, "tau": TAU, "horizons": HORIZONS,
            "measured_median_alpha": MEASURED_MEDIAN, "strains": {}}
    for s in STRAINS:
        e = {}
        for T in HORIZONS:
            d = D[(D.strain == s) & (D.horizon_h == T)]
            reach = d[d.xyl_pct >= 10.0]
            fail = d[d.xyl_pct < 10.0]
            e[f"h{int(T)}"] = {
                "lowest_alpha_failing": (float(fail.alpha.min()) if len(fail) else None),
                "highest_alpha_reaching": (float(reach.alpha.max()) if len(reach) else None),
                "t_xyl90_by_alpha": {str(r.alpha): (None if pd.isna(r.t_xyl90) else float(r.t_xyl90))
                                     for r in d.itertuples()},
                "xyl_pct_by_alpha": {str(r.alpha): round(float(r.xyl_pct), 2) for r in d.itertuples()},
            }
        summ["strains"][s] = e
    with open(os.path.join(out, "boundary.json"), "w") as f:
        json.dump(summ, f, indent=2)
    for s, e in summ["strains"].items():
        for h, v in e.items():
            logging.info("%s %s: lowest alpha failing=%s | highest reaching=%s",
                         s, h, v["lowest_alpha_failing"], v["highest_alpha_reaching"])
    logging.info("DONE %.1f min", (time.time() - t0) / 60)


if __name__ == "__main__":
    mp.freeze_support()
    main()
