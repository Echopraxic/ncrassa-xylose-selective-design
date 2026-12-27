#!/usr/bin/env python3
"""
ccr_phase_sweep.py -- alpha x tau phase sweep of the dynamic CCR prediction, for the
referee point that the "both designs stall unless CRE-1 repression is relieved"
conclusion was supported only by a few scattered parameter values in running text.

Sweeps the two parameters the conclusion is sensitive to:
  alpha  repression strength, 0.50 - 1.00 (the measured band is 0.76 - 1.00; the
         sweep deliberately extends BELOW the data to show where the conclusion
         would break if repression were weaker than measured)
  tau    derepression lag, 0 - 6 h

for wild type, D1 (PFK + G6PDH) and D2' (fba-1 + fba-2 + G6PDH). The annotation
correction (fba-2 an isozyme of fructose-1,6-bisphosphate aldolase) is applied for
every strain so all three are compared in the same model; it is irrelevant to WT
and D1, which do not involve the aldolases.

Readout: hours to consume 90% of the xylose. A run that never gets there inside
96 h is a stall. The theta (sensing threshold) and Vmax sensitivity already in
dfba_ccr.py is unchanged and is not repeated here.

Output: ccr_sweep_results/
  phase.csv      one row per (strain, alpha, tau)
  phase.json     the stall boundary per strain and the measured-band summary
"""
import itertools
import json
import logging
import multiprocessing as mp
import os
import time
import warnings

import numpy as np
import pandas as pd

ALPHAS = [round(0.50 + 0.025 * i, 3) for i in range(21)]     # 0.500 .. 1.000
TAUS = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
ALPHA_MEASURED = (0.757, 1.000)        # band spanned by the six CRE-1-linked genes
ALPHA_MEDIAN = 0.9715                  # median of the six (manuscript reports 0.97)
STALL_XYL_PCT = 10.0                   # <10% of the xylose consumed in 96 h = stalled

STRAINS = {
    "WT": [],
    "D1": ["NCU00629.5", "NCU09111.5"],                       # PFK, G6PDH
    "D2prime": ["NCU04401.5", "NCU07807.5", "NCU09111.5"],    # fba-2, fba-1, G6PDH
}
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
    strain, alpha, tau, cre1_deleted = task
    import dfba_ccr as d
    df = d.simulate(_W["m"], STRAINS[strain], cre1_deleted, alpha, tau)
    s = d.summarise(df, f"{strain} a={alpha} tau={tau}")
    return {"strain": strain, "alpha": alpha, "tau": tau,
            "cre1": "deleted" if cre1_deleted else "intact",
            "t_xyl90": s["t_xyl_90pct_gone"], "xyl_pct": s["xyl_consumed_pct"],
            "glc_pct": s["glc_consumed_pct"], "biomass": s["biomass_final"],
            "hours_repressed": s["hours_repressed"]}


def main(out="ccr_sweep_results", workers=None):
    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    os.makedirs(out, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.FileHandler(os.path.join(out, "run.log"), mode="w"),
                                  logging.StreamHandler()])
    t0 = time.time()
    tasks = [(s, a, t, False) for s in STRAINS for a, t in itertools.product(ALPHAS, TAUS)]
    tasks += [(s, 0.0, 0.0, True) for s in STRAINS]          # delta-cre-1 reference
    logging.info("simulations: %d on %d workers", len(tasks), workers)
    with mp.Pool(workers, initializer=_init) as P:
        rows = P.map(_job, tasks, chunksize=1)
    D = pd.DataFrame(rows)
    D.to_csv(os.path.join(out, "phase.csv"), index=False)
    logging.info("swept in %.1f min", (time.time() - t0) / 60)

    summary = {"alphas": ALPHAS, "taus": TAUS, "alpha_measured_band": ALPHA_MEASURED,
               "alpha_median": ALPHA_MEDIAN, "stall_threshold_xyl_pct": STALL_XYL_PCT,
               "strains": {}}
    for s in STRAINS:
        d = D[(D.strain == s) & (D.cre1 == "intact")]
        dk = D[(D.strain == s) & (D.cre1 == "deleted")].iloc[0]
        stalled = d[d.xyl_pct < STALL_XYL_PCT]
        ok = d[d.xyl_pct >= STALL_XYL_PCT]
        inband = d[(d.alpha >= ALPHA_MEASURED[0]) & (d.alpha <= ALPHA_MEASURED[1])]
        summary["strains"][s] = {
            "n_grid": int(len(d)),
            "n_stalled": int(len(stalled)),
            "frac_stalled": round(len(stalled) / max(1, len(d)), 4),
            "lowest_alpha_that_stalls_at_any_tau":
                (float(stalled.alpha.min()) if len(stalled) else None),
            "highest_alpha_that_never_stalls":
                (float(ok.alpha.max()) if len(ok) else None),
            "stall_boundary_alpha_by_tau": {
                str(t): (float(g[g.xyl_pct < STALL_XYL_PCT].alpha.min())
                         if (g.xyl_pct < STALL_XYL_PCT).any() else None)
                for t, g in d.groupby("tau")},
            "within_measured_band": {
                "n": int(len(inband)), "n_stalled": int((inband.xyl_pct < STALL_XYL_PCT).sum()),
                "frac_stalled": round(float((inband.xyl_pct < STALL_XYL_PCT).mean()), 4),
                "t_xyl90_min": (None if inband.t_xyl90.isna().all() else float(np.nanmin(inband.t_xyl90))),
                "t_xyl90_max": (None if inband.t_xyl90.isna().all() else float(np.nanmax(inband.t_xyl90)))},
            "delta_cre1": {"t_xyl90": (None if pd.isna(dk.t_xyl90) else float(dk.t_xyl90)),
                           "xyl_pct": float(dk.xyl_pct), "biomass": float(dk.biomass)},
        }
    with open(os.path.join(out, "phase.json"), "w") as f:
        json.dump(summary, f, indent=2)
    for s, v in summary["strains"].items():
        logging.info("%s: %d/%d grid points stall; in measured band %d/%d stall; dcre-1 t_xyl90=%s",
                     s, v["n_stalled"], v["n_grid"], v["within_measured_band"]["n_stalled"],
                     v["within_measured_band"]["n"], v["delta_cre1"]["t_xyl90"])
    logging.info("DONE %.1f min", (time.time() - t0) / 60)


if __name__ == "__main__":
    mp.freeze_support()
    main()
