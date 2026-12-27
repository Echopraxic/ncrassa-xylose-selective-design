#!/usr/bin/env python3
"""
dfba_ccr.py -- dynamic FBA of a glucose + xylose batch with explicit CCR.

Replaces the inert v1 "diauxic" simulation (sugar-only Phase 1, so the CCR rule
could not change the result).  Here glucose AND xylose are present together.

CRE-1 is NOT in iJDZ836, so CCR is an explicit, PARAMETERISED rule, not a
mechanistic model of CRE-1:
  * glucose sensed  <=> [Glc] > THETA (extracellular concentration; sensing does
    NOT depend on glucose being metabolised -- a hexokinase/transceptor signal).
  * while sensed, xylose-uptake capacity is multiplied by (1 - ALPHA).
  * after glucose falls below THETA, repression persists for TAU more hours
    (derepression lag; the "kinetic" cost of CRE-1 that FBA cannot see).
  * a cre-1 deletion strain has ALPHA = 0 and TAU = 0.
ALPHA range 0.76-1.00 is the span of the repression ratios 1 - (expr on sucrose /
expr on xylose) for the six CRE-1-linked genes: 0.757, 0.874, 0.954, 0.989, 0.998,
0.999 (median 0.9715). These are derived from Wu et al. (2020) Dataset S1 by
wu_alpha.py, not read off a figure.

Kinetic parameters (Vmax, Km, THETA) are generic assumptions, varied in
sensitivity runs; they are not measured values.
"""
import logging
import os
import itertools

import numpy as np
import pandas as pd

import ncrassa_common as nc

OUT = "dfba_results"
GLC_RXN = nc.SUGARS["beta-glucose"]
XYL_RXN = nc.TARGET["xylose"]

VMAX_GLC, KM_GLC = 10.0, 0.5       # mmol gDW-1 h-1, mM
VMAX_XYL, KM_XYL = 10.0, 2.0
THETA = 0.2                        # mM glucose sensing threshold
S0_GLC, S0_XYL, X0 = 28.0, 33.0, 0.01   # ~5 g/L each, 0.01 gDW/L
DT, TMAX = 0.25, 96.0

STRAINS = {
    "WT": [], "D1": ["NCU00629.5", "NCU09111.5"], "D2": ["NCU07807.5", "NCU00837.5"],
}


def simulate(model, ko, cre1_deleted, alpha, tau, vmax_glc=VMAX_GLC, theta=THETA):
    X, G, Xy = X0, S0_GLC, S0_XYL
    t, below_since = 0.0, None
    rows = []
    with model:
        for g in nc.canon_ids(model, ko):
            model.genes.get_by_id(g).knock_out()
        ex_g = model.reactions.get_by_id(GLC_RXN)
        ex_x = model.reactions.get_by_id(XYL_RXN)
        while t < TMAX and X < 50:
            sensed = G > theta
            if sensed:
                below_since = None
            elif below_since is None:
                below_since = t
            repressed = (not cre1_deleted) and (sensed or (below_since is not None and t - below_since < tau))
            a = 0.0 if cre1_deleted else (alpha if repressed else 0.0)
            vg = vmax_glc * G / (KM_GLC + G)
            vx = VMAX_XYL * (1 - a) * Xy / (KM_XYL + Xy)
            # substrate cannot be over-consumed in one step
            vg = min(vg, G / (X * DT + 1e-12))
            vx = min(vx, Xy / (X * DT + 1e-12))
            ex_g.lower_bound, ex_x.lower_bound = -vg, -vx
            sol = model.optimize()
            mu = sol.objective_value if sol.status == "optimal" else 0.0
            ug = max(-sol.fluxes[GLC_RXN], 0.0) if sol.status == "optimal" else 0.0
            ux = max(-sol.fluxes[XYL_RXN], 0.0) if sol.status == "optimal" else 0.0
            rows.append((t, X, G, Xy, mu, ug, ux, repressed))
            X += mu * X * DT
            G = max(G - ug * X * DT, 0.0)
            Xy = max(Xy - ux * X * DT, 0.0)
            t += DT
    return pd.DataFrame(rows, columns=["t", "X", "glc", "xyl", "mu", "u_glc", "u_xyl", "repressed"])


def summarise(df, label, **kw):
    def first(cond):
        i = np.argmax(cond) if cond.any() else None
        return float(df["t"].iloc[i]) if i is not None else np.nan
    xyl0 = df["xyl"].iloc[0]
    return {"run": label, **kw,
            "biomass_final": df["X"].iloc[-1],
            "t_glc_90pct_gone": first((df["glc"] <= 0.1 * S0_GLC).values),
            "t_xyl_90pct_gone": first((df["xyl"] <= 0.1 * xyl0).values),
            "xyl_consumed_pct": 100 * (1 - df["xyl"].iloc[-1] / xyl0),
            "glc_consumed_pct": 100 * (1 - df["glc"].iloc[-1] / S0_GLC),
            "hours_repressed": float(df["repressed"].sum() * DT),
            "t_end": float(df["t"].iloc[-1])}


def main():
    os.makedirs(OUT, exist_ok=True)
    logging.disable(logging.CRITICAL)
    m = nc.load_model()
    nc.set_minimal_base(m)
    rows, traj = [], {}
    ALPHAS = [0.76, 0.90, 1.00]
    TAUS = [0.0, 3.0, 6.0]
    for sname, ko in STRAINS.items():
        for cre in (False, True):
            if cre:
                df = simulate(m, ko, True, 0.0, 0.0)
                rows.append(summarise(df, f"{sname} dcre-1", strain=sname, cre1="deleted", alpha=0.0, tau=0.0))
                traj[(sname, "dcre1", 0.0, 0.0)] = df
                continue
            for a, tau in itertools.product(ALPHAS, TAUS):
                df = simulate(m, ko, False, a, tau)
                rows.append(summarise(df, f"{sname} cre-1+ a={a} tau={tau}", strain=sname, cre1="intact", alpha=a, tau=tau))
                traj[(sname, "cre1", a, tau)] = df
                print(rows[-1]["run"], f"| biomass {rows[-1]['biomass_final']:.2f} | xyl used {rows[-1]['xyl_consumed_pct']:.0f}% | glc used {rows[-1]['glc_consumed_pct']:.0f}%", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(OUT, "dfba_summary.csv"), index=False)
    for (s, c, a, tau), df in traj.items():
        if (c == "dcre1") or (a == 0.90 and tau in (0.0, 6.0)):
            df.to_csv(os.path.join(OUT, f"traj_{s}_{c}_a{a}_tau{tau}.csv"), index=False)

    # sensitivity: sensing threshold and glucose uptake capacity for the headline contrast
    sens = []
    for th, vg in itertools.product([0.05, 0.2, 1.0], [2.0, 10.0]):
        for sname in ("D1", "D2"):
            for cre in (False, True):
                df = simulate(m, STRAINS[sname], cre, 0.90, 3.0, vmax_glc=vg, theta=th)
                sens.append(summarise(df, f"{sname} {'dcre-1' if cre else 'cre-1+'}", strain=sname,
                                      cre1="deleted" if cre else "intact", theta=th, vmax_glc=vg))
    pd.DataFrame(sens).to_csv(os.path.join(OUT, "dfba_sensitivity.csv"), index=False)
    print("\nSENSITIVITY (alpha=0.9, tau=3 h)")
    print(pd.DataFrame(sens)[["strain", "cre1", "theta", "vmax_glc", "biomass_final", "xyl_consumed_pct",
                              "glc_consumed_pct"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
