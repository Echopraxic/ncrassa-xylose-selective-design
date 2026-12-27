#!/usr/bin/env python3
"""
design4_score.py -- score the designs from the anchored depth-4 search against the user's goals.

For every verified minimal design (plus the reference designs D1 and D2') we report
  * leak tolerance : worst sugar growth (rel. WT) when every deleted step keeps 5 / 10 / 25 % of its
                     wild-type flux; largest residual activity that still keeps sugars <= 5 %
  * glucose assimilation capacity : maximum glucose uptake (mmol/gDW/h) the strain can sustain while
                     growing on xylose at >= 50 % of its xylose-only rate.  This is the best FBA proxy for
                     sugar-phosphate influx; a lower value means less glucose can pile up.  FBA cannot see
                     the toxicity itself.
  * family          : 'artifact-suspect' if it uses isoprenoid/sterol-pathway steps (the HMG-CoA-like family),
                      'TPI' if it relies on the triose-phosphate-isomerase pair, else 'mechanistic'.
Uses the annotation-corrected model (fba-2 is an aldolase) to match the search.
"""
import logging
import sys
import numpy as np
import pandas as pd
from cobra.flux_analysis import pfba
import ncrassa_common as nc

SUG = ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose", "sugar:galactose",
       "sugar:sucrose", "sugar:maltose", "sugar:lactose"]
GLC_EX = nc.SUGARS["beta-glucose"]
STEROL_SUBS = ("PWY-6075", "PWY-6074", "PWY-5120", "PWY-6073", "PWY-7154", "PWY-7924")   # ergosterol / zymosterol / GGPP


def load():
    m = nc.load_model()
    nc.set_minimal_base(m)
    for rid in nc.resolve_rxn_ids(m, ("F16ALDOLASE-RXN-L2R", "F16ALDOLASE-RXN-R2L")):
        m.reactions.get_by_id(rid).gene_reaction_rule = " or ".join(nc.canon_ids(m, ["NCU07807", "NCU04401"]))
    return m


def family(m, genes):
    if {"NCU07550", "NCU10106"} <= {g.replace(".5", "") for g in genes}:
        return "TPI"
    for g in genes:
        for r in m.genes.get_by_id(g).reactions:
            if any(k in (r.subsystem or "") for k in STEROL_SUBS):
                return "artifact-suspect"
    return "mechanistic"


AA_ORG = None


def leak_profile(m, genes, rates, conds, wt, ref):
    blocked = nc.blocked_reactions(m, [m.genes.get_by_id(g) for g in genes])
    out = {}
    for f in (0.05, 0.10, 0.25):
        worst = 0.0
        for c in SUG:
            with m:
                for rid in blocked:
                    r = m.reactions.get_by_id(rid)
                    v = abs(ref.get(rid, 0.0)) or 10.0
                    r.upper_bound = min(r.upper_bound, f * v)
                    r.lower_bound = max(r.lower_bound, -f * v)
                nc.apply_carbon(m, conds[c][1], rates[c])
                worst = max(worst, m.slim_optimize(error_value=0.0) / wt[c])
        out[f] = worst
        aa = []
        for c in conds:
            if (c.startswith("aa:") or c.startswith("organic:")) and wt[c] >= 0.01:
                with m:
                    for rid in blocked:
                        r = m.reactions.get_by_id(rid)
                        v = abs(ref.get(rid, 0.0)) or 10.0
                        r.upper_bound = min(r.upper_bound, f * v)
                        r.lower_bound = max(r.lower_bound, -f * v)
                    nc.apply_carbon(m, conds[c][1], rates[c])
                    aa.append(m.slim_optimize(error_value=0.0) / wt[c])
        out[("nonsugar", f)] = float(np.mean(aa))
    return out


def glucose_capacity(m, genes, rates, conds):
    with m:
        for g in genes:
            m.genes.get_by_id(g).knock_out()
        nc.apply_carbon(m, conds["target:xylose"][1], rates["target:xylose"])
        base = m.slim_optimize(error_value=0.0)
        if base < 1e-6:
            return np.nan
        for sid in list(nc.SUGARS.values()) + [GLC_EX]:
            ex = m.reactions.get_by_id(sid)
            if sid.endswith("R2L"):
                ex.upper_bound = 0.0          # no secretion of any sugar: glucose must be assimilated, not looped out
        bio = m.reactions.get_by_id("biomass")
        bio.lower_bound = 0.5 * base
        m.reactions.get_by_id(GLC_EX).lower_bound = -200.0
        m.objective = GLC_EX
        m.objective.direction = "min"
        v = m.slim_optimize(error_value=np.nan)
        return -v if v == v else np.nan


def main():
    logging.disable(logging.CRITICAL)
    src = sys.argv[1] if len(sys.argv) > 1 else "designs4_results/triples.csv"
    D = pd.read_csv(src)
    D = D[D.verified & D.minimal].drop_duplicates("genes")
    refs = pd.DataFrame({"genes": ["NCU00629.5;NCU09111.5", "NCU04401.5;NCU07807.5;NCU09111.5"], "size": [2, 3],
                         "verified": True, "minimal": True, "label": ["D1 (reference)", "D2' (reference)"]})
    D = pd.concat([refs, D], ignore_index=True)
    m = load()
    rates, conds = nc.carbon_rates(m), nc.all_conditions()
    wt = nc.growth_all_conditions(m, rates)
    with m:
        nc.apply_carbon(m, conds["sugar:beta-glucose"][1], rates["sugar:beta-glucose"])
        ref = pfba(m).fluxes.to_dict()
    rows = []
    for _, r in D.iterrows():
        genes = nc.canon_ids(m, r.genes.split(";"))
        lp = leak_profile(m, genes, rates, conds, wt, ref)
        tol = max([f for f in (0.05, 0.10, 0.25) if lp[f] <= 0.05], default=0.0)
        rows.append({"label": r.get("label", ""), "genes": r.genes, "size": len(genes),
                     "xylose_rel": r.get("xylose_rel", np.nan), "aa_mean": r.get("aa_mean", np.nan),
                     "organic_mean": r.get("organic_mean", np.nan), "family": family(m, genes),
                     "sugar_at_5pct_resid": round(lp[0.05], 3), "sugar_at_10pct_resid": round(lp[0.10], 3),
                     "sugar_at_25pct_resid": round(lp[0.25], 3), "nonsugar_at_5pct_resid": round(lp[("nonsugar", 0.05)], 3), "tolerates_resid_up_to": tol,
                     "glucose_capacity": round(glucose_capacity(m, genes, rates, conds), 2)})
    S = pd.DataFrame(rows)
    S.to_csv("designs4_scored.csv", index=False)
    pd.set_option("display.width", 260)
    pd.set_option("display.max_colwidth", 52)
    print(S.sort_values(["family", "tolerates_resid_up_to", "glucose_capacity"], ascending=[True, False, True]).to_string(index=False))


if __name__ == "__main__":
    main()
