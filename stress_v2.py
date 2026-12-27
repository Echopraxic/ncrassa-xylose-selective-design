#!/usr/bin/env python3
"""
stress_v2.py -- robustness tests for the two candidate designs.

  D1  PFK + G6PDH            (sugar-null,   X2G-like)
  D2  aldolase + NCU00837.5  (xylose-only)

Tests: (1) leaky knockouts, (2) ATP-maintenance sweep, (3) linear MOMA,
       (4) standard vs loopless FVA on the pathway reactions,
       (5) mixed-sugar leak: where does the extra growth on glucose come from.
"""
import logging
import os
import re

import numpy as np
import pandas as pd
from cobra.flux_analysis import pfba, flux_variability_analysis, moma

import ncrassa_common as nc

OUT = "stress_results"
D1 = ["NCU00629.5", "NCU09111.5"]
D2 = ["NCU07807.5", "NCU00837.5"]
SUGS = ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose", "sugar:galactose",
        "sugar:sucrose", "sugar:maltose", "sugar:lactose"]


def ko(m, K):
    for g in K:
        m.genes.get_by_id(g).knock_out()


def mu(m, cond, rates, conds, K=(), extra=None):
    with m:
        ko(m, K)
        if extra:
            extra(m)
        nc.apply_carbon(m, conds[cond][1], rates[cond])
        return m.slim_optimize(error_value=0.0)


def rxns_of(m, genes):
    return sorted({r.id for g in genes for r in m.genes.get_by_id(g).reactions})


def leaky(m, rxn_ids, f, ref_flux):
    for rid in rxn_ids:
        r = m.reactions.get_by_id(rid)
        v = abs(ref_flux.get(rid, 0.0)) or 10.0
        r.upper_bound = min(r.upper_bound, f * v)
        r.lower_bound = max(r.lower_bound, -f * v)


def main():
    os.makedirs(OUT, exist_ok=True)
    logging.disable(logging.CRITICAL)
    m = nc.load_model()
    nc.set_minimal_base(m)
    rates, conds = nc.carbon_rates(m), nc.all_conditions()
    wt = nc.growth_all_conditions(m, rates)
    aa = [c for c in conds if c.startswith("aa:") and wt[c] > 0.01]
    org = [c for c in conds if c.startswith("organic:") and wt[c] > 0.01]
    designs = {"WT": [], "D1 PFK+G6PDH": nc.canon_ids(m, D1), "D2 aldolase+NCU00837.5": nc.canon_ids(m, D2)}
    lines = []

    def say(s=""):
        print(s)
        lines.append(s)

    # ---------------- 1. leaky knockouts ------------------------------------
    say("=== 1. LEAKY KNOCKOUTS: residual activity (fraction of WT flux) of BOTH deleted steps ===")
    fr = [0, 0.01, 0.05, 0.10, 0.25, 0.50]
    for name, K in [("D1 PFK+G6PDH", nc.canon_ids(m, D1)), ("D2 aldolase+NCU00837.5", nc.canon_ids(m, D2))]:
        rx = rxns_of(m, K)
        say(f"\n{name}  (reactions: {', '.join(r[:28] for r in rx)})")
        ref = {}
        for c in SUGS[:2] + ["target:xylose"]:
            with m:
                nc.apply_carbon(m, conds[c][1], rates[c])
                ref[c] = pfba(m).fluxes.to_dict()
        rows = []
        for f in fr:
            res = {}
            for c in SUGS + ["target:xylose"] + aa + org:
                if wt[c] < 0.01:
                    continue
                with m:
                    leaky_ref = ref.get(c) or ref["sugar:beta-glucose"]
                    leaky(m, rx, f, leaky_ref)
                    nc.apply_carbon(m, conds[c][1], rates[c])
                    res[c] = m.slim_optimize(error_value=0.0) / wt[c]
            rows.append({"residual": f, "xylose": res["target:xylose"],
                         "sugar_max": max(res[c] for c in SUGS if c in res),
                         "aa_mean": np.mean([res[c] for c in aa]), "organic_mean": np.mean([res[c] for c in org])})
        d = pd.DataFrame(rows).round(3)
        say(d.to_string(index=False))
        d.to_csv(os.path.join(OUT, f"leaky_{name.split()[0]}.csv"), index=False)

    # ---------------- 2. ATP maintenance ------------------------------------
    say("\n=== 2. ATP-MAINTENANCE (NGAM) SWEEP: xylose growth (h-1) | worst sugar rel to WT-at-same-NGAM ===")
    rows = []
    for mult in [0, 1, 2, 5, 10]:
        def setn(mm, mult=mult):
            mm.reactions.get_by_id("NGAM").lower_bound = 1.9 * mult
        wtx = mu(m, "target:xylose", rates, conds, extra=setn)
        row = {"NGAM_x": mult, "WT_xylose": wtx}
        for name, K in list(designs.items())[1:]:
            x = mu(m, "target:xylose", rates, conds, K, setn)
            s = max(mu(m, c, rates, conds, K, setn) / max(mu(m, c, rates, conds, [], setn), 1e-9) for c in SUGS)
            row[f"{name[:2]}_xylose_rel"] = x / wtx if wtx else 0
            row[f"{name[:2]}_sugar_max"] = s
        rows.append(row)
    d = pd.DataFrame(rows).round(3)
    say(d.to_string(index=False))
    d.to_csv(os.path.join(OUT, "ngam_sweep.csv"), index=False)

    # ---------------- 3. linear MOMA ----------------------------------------
    say("\n=== 3. LINEAR MOMA (distance-from-WT objective) on xylose ===")
    with m:
        nc.apply_carbon(m, conds["target:xylose"][1], rates["target:xylose"])
        ref = pfba(m)
        for name, K in list(designs.items())[1:]:
            with m:
                ko(m, K)
                try:
                    s = moma(m, solution=ref, linear=True)
                    say(f"{name}: MOMA growth {s.fluxes['biomass']:.3f} h-1 "
                        f"(rel {s.fluxes['biomass'] / wt['target:xylose']:.3f}) | FBA {m.slim_optimize():.3f}")
                except Exception as e:
                    say(f"{name}: MOMA failed: {type(e).__name__}: {e}")

    # ---------------- 4. loopless FVA ---------------------------------------
    say("\n=== 4. FVA (90% of optimum) on KO strain growing on xylose: standard vs loopless ===")
    pat = re.compile(r"TRANSKETO|TRANSALDOL|PGLUCISOM|GLU6PDEHYDROG|^_6PFRUCTPHOS|F16ALDOLASE|F16BDEPHOS|XYLULOKIN|RIBULP3EPIM|RIB5PISOM|PHOSPHOGLUCONATE", re.I)
    keyr = [r.id for r in m.reactions if pat.search(r.id)]
    rows = []
    for name, K in list(designs.items())[1:]:
        with m:
            ko(m, K)
            nc.apply_carbon(m, conds["target:xylose"][1], rates["target:xylose"])
            for ll in (False, True):
                try:
                    f = flux_variability_analysis(m, reaction_list=keyr, fraction_of_optimum=0.9, loopless=ll)
                except Exception as e:
                    say(f"  {name} loopless={ll}: FVA failed {type(e).__name__}: {e}")
                    continue
                for rid, r in f.iterrows():
                    rows.append({"design": name[:2], "reaction": rid, "loopless": ll,
                                 "min": r["minimum"], "max": r["maximum"], "range": r["maximum"] - r["minimum"]})
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(OUT, "fva_loopless_designs.csv"), index=False)
    if not d.empty:
        piv = d.pivot_table(index=["design", "reaction"], columns="loopless", values="range")
        piv.columns = ["range_standard", "range_loopless"]
        say(piv.round(2).to_string())

    # ---------------- 5. mixed-sugar leak -----------------------------------
    say("\n=== 5. MIXED-SUGAR LEAK: KO strain, xylose 10 + one sugar (50 mmol C eq.) vs xylose alone ===")
    rows = []
    for name, K in list(designs.items())[1:]:
        base = mu(m, "target:xylose", rates, conds, K)
        for c in SUGS:
            def both(mm, c=c):
                nc.apply_carbon(mm, conds[c][1], rates[c])
            g = mu(m, "target:xylose", rates, conds, K, both)
            rows.append({"design": name[:2], "sugar": c.split(":")[1], "xylose_alone": base, "mix": g,
                         "bonus_rel": g / base - 1})
    d = pd.DataFrame(rows).round(3)
    say(d.to_string(index=False))
    d.to_csv(os.path.join(OUT, "mixed_sugar_leak.csv"), index=False)

    with m:
        ko(m, nc.canon_ids(m, D1))
        nc.apply_carbon(m, conds["target:xylose"][1], rates["target:xylose"])
        fx = pfba(m).fluxes
        nc.apply_carbon(m, conds["sugar:beta-glucose"][1], rates["sugar:beta-glucose"])
        fm = pfba(m).fluxes
    diff = (fm - fx)
    top = diff[diff.abs() > 1e-3].reindex(diff.abs().sort_values(ascending=False).index).head(14)
    say("\nD1 + xylose + glucose: largest flux changes vs xylose alone (pFBA):")
    for rid, v in top.items():
        say(f"   {v:+9.3f}  {rid[:70]}")

    open(os.path.join(OUT, "stress_report.txt"), "w").write("\n".join(lines))


if __name__ == "__main__":
    main()
