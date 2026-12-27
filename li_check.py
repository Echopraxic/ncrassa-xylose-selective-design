#!/usr/bin/env python3
"""
li_check.py -- test iJDZ836 single-knockout predictions against the deletion-mutant growth
phenotypes reported by Li et al. 2026 (Curr Res Microb Sci 10:100596, PMC13158570).

Observed: Li et al. grew deletion-collection strains in Vogel's-type minimal liquid medium with a
single sugar (111 mM) and report biomass relative to wild type, but the numbers are ONLY in
Figs 4-7.  The classes below are the authors' own wording in the text:
    abolished / severe  = "almost abolished", "severely reduced", "strong reduction"
    reduced             = "significantly reduced", "reduced"
    minor               = "minor", "slightly", "moderately"
    none                = "not affected", "did not reduce"
Predicted: FBA growth of the single knockout on that sugar, carbon-normalised (50 mmol C/gDW/h),
relative to wild type.  Sugars Li tested that the model cannot take up (arabinose, rhamnose,
galacturonate, mannose) are listed but not scorable.
"""
import logging
import numpy as np
import pandas as pd
import ncrassa_common as nc

# (gene id, name, carbon source, observed class, Li wording)
OBS = [
    ("NCU11353", "xyk-1 (xylulokinase)", "xylose", "severe", "severely reduced"),
    ("NCU08384", "xr (xylose reductase)", "xylose", "severe", "severely reduced"),
    ("NCU00891", "xyd-1 (xylitol DH)", "xylose", "abolished", "almost abolished"),
    ("NCU01905", "sodh-1", "xylose", "none", "not affected"),
    ("NCU00891", "xyd-1", "galactose", "severe", "strong reduction"),
    ("NCU00643", "ard-1", "galactose", "severe", "strong reduction"),
    ("NCU08384", "xr", "galactose", "reduced", "reduced"),
    ("NCU08516", "aep-1", "galactose", "minor", "minor defect"),
    ("NCU04460", "gpu-1", "galactose", "minor", "minor defect"),
    ("NCU01905", "sodh-1", "galactose", "none", "not reduced (improved)"),
    ("NCU04442", "aep-3", "galactose", "reduced", "tested; Leloir block 'not complete arrest'"),
    ("NCU02542", "emp-1 (hexokinase)", "mannose", "none", "no reduced growth"),
    ("NCU11353", "xyk-1", "arabinose", "severe", "significantly reduced"),
    ("NCU08384", "xr", "arabinose", "severe", "significantly reduced"),
    ("NCU00643", "ard-1", "arabinose", "severe", "significantly reduced"),
    ("NCU00891", "xyd-1", "arabinose", "none", "not affected"),
]
EXCH = {"xylose": "target:xylose", "galactose": "sugar:galactose"}
ORDER = {"none": 0, "minor": 1, "reduced": 2, "severe": 3, "abolished": 3}


def pred_class(r):
    if r < 0.2:
        return "severe"
    if r < 0.8:
        return "reduced"
    if r < 0.95:
        return "minor"
    return "none"


def main():
    logging.disable(logging.CRITICAL)
    m = nc.load_model()
    nc.set_minimal_base(m)
    rates, conds = nc.carbon_rates(m), nc.all_conditions()
    wt = nc.growth_all_conditions(m, rates)
    ids = {g.id for g in m.genes}
    rows = []
    for ncu, name, carbon, obs, wording in OBS:
        gid = ncu + ".5"
        row = {"gene": ncu, "name": name, "carbon": carbon, "observed": obs, "li_wording": wording,
               "in_model": gid in ids}
        if carbon in EXCH and gid in ids:
            c = EXCH[carbon]
            with m:
                m.genes.get_by_id(gid).knock_out()
                nc.apply_carbon(m, conds[c][1], rates[c])
                row["pred_rel"] = round(m.slim_optimize(error_value=0.0) / wt[c], 3)
            row["pred_class"] = pred_class(row["pred_rel"])
            row["match"] = row["pred_class"] == ("severe" if obs == "abolished" else obs)
            row["within_one_class"] = abs(ORDER[row["pred_class"]] - ORDER[obs]) <= 1
        else:
            row["pred_rel"] = np.nan
            row["pred_class"] = "not scorable (gene absent)" if carbon in EXCH else "not scorable (no uptake route)"
        rows.append(row)
    D = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 44)
    print(D[["gene", "name", "carbon", "observed", "in_model", "pred_rel", "pred_class", "match"]].to_string(index=False))
    sc = D[D.pred_rel.notna()]
    print(f"\nscorable comparisons: {len(sc)} | exact class match: {int(sc.match.sum())} | within one class: {int(sc.within_one_class.sum())}")
    print("genes present in model:", {r.gene: r.in_model for r in D.drop_duplicates('gene').itertuples()})
    D.to_csv("li_check_results.csv", index=False)


if __name__ == "__main__":
    main()
