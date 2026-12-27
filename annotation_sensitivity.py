#!/usr/bin/env python3
"""
annotation_sensitivity.py -- do the proposed designs survive plausible gene-annotation corrections?

Evidence for the edits (Wu et al. 2020 Dataset S1 annotation column + Carrillo et al. 2020):
  V1  fba-2 (NCU04401) is annotated "fructose-bisphosphate aldolase" but the model only lets it
      cleave fructose-1-phosphate.  -> make it an isozyme of F16ALDOLASE (OR).
  V2  6-phosphogluconate dehydrogenase is annotated on NCU00837, NCU03100 and NCU11370
      (the model has only the first two, joined by AND = obligate subunits).
      -> treat NCU00837 / NCU03100 as isozymes (OR); NCU11370 is not in the model at all.
Designs tested: D1 = PFK + G6PDH ; D2 = aldolase(fba-1) + G6PDH ; plus the variants that
become necessary under each edit.
"""
import logging
import numpy as np
import pandas as pd
import ncrassa_common as nc

SUG = ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose", "sugar:galactose",
       "sugar:sucrose", "sugar:maltose", "sugar:lactose"]


def apply_variant(m, v1, v2):
    if v1:
        for rid in nc.resolve_rxn_ids(m, ("F16ALDOLASE-RXN-L2R", "F16ALDOLASE-RXN-R2L")):
            m.reactions.get_by_id(rid).gene_reaction_rule = " or ".join(nc.canon_ids(m, ["NCU07807", "NCU04401"]))
    if v2:
        for rid in nc.resolve_rxn_ids(m, ("RXN-3341-L2R", "RXN-9952-L2R")):
            m.reactions.get_by_id(rid).gene_reaction_rule = " or ".join(nc.canon_ids(m, ["NCU00837", "NCU03100"]))


def profile(m, K, rates, conds, wt):
    out = {}
    for c in conds:
        if wt[c] < 0.01:
            continue
        with m:
            for g in K:
                m.genes.get_by_id(g).knock_out()
            nc.apply_carbon(m, conds[c][1], rates[c])
            out[c] = m.slim_optimize(error_value=0.0) / wt[c]
    aa = [v for k, v in out.items() if k.startswith("aa:")]
    org = [v for k, v in out.items() if k.startswith("organic:")]
    return {"xylose": out["target:xylose"], "sugar_max": max(out[s] for s in SUG),
            "aa": float(np.mean(aa)), "organic": float(np.mean(org))}


def main():
    logging.disable(logging.CRITICAL)
    designs = {
        "D1  PFK + G6PDH(NCU09111)": ["NCU00629.5", "NCU09111.5"],
        "D2  fba-1 + G6PDH": ["NCU07807.5", "NCU09111.5"],
        "D2' fba-1 + fba-2 + G6PDH": ["NCU07807.5", "NCU04401.5", "NCU09111.5"],
        "oxPPP via 6PGDH: PFK + NCU00837": ["NCU00629.5", "NCU00837.5"],
        "oxPPP via 6PGDH: PFK + NCU00837 + NCU03100": ["NCU00629.5", "NCU00837.5", "NCU03100.5"],
        "D2 via 6PGDH: fba-1 + NCU00837": ["NCU07807.5", "NCU00837.5"],
        "D2 via 6PGDH: fba-1 + fba-2 + NCU00837 + NCU03100": ["NCU07807.5", "NCU04401.5", "NCU00837.5", "NCU03100.5"],
        "6PGL isozyme pair + PFK": ["NCU00087.5", "NCU07143.5", "NCU00629.5"],
    }
    rows = []
    for vname, (v1, v2) in {"as published": (False, False), "V1 fba-2 is an aldolase": (True, False),
                            "V2 6PGDH isozymes": (False, True), "V1+V2": (True, True)}.items():
        m = nc.load_model()
        nc.set_minimal_base(m)
        apply_variant(m, v1, v2)
        rates, conds = nc.carbon_rates(m), nc.all_conditions()
        wt = nc.growth_all_conditions(m, rates)
        for dn, K in designs.items():
            p = profile(m, nc.canon_ids(m, K), rates, conds, wt)
            ok = p["xylose"] >= 0.5 and p["sugar_max"] <= 0.05
            rows.append({"model": vname, "design": dn, "n_genes": len(K), **{k: round(v, 3) for k, v in p.items()},
                         "selective": ok})
    D = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 60)
    for v, g in D.groupby("model", sort=False):
        print(f"\n=== {v} ===")
        print(g.drop(columns="model").to_string(index=False))
    D.to_csv("annotation_sensitivity.csv", index=False)


if __name__ == "__main__":
    main()
