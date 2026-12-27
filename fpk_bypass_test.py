#!/usr/bin/env python3
"""
fpk_bypass_test.py -- test whether a fructose-6-phosphate phosphoketolase would
defeat the convergence-point designs.

Found during the review round: iJDZ836 contains PHOSPHOKETOLASE-RXN-L2R, but only
in the XYLULOSE-5-phosphate form

    Pi + xylulose-5-P -> acetyl-P + GAP + H2O

which sits downstream of xylose entry and is not a hexose exit. Many fungal and
bacterial phosphoketolases are DUAL-SPECIFICITY (X5P and F6P; the "XFP" family),
and the F6P form

    Pi + fructose-6-P -> acetyl-P + erythrose-4-P + H2O

is an exit from the hexose-phosphate pool that neither D1 (PFK + G6PDH) nor D2'
(fba-1 + fba-2 + G6PDH) blocks. The products are usable: the model's acetate
kinase turns acetyl-P into acetate + ATP, and erythrose-4-P feeds the pentose
phosphate pool, so the route can in principle support growth on any hexose.

N. crassa has two annotated phosphoketolase genes, NCU05151 and NCU06123, both
already in the model and both carrying the X5P reaction's GPR. Whether either is
dual-specificity is not established here; this script asks only what the designs
would do if one were.

Scenarios: base (annotation-corrected) model; + F6P phosphoketolase; and
+ F6P phosphoketolase with the two phosphoketolase genes also deleted (the
candidate mitigation, which would make D2' a five-gene design).

Output: fpk_results/fpk_bypass.csv and fpk_bypass.json
"""
import json
import logging
import os
import warnings

import numpy as np
import pandas as pd
from cobra import Reaction

logging.disable(logging.CRITICAL)
warnings.filterwarnings("ignore")
import ncrassa_common as nc   # noqa: E402

OUT = "fpk_results"
SUG = ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose", "sugar:galactose",
       "sugar:sucrose", "sugar:maltose", "sugar:lactose"]
PK_GENES = ["NCU05151.5", "NCU06123.5"]
DESIGNS = {
    "WT": [],
    "D1": ["NCU00629.5", "NCU09111.5"],
    "D2prime": ["NCU04401.5", "NCU07807.5", "NCU09111.5"],
    "D2prime_plus_pk": ["NCU04401.5", "NCU07807.5", "NCU09111.5"] + PK_GENES,
    "D1_plus_pk": ["NCU00629.5", "NCU09111.5"] + PK_GENES,
}


def build(add_fpk):
    m = nc.load_model()
    nc.set_minimal_base(m)
    for rid in ("F16ALDOLASE-RXN-L2R", "F16ALDOLASE-RXN-R2L"):
        m.reactions.get_by_id(rid).gene_reaction_rule = "NCU07807.5 or NCU04401.5"
    if add_fpk:
        r = Reaction("F6P_PHOSPHOKETOLASE_L2R")
        r.name = "fructose-6-phosphate phosphoketolase (hypothesis-grade)"
        r.bounds = (0.0, 1000.0)
        r.add_metabolites({m.metabolites.get_by_id("FRUCTOSE-6P"): -1.0,
                           m.metabolites.get_by_id("Pi"): -1.0,
                           m.metabolites.get_by_id("ACETYL-P"): 1.0,
                           m.metabolites.get_by_id("ERYTHROSE-4P"): 1.0,
                           m.metabolites.get_by_id("WATER"): 1.0})
        m.add_reactions([r])
        r.gene_reaction_rule = " or ".join(PK_GENES)
    return m


def score(m, rates, conds, wt, ko):
    with m:
        for g in nc.canon_ids(m, ko):
            m.genes.get_by_id(g).knock_out()
        out = {}
        for c in list(SUG) + ["target:xylose"]:
            with m:
                nc.apply_carbon(m, conds[c][1], rates[c])
                out[c] = m.slim_optimize(error_value=0.0) / wt[c]
        aa, org = [], []
        for c, (_, med) in conds.items():
            if wt.get(c, 0) < 0.01:
                continue
            if c.startswith(("aa:", "organic:")):
                with m:
                    nc.apply_carbon(m, med, rates[c])
                    v = m.slim_optimize(error_value=0.0) / wt[c]
                (aa if c.startswith("aa:") else org).append(v)
        return out, float(np.mean(aa)) if aa else np.nan, float(np.mean(org)) if org else np.nan


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for label, add in (("base", False), ("with_F6P_phosphoketolase", True)):
        m = build(add)
        rates, conds = nc.carbon_rates(m), nc.all_conditions()
        wt = nc.growth_all_conditions(m, rates)
        for dname, ko in DESIGNS.items():
            sug, aa, org = score(m, rates, conds, wt, ko)
            smax = max(sug[c] for c in SUG)
            rows.append({"scenario": label, "design": dname,
                         "xylose_rel": round(sug["target:xylose"], 4),
                         "sugar_max_rel": round(smax, 4),
                         "selective": bool(sug["target:xylose"] >= 0.5 and smax <= 0.05),
                         "aa_mean": None if np.isnan(aa) else round(aa, 4),
                         "organic_mean": None if np.isnan(org) else round(org, 4),
                         **{c.split(":")[1]: round(sug[c], 4) for c in SUG}})
            print(f"{label:26s} {dname:18s} xyl={rows[-1]['xylose_rel']:.3f} "
                  f"sugar_max={rows[-1]['sugar_max_rel']:.3f} "
                  f"selective={rows[-1]['selective']}", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv(os.path.join(OUT, "fpk_bypass.csv"), index=False)

    def get(sc, d, k):
        r = D[(D.scenario == sc) & (D.design == d)]
        return None if not len(r) else r.iloc[0][k]

    summary = {
        "found": ("iJDZ836 contains only the X5P form of phosphoketolase "
                  "(PHOSPHOKETOLASE-RXN-L2R: Pi + xylulose-5-P -> acetyl-P + GAP + H2O), "
                  "which is not a hexose-phosphate exit. The F6P form, which dual-specificity "
                  "phosphoketolases also catalyse, is absent and would bypass both designs."),
        "phosphoketolase_genes": PK_GENES,
        "designs_selective": {
            sc: {d: bool(get(sc, d, "selective")) for d in DESIGNS}
            for sc in ("base", "with_F6P_phosphoketolase")},
        "sugar_max_with_fpk": {
            d: (None if get("with_F6P_phosphoketolase", d, "sugar_max_rel") is None
                else float(get("with_F6P_phosphoketolase", d, "sugar_max_rel")))
            for d in DESIGNS},
        "mitigation": ("deleting NCU05151 and NCU06123 alongside the design restores "
                       "selectivity if the bypass is real; this would make D2' a five-gene design"),
    }
    with open(os.path.join(OUT, "fpk_bypass.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nwrote {OUT}/fpk_bypass.csv and fpk_bypass.json")


if __name__ == "__main__":
    main()
