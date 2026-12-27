#!/usr/bin/env python3
"""
galactose_oxidoreductive.py -- does the D1/D2 'dead-end' design survive a known model gap?

Li et al. 2026 show N. crassa also catabolises D-galactose through the oxidoreductive pathway
(xr -> ard-1 -> xr -> xyd-1: galactose -> galactitol -> L-xylo-3-hexulose -> D-sorbitol -> D-fructose),
which iJDZ836 lacks.  We add it (gene assignments from Li et al. / the T. reesei pathway) and test:
  (1) galactose growth in WT and Leloir-blocked strains,
  (2) whether PFK + G6PDH still blocks galactose growth (it should: the route ends at fructose -> F6P).
The added reactions are a hypothesis-grade curation, not validated stoichiometry.
"""
import logging
import cobra
from cobra import Metabolite, Reaction
import ncrassa_common as nc

CYT = "CCO__45__CYTOSOL"


def add_pathway(m):
    gal, fru, sor = m.metabolites.get_by_id("GALACTOSE"), m.metabolites.get_by_id("FRU"), m.metabolites.get_by_id("SORBITOL")
    nadph, nadp, nad, nadh, h = (m.metabolites.get_by_id(x) for x in ("NADPH", "NADP", "NAD", "NADH", "PROTON"))
    gol = Metabolite("GALACTITOL_c", name="galactitol", compartment=CYT, formula="C6H14O6")
    lx3 = Metabolite("LXYLO3HEX_c", name="L-xylo-3-hexulose", compartment=CYT, formula="C6H12O6")
    spec = [
        ("GALR1_XR", {gal: -1, nadph: -1, h: -1, gol: 1, nadp: 1}, "NCU08384.5"),
        ("GALR2_ARD", {gol: -1, nad: -1, lx3: 1, nadh: 1, h: 1}, "NCU00643.5"),
        ("GALR3_XR", {lx3: -1, nadph: -1, h: -1, sor: 1, nadp: 1}, "NCU08384.5"),
        ("GALR4_XYD", {sor: -1, nad: -1, fru: 1, nadh: 1, h: 1}, "NCU00891.5"),
    ]
    for rid, stoich, gpr in spec:
        r = Reaction(rid, lower_bound=0, upper_bound=1000)
        r.add_metabolites(stoich)
        m.add_reactions([r])
        r.gene_reaction_rule = gpr
    return m


def galactose_growth(m, K, rates, conds, wt):
    with m:
        for g in K:
            m.genes.get_by_id(g).knock_out()
        nc.apply_carbon(m, conds["sugar:galactose"][1], rates["sugar:galactose"])
        return m.slim_optimize(error_value=0.0) / wt


def profile(m, K, rates, conds, wts):
    out = {}
    for c in ["target:xylose", "sugar:alpha-glucose", "sugar:fructose", "sugar:galactose", "sugar:sucrose", "sugar:maltose", "sugar:lactose"]:
        with m:
            for g in K:
                m.genes.get_by_id(g).knock_out()
            nc.apply_carbon(m, conds[c][1], rates[c])
            out[c.split(":")[1]] = round(m.slim_optimize(error_value=0.0) / wts[c], 3)
    return out


def main():
    logging.disable(logging.CRITICAL)
    for label, aug in [("iJDZ836 as published", False), ("+ oxidoreductive galactose pathway", True)]:
        m = nc.load_model()
        nc.set_minimal_base(m)
        if aug:
            add_pathway(m)
        rates, conds = nc.carbon_rates(m), nc.all_conditions()
        wts = nc.growth_all_conditions(m, rates)
        print(f"\n=== {label} ===  WT galactose growth {wts['sugar:galactose']:.3f}")
        w = wts["sugar:galactose"]
        print("galactose, single KOs (rel to WT):")
        for name, K in [("gpu-1 (Leloir block, NCU04460)", ["NCU04460.5"]), ("galactokinase NCU08687", ["NCU08687.5"]),
                        ("xr NCU08384", ["NCU08384.5"]), ("ard-1 NCU00643", ["NCU00643.5"]), ("xyd-1 NCU00891", ["NCU00891.5"]),
                        ("Leloir block + xr", ["NCU04460.5", "NCU08384.5"]), ("Leloir block + ard-1", ["NCU04460.5", "NCU00643.5"])]:
            print(f"   {name:34s} {galactose_growth(m, K, rates, conds, w):.3f}")
        print("designs (xylose / each sugar, rel to WT):")
        for dn, K in [("D1 PFK+G6PDH", ["NCU00629.5", "NCU09111.5"]), ("D2' fba-1+fba-2+G6PDH", ["NCU07807.5", "NCU04401.5", "NCU09111.5"]),
                      ("PFK + Leloir block (negative ctrl)", ["NCU00629.5", "NCU04460.5"])]:
            print(f"   {dn:34s}", profile(m, K, rates, conds, wts))


if __name__ == "__main__":
    main()
