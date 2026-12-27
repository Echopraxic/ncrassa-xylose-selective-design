#!/usr/bin/env python3
"""
li_pathways.py -- adds sugar pathways from Li et al. 2026 (Supplementary Table S2 step/gene assignments; Table S4 phenotypes)
to the merged model.  All additions are TIER C (hypothesis-grade): stoichiometry follows the EC classes in Li's table and
the model's own formula conventions (carboxylates as anions, protons explicit); gene assignments are Li's.

Added:   L-rhamnose (uptake + 4 steps + L-lactaldehyde oxidation), D-galacturonate (uptake + 4 steps),
         D-mannose (uptake + hexokinase into the existing mannose-6-phosphate isomerase).
Left out on purpose: D-glucuronate (wild type does not grow on it in Li's Table S4, and Li's own pathway contains a
         'hypothetical reaction'), D-gluconate/glucose-oxidase steps (extracellular oxidation, no carbon-source test).
"""
from cobra import Metabolite, Reaction

EXT = "CCO__45__EXTRACELLULAR"
CYT = "CCO__45__CYTOSOL"
ELEMS = ("C", "H", "O", "N", "P", "S")


def _met(m, mid, name, formula, comp=CYT):
    if mid in m.metabolites:
        return m.metabolites.get_by_id(mid)
    x = Metabolite(mid, name=name, formula=formula, compartment=comp)
    return x


def _rxn(m, rid, stoich, gpr, ec, evidence, lb=0.0, ub=1000.0):
    r = Reaction(rid, name=rid, lower_bound=lb, upper_bound=ub)
    m.add_reactions([r])
    r.add_metabolites(stoich)
    r.gene_reaction_rule = gpr
    r.annotation.update({"curation_tier": "C", "ec-code": ec, "evidence": evidence, "source": "Li et al. 2026 Suppl. Table S2"})
    return r


def _balance(r):
    """element balance only (the model's charge fields are not reliable); boundary reactions are sinks by construction"""
    if len(r.metabolites) == 1:
        return "boundary reaction (sink by construction)"
    b = r.check_mass_balance()
    return {k: v for k, v in b.items() if k != "charge"} or "balanced"


def add_li_pathways(m, log):
    g = m.metabolites.get_by_id
    nad, nadh, nadp, nadph, h, h2o, atp, adp = (g(x) for x in ("NAD", "NADH", "NADP", "NADPH", "PROTON", "WATER", "ATP", "ADP"))
    pyr, lac, gly = g("PYRUVATE"), g("L-LACTATE"), g("GLYCEROL")
    m6p = g("MANNOSE-6P")

    # ---------------------------------------------------------------- L-rhamnose
    rha_e = _met(m, "RHAMNOSE[CCO-EXTRACELLULAR]", "L-rhamnose", "C6H12O5", EXT)
    rha = _met(m, "RHAMNOSE", "L-rhamnose", "C6H12O5")
    lac1 = _met(m, "RHAMNONO-LACTONE", "L-rhamnono-1,4-lactone", "C6H10O5")
    rhn = _met(m, "RHAMNONATE", "L-rhamnonate", "C6H11O6")
    kdr = _met(m, "KDR", "2-dehydro-3-deoxy-L-rhamnonate", "C6H9O5")
    lal = _met(m, "L-LACTALDEHYDE", "L-lactaldehyde", "C3H6O2")
    ev = "Li 2026 Table S4: Δlrd-1 and Δlrl-1 reduce rhamnose growth; Wu 2020: Δsut-28 abolishes rhamnose uptake"
    steps = [
        ("RHAMNOSE-TRANS-RXN-R2L", {rha_e: -1}, "", "", "exchange"),
        ("RHAMNOSE-UPTAKE", {rha_e: -1, rha: 1}, "NCU05897", "", "sut-28 uptake (proton symport not modelled)"),
        ("RHAMNOSE-DH", {rha: -1, nad: -1, lac1: 1, nadh: 1, h: 1}, "NCU09035", "1.1.1.173", "lra-1"),
        ("RHAMNONO-LACTONASE", {lac1: -1, h2o: -1, rhn: 1, h: 1}, "NCU03605", "3.1.1.65", "lrl-1"),
        ("RHAMNONATE-DEHYDRATASE", {rhn: -1, kdr: 1, h2o: 1}, "NCU09034", "4.2.1.90", "lrd-1"),
        ("KDR-ALDOLASE", {kdr: -1, pyr: 1, lal: 1}, "NCU03086 or NCU02734", "4.1.2.53", "LKA candidates as isozymes: Li S4 shows no effect of ΔNCU03086 and a slight one of Δccl-1 (NCU02734); Li suggests more than one LKA gene [DATA-INFORMED, not independent]"),
        ("LACTALDEHYDE-DH", {lal: -1, nad: -1, h2o: -1, lac: 1, nadh: 1, h: 2}, "", "1.2.1.-", "gene unassigned (adh-7 candidate; no deletion strain)"),
    ]
    for rid, st, gpr, ec, note in steps:
        r = _rxn(m, rid, st, gpr, ec, ev)
        if rid.endswith("R2L"):
            r.upper_bound = 1000.0
        log("E06", "C", "add reaction", rid, "absent", f"{r.reaction} | GPR '{gpr or 'none'}' | {note} | balance {_balance(r)}", ev, "Li 2026 Table S2/S4; Wu 2020")

    # ---------------------------------------------------------------- D-galacturonate
    gua_e = _met(m, "D-GALACTURONATE[CCO-EXTRACELLULAR]", "D-galacturonate", "C6H9O7", EXT)
    gua = _met(m, "D-GALACTURONATE", "D-galacturonate", "C6H9O7")
    gaa = _met(m, "L-GALACTONATE", "L-galactonate", "C6H11O7")
    kdg = _met(m, "KDGAL", "2-dehydro-3-deoxy-L-galactonate", "C6H9O6")
    lgl = _met(m, "L-GLYCERALDEHYDE", "L-glyceraldehyde", "C3H6O3")
    ev = "Li 2026 Table S4: Δgar-1 (NCU09533), Δgcy-2/gar-2 (NCU01906) and Δlga-1 (NCU09532) reduce galacturonate growth; NCU07064 only heterokaryotic"
    steps = [
        ("D-GALACTURONATE-TRANS-RXN-R2L", {gua_e: -1}, "", "", "exchange"),
        ("D-GALACTURONATE-UPTAKE", {gua_e: -1, gua: 1}, "NCU00988", "", "gat-1 (Wu 2020)"),
        ("GALACTURONATE-REDUCTASE", {gua: -1, nadph: -1, h: -1, gaa: 1, nadp: 1}, "NCU09533", "1.1.1.365", "gar-1 (gaaA ortholog)"),
        ("GALACTONATE-DEHYDRATASE", {gaa: -1, kdg: 1, h2o: 1}, "NCU07064", "4.2.1.146", "LGD (heterokaryon-only strain)"),
        ("KDGAL-ALDOLASE", {kdg: -1, pyr: 1, lgl: 1}, "NCU09532", "4.1.2.54", "lga-1"),
        ("L-GLYCERALDEHYDE-REDUCTASE", {lgl: -1, nadph: -1, h: -1, gly: 1, nadp: 1}, "NCU01906", "1.1.1.372", "gcy-2: Li lists NCU01906 as a second galacturonate reductase, but deleting either NCU09533 or NCU01906 is severe (Li S4), so they cannot be isozymes; assigned here to the L-glyceraldehyde reductase step [DATA-INFORMED, not independent]"),
    ]
    for rid, st, gpr, ec, note in steps:
        r = _rxn(m, rid, st, gpr, ec, ev)
        log("E07", "C", "add reaction", rid, "absent", f"{r.reaction} | GPR '{gpr or 'none'}' | {note} | balance {_balance(r)}", ev, "Li 2026 Table S2/S4; Wu 2020")

    # ---------------------------------------------------------------- D-mannose
    man_e = _met(m, "MANNOSE[CCO-EXTRACELLULAR]", "D-mannose", "C6H12O6", EXT)
    man = _met(m, "MANNOSE", "D-mannose", "C6H12O6")
    ev = "Li 2026 Table S4: wild type grows on mannose; Δemp-1 not reduced (hexokinase redundancy)"
    steps = [
        ("MANNOSE-TRANS-RXN-R2L", {man_e: -1}, "", "", "exchange"),
        ("MANNOSE-UPTAKE", {man_e: -1, man: 1}, "", "", "transporter gene unassigned"),
        ("MANNOSE-KINASE", {man: -1, atp: -1, m6p: 1, adp: 1, h: 1}, "NCU02542 or NCU06996 or NCU04728", "2.7.1.7", "hexokinases per Li Table S2"),
    ]
    for rid, st, gpr, ec, note in steps:
        r = _rxn(m, rid, st, gpr, ec, ev)
        log("E08", "C", "add reaction", rid, "absent", f"{r.reaction} | GPR '{gpr or 'none'}' | {note} | balance {_balance(r)}", ev, "Li 2026 Table S2/S4")

    log("E09", "C", "NOT added (decision)", "D-glucuronate pathway", "absent",
        "left out: wild type does not grow on D-glucuronate in Li Table S4 (negative mass values) and Li's own pathway contains a 'hypothetical reaction'",
        "adding it would make the model predict growth that the data contradict", "Li 2026 Table S2/S4")
    m.repair()
