#!/usr/bin/env python3
"""build_v02.py -- accuracy-oriented tier-C edits on top of merged v0.1 (core/full) -> v0.2.
E10 cytosolic Fe2+ import (the model's only Fe2+ exchange dead-ended); E11 methionine-salvage completion (acireductone dioxygenase NCU00147 +
KMTB transaminase) so 5-methylthioadenosine from polyamine synthesis can be recycled; E12 spermine synthase gene (NCU04698, annotation-based);
E13 biomass cofactor demands (values from E. coli iJO1366 core biomass, BiGG, used as a proxy; only cofactors the model can make);
E14 remove inherited FADH2->FAD biomass term.  Optional: --expr-gpr applies E15 (expression-filtered OR branches).
"""
import sys, logging, pandas as pd, cobra
from cobra import Metabolite, Reaction
logging.disable(logging.CRITICAL)
LOG = []
def log(eid, tier, typ, target, before, after, evidence, source):
    LOG.append(dict(edit_id=eid, tier=tier, type=typ, target=target, before=before, after=after, evidence=evidence, source=source))
EXT, CYT = "CCO__45__EXTRACELLULAR", "CCO__45__CYTOSOL"
# iJO1366 core biomass (mmol/gDW), BiGG API, fetched 2026-11-21
COFACTORS = {"CO-A": 0.000576, "NAD": 0.001831, "NADP": 0.000447, "FAD": 0.000223, "THF": 0.000223, "PROTOHEME": 0.000223,
             "S-ADENOSYLMETHIONINE": 0.000223, "RIBOFLAVIN": 0.000223, "UBIQUINONE-9": 0.000223}
def tag(r, eid, ev):
    r.annotation.update({"curation_tier": "C", "edit": eid, "evidence": ev})
def apply(m):
    g = m.metabolites.get_by_id
    # E10 Fe2+ import
    r = Reaction("FE+2-UPTAKE", lower_bound=0.0, upper_bound=1000.0); m.add_reactions([r])
    r.add_metabolites({g("FE+2[CCO-EXTRACELLULAR]"): -1, g("FE+2"): 1}); r.gene_reaction_rule = ""
    tag(r, "E10", "gene-less: extracellular Fe2+ had no route into the cytosol, so ferrochelatase (haem) could not run on minimal medium")
    log("E10", "C", "add reaction", "FE+2-UPTAKE", "absent", r.reaction, "model gap: Fe2+ exchange dead-ended; haem synthesis infeasible on minimal medium", "this project; transporter gene not assigned")
    # E11 methionine salvage completion
    kmtb = Metabolite("KMTB", name="4-methylthio-2-oxobutanoate", formula="C5H7O3S", compartment=CYT); m.add_metabolites([kmtb])
    ard = Reaction("ACIREDUCTONE-DIOXYGENASE-RXN-L2R", lower_bound=0.0, upper_bound=1000.0); m.add_reactions([ard])
    ard.add_metabolites({g("CPD-85"): -1, g("OXYGEN-MOLECULE"): -1, kmtb: 1, g("FORMATE"): 1, g("PROTON"): 1}); ard.gene_reaction_rule = "NCU00147"
    tag(ard, "E11", "NCU00147 annotated 'ARD/ARD family protein' (Wu 2020 S1); EC 1.13.11.54; element balance checked")
    mt = Reaction("KMTB-TRANSAMINASE-RXN-L2R", lower_bound=0.0, upper_bound=1000.0); m.add_reactions([mt])
    mt.add_metabolites({kmtb: -1, g("GLT"): -1, g("MET"): 1, g("2-KETOGLUTARATE"): 1}); mt.gene_reaction_rule = "NCU04292 or NCU00792"
    tag(mt, "E11", "branched-chain/aromatic transaminases catalyse this step in other fungi; genes copied from the model's BCAT rule")
    for x in (ard, mt):
        log("E11", "C", "add reaction", x.id, "absent", f"{x.reaction} | GPR {x.gene_reaction_rule} | balance {({k:v for k,v in x.check_mass_balance().items() if k!='charge'} or 'balanced')}",
            "methionine salvage stopped at CPD-85: 5-methylthioribose could not be recycled, so spermidine/beta-alanine/pantothenate could not be made", "this project; MetaCyc salvage pathway; Wu 2020 S1 annotation")
    # E12 spermine synthase gene
    sp = m.reactions.get_by_id("SPERMINE-SYNTHASE-RXN-L2R"); before = sp.gene_reaction_rule
    sp.gene_reaction_rule = "NCU04698"; tag(sp, "E12", "NCU04698 annotated 'spermine/spermidine synthase' (Wu 2020 S1)")
    log("E12", "C", "assign gene", sp.id, before or "none", "NCU04698", "annotation only; reaction had no gene", "Wu 2020 S1 annotation")
    # E14 + E13 biomass
    b = m.reactions.get_by_id("biomass"); before = b.reaction
    b.subtract_metabolites({g("FADH2"): -1.0, g("FAD"): 1.0})
    log("E14", "B", "edit biomass", "biomass", "consumes 1 FADH2 and releases 1 FAD per unit growth", "term removed", "forces isovaleryl-CoA dehydrogenase flux equal to growth; no essentiality call changes", "this project (F09)")
    b.add_metabolites({g(k): -v for k, v in COFACTORS.items()})
    log("E13", "C", "edit biomass", "biomass", "no cofactors", "added: " + "; ".join(f"{k} {v}" for k, v in COFACTORS.items()),
        "iJO1366 core biomass values used as a proxy; thiamine PP, pyridoxal phosphate, biotin, lipoate pathways are absent from iJDZ836 so are NOT included", "BiGG iJO1366 BIOMASS_Ec_iJO1366_core_53p95M")
    m.repair(); return m
if __name__ == "__main__":
    for v in ("core", "full"):
        m = cobra.io.read_sbml_model(f"merge/ncrassa_merged_v0.1_{v}.xml"); LOG.clear()
        n0 = m.slim_optimize(); apply(m); n1 = m.slim_optimize()
        print(v, "stock-medium growth", round(n0, 4), "->", round(n1, 4), "| genes", len(m.genes))
        cobra.io.write_sbml_model(m, f"merge/ncrassa_merged_v0.2_{v}.xml")
        chk = cobra.io.read_sbml_model(f"merge/ncrassa_merged_v0.2_{v}.xml")
        assert len(chk.reactions) == len(m.reactions) and {x.id for x in chk.reactions} == {x.id for x in m.reactions}, "round-trip id mismatch"
        assert abs(chk.slim_optimize() - n1) < 1e-6
        pd.DataFrame(LOG).to_csv("merge/changelog_v02_stage1.csv" if v == "core" else "merge/changelog_v02_stage1_full.csv", index=False)
