#!/usr/bin/env python3
"""
build_merged_model.py -- first pass of the consensus N. crassa model (working name; final name to be decided).

Policy (decided with the user, 2026-11-21):
  * Tiered edits, every edit tagged:  A = identifier/database-backed;  B = annotation-supported with independent data;
    C = hypothesis-grade (switchable).  Two variants are written: CORE (A+B) and FULL (A+B+C).
  * Gene policy: map IDs to the current OR74A genome (FungiDB r71) and drop the legacy '.5' suffix; keep s0001 as the
    documented spontaneous pseudo-gene, keep mitochondrial ids flagged; reduce the G6PDH rule to NCU09111 and record the
    old rule.  Non-NCU BioCyc ids G2T-7/G2T-8 leave the model with that rule change.
Outputs (merge/): changelog.csv, flags.csv, gene_id_map_applied.csv, ncrassa_merged_v0.1_{core,full}.xml
Run from the project root:  python merge/build_merged_model.py
"""
import copy
import logging
import os

import cobra
from cobra import Metabolite, Reaction
import pandas as pd

import ncrassa_common as nc
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
from li_pathways import add_li_pathways

OUT = "merge"
ALIAS = "external_data/fungidb71/FungiDB-71_NcrassaOR74A_GeneAliases.txt"
logging.disable(logging.CRITICAL)
LOG, FLAGS = [], []


def log(eid, tier, typ, target, before, after, evidence, source):
    LOG.append({"edit_id": eid, "tier": tier, "type": typ, "target": target, "before": before, "after": after,
                "evidence": evidence, "source": source})


def flag(fid, target, issue, evidence):
    FLAGS.append({"flag_id": fid, "target": target, "issue": issue, "evidence": evidence, "status": "flagged, not changed"})


def alias_maps():
    cur, a2c = set(), {}
    for line in open(ALIAS, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if not f or not f[0].startswith("NCU"):
            continue
        cur.add(f[0])
        for a in f:
            a2c.setdefault(a.split(".")[0], set()).add(f[0])
    return cur, a2c


# ----------------------------------------------------------------------------- E00  SBML-safe identifiers (tier A)
def e00_safe_ids(m):
    """Reaction/metabolite ids that start with '_' followed by a digit are mis-decoded by cobra's SBML reader
    ('__1__' -> control character) and then rejected by GLPK.  Prefix them; keep the legacy id in the annotation."""
    nr = nm = 0
    for r in list(m.reactions):
        if r.id.startswith("_"):
            r.annotation["legacy_id"] = r.id; r.id = "rxn" + r.id; nr += 1
    for x in list(m.metabolites):
        if x.id.startswith("_"):
            x.annotation["legacy_id"] = x.id; x.id = "met" + x.id; nm += 1
    m.repair()
    log("E00", "A", "SBML-safe identifiers", "reactions/metabolites with ids starting '_'", "e.g. _1.5.1.20-RXN-R2L",
        f"{nr} reactions and {nm} metabolites prefixed ('rxn'/'met'); legacy ids kept in annotation",
        "cobra SBML round trip decodes '__1__' as a control character; GLPK rejects it (reproduced, then fixed)", "this project")


# ----------------------------------------------------------------------------- E01  identifier remap (tier A)
def e01_remap_ids(m):
    cur, a2c = alias_maps()
    rename, rows = {}, []
    for g in m.genes:
        base = g.id[:-2] if g.id.endswith(".5") else g.id
        if base in cur:
            new, st = base, "current"
        elif base in a2c and len(a2c[base]) == 1:
            new, st = next(iter(a2c[base])), "renamed/merged in OR74A r71"
        elif base.startswith("NCU_16"):
            new, st = base, "mitochondrial-encoded id (not in nuclear annotation); kept, flagged"
        else:
            new, st = g.id, "non-NCU model id (BioCyc / spontaneous); kept, flagged"
        rows.append({"legacy_id": g.id, "new_id": new, "status": st, "n_reactions": len(g.reactions)})
        if new != g.id:
            rename[g.id] = new
    tgt = list(rename.values())
    dups = {x for x in tgt if tgt.count(x) > 1}
    for old in [o for o, n in rename.items() if n in dups]:   # never merge two genes silently
        rename.pop(old)
    cobra.manipulation.rename_genes(m, rename)
    for g in m.genes:
        leg = next((r["legacy_id"] for r in rows if r["new_id"] == g.id or r["legacy_id"] == g.id), g.id)
        g.annotation["legacy_id"] = leg
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "gene_id_map_applied.csv"), index=False)
    n_ren = sum(1 for r in rows if r["status"].startswith("renamed"))
    log("E01", "A", "identifier remap", "all genes", "NCUxxxxx.5 style ids",
        f"{len(rename)} ids changed ({n_ren} genuine renames/merges); '.5' suffix dropped; {len(dups)} conflicting merges refused",
        "FungiDB release 71 gene alias table (815/837 unchanged, 9 renamed, 9 mitochondrial, 4 non-NCU)", "external_data/fungidb71/...GeneAliases.txt")
    return m


# ----------------------------------------------------------------------------- E02  G6PDH rule (tier B)
def e02_g6pdh(m):
    r = m.reactions.get_by_id("GLU6PDEHYDROG-RXN-L2R")
    before = r.gene_reaction_rule
    r.gene_reaction_rule = "NCU09111"
    r.annotation["curation_tier"] = "B"
    log("E02", "B", "GPR", r.id, before, "NCU09111",
        "Wu 2020 S1 annotates NCU09111 as the single G6PDH; Ahn 2026: NCU09111 homokaryon available, NCU07483 (frost) heterokaryon-only; G2T-7/G2T-8 are non-NCU BioCyc ids",
        "Wu Dataset S1; Ahn Data S1")
    orphans = [g.id for g in m.genes if len(g.reactions) == 0 and g.id != "s0001"]
    cobra.manipulation.remove_genes(m, orphans, remove_reactions=False)
    log("E02b", "B", "remove orphan genes", ", ".join(orphans), "genes present with no reactions after E02",
        f"{len(orphans)} orphan genes removed (includes G2T-7, G2T-8 and frost NCU07483, which keep their legacy ids in the changelog)",
        "consequence of E02", "gene policy (user decision 2026-11-21)")


# ----------------------------------------------------------------------------- E03  fba-2 as aldolase (tier B)
def e03_fba2(m):
    for rid in ("F16ALDOLASE-RXN-L2R", "F16ALDOLASE-RXN-R2L"):
        r = m.reactions.get_by_id(rid)
        before = r.gene_reaction_rule
        r.gene_reaction_rule = "NCU07807 or NCU04401"
        r.annotation["curation_tier"] = "B"
        log("E03", "B", "GPR", r.id, before, "NCU07807 or NCU04401",
            "NCU04401 (fba-2) annotated 'fructose-bisphosphate aldolase' (Wu S1, Carrillo); expression 2.6 on sucrose vs 137 on xylose; Ahn: homokaryon available",
            "Wu Dataset S1; Carrillo 2020; Ahn Data S1")


# ----------------------------------------------------------------------------- E04  6PGDH isozymes (tier C)
def e04_6pgdh(m):
    for rid in ("RXN-3341-L2R", "RXN-9952-L2R"):
        r = m.reactions.get_by_id(rid)
        before = r.gene_reaction_rule
        r.gene_reaction_rule = "NCU00837 or NCU03100 or NCU11370"
        r.annotation["curation_tier"] = "C"
        log("E04", "C", "GPR", r.id, before, "NCU00837 or NCU03100 or NCU11370",
            "Three genes annotated 6-phosphogluconate dehydrogenase (NCU00837, NCU03100, NCU11370 = 'dehydrogenase 2'); Li 2026 S2 lists NCU11370 as a PPP gene absent from iJDZ836; isozyme-versus-subunit arrangement unverified",
            "Wu Dataset S1; Li 2026 Table S2")


# ----------------------------------------------------------------------------- E05  oxidoreductive galactose (tier C)
def e05_galactose(m):
    cyt = m.metabolites.get_by_id("GALACTOSE").compartment
    gal, fru, sor = (m.metabolites.get_by_id(x) for x in ("GALACTOSE", "FRU", "SORBITOL"))
    nadph, nadp, nad, nadh, h = (m.metabolites.get_by_id(x) for x in ("NADPH", "NADP", "NAD", "NADH", "PROTON"))
    gol = Metabolite("GALACTITOL", name="galactitol", compartment=cyt, formula="C6H14O6")
    lx3 = Metabolite("L-XYLO-3-HEXULOSE", name="L-xylo-3-hexulose", compartment=cyt, formula="C6H12O6")
    spec = [("GALOX-R1-XR", {gal: -1, nadph: -1, h: -1, gol: 1, nadp: 1}, "NCU08384", "1.1.1.21"),
            ("GALOX-R2-ARD", {gol: -1, nad: -1, lx3: 1, nadh: 1, h: 1}, "NCU00643", "1.1.1.-"),
            ("GALOX-R3-XR", {lx3: -1, nadph: -1, h: -1, sor: 1, nadp: 1}, "NCU08384", "1.1.1.-"),
            ("GALOX-R4-XYD", {sor: -1, nad: -1, fru: 1, nadh: 1, h: 1}, "NCU00891", "1.1.1.14")]
    for rid, st, gpr, ec in spec:
        r = Reaction(rid, name=rid, lower_bound=0, upper_bound=1000)
        m.add_reactions([r]); r.add_metabolites(st); r.gene_reaction_rule = gpr
        r.annotation.update({"curation_tier": "C", "ec-code": ec, "evidence": "Li 2026 deletion phenotypes; T. reesei pathway"})
        bal = r.check_mass_balance()
        log("E05", "C", "add reaction", rid, "absent", r.reaction + f" | GPR {gpr} | mass balance {bal or 'balanced'}",
            "Li 2026: deletion of xr, ard-1, xyd-1 strongly reduces galactose growth; Leloir block does not abolish it (Suppl. Table S4)", "Li 2026 Table S4 / Fig 7")


# ----------------------------------------------------------------------------- flags (no change)
def flags():
    flag("F01", "TRIOSEPISOMERIZATION-RXN", "NCU07550 (cytosolic) and NCU10106 (mitochondrial) joined as isozymes in a cytosolic reaction", "Wu S1 annotation; Li 2026 notes NCU10106 lowly expressed")
    flag("F02", "GLUCOKIN-RXN", "GPR 'NCU02702 and NCU02702' (duplicated); NCU02702 is heterokaryon-only", "Ahn Data S1")
    flag("F03", "alpha-glucose symport TRANS-RXN2T-18; fructose RXN2T-67; galactose symport", "no gene rule: transport cannot be deleted", "this project, model inspection")
    flag("F04", "HYDROXYMETHYLGLUTARYL-COA-SYNTHASE-RXN (NCU03922) and the acetoacetate/tyrosine-degradation supply route", "HMG-CoA synthase dispensable on every carbon source in the model; essential in S. cerevisiae; N. crassa status ambiguous", "ERG13 literature; Ahn Data S1 (homokaryon, inferred)")
    flag("F05", "carbon sources", "17 of 38 single carbon sources do not support wild-type growth (many amino acids, citrate, quinate, glutarate, inositol, xylitol)", "this project, wt_baseline.csv")
    flag("F06", "stock medium", "citrate open at 1000 and sucrose at 1.5 in the stock model (free carbon)", "this project, verified")
    flag("F07", "G2T-3 and s0001", "non-NCU ids retained; s0001 is the spontaneous pseudo-gene on 49 reactions", "gene policy")
    flag("F08", "rhamnose, galacturonate, mannose, glucuronate, gluconate pathways", "absent or partial; 44 of 140 Li 2026 pathway genes are not in the model", "Li 2026 Table S2 (li_genes_absent_from_model.csv)")


def build(tiers):
    m = cobra.io.read_sbml_model("iJDZ836.xml")
    LOG.clear()
    e00_safe_ids(m)
    e01_remap_ids(m)
    if "B" in tiers:
        e02_g6pdh(m); e03_fba2(m)
    if "C" in tiers:
        e04_6pgdh(m); e05_galactose(m)
        add_li_pathways(m, log)
    m.id = "ncrassa_merged_v0.1_" + ("full" if "C" in tiers else "core")
    return m, list(LOG)


def main():
    os.makedirs(OUT, exist_ok=True)
    full, log_full = build(("A", "B", "C"))
    core, _ = build(("A", "B"))
    pd.DataFrame(log_full).to_csv(os.path.join(OUT, "changelog.csv"), index=False)
    flags(); pd.DataFrame(FLAGS).to_csv(os.path.join(OUT, "flags.csv"), index=False)
    for m in (core, full):
        path = os.path.join(OUT, m.id + ".xml")
        cobra.io.write_sbml_model(m, path)
        back = cobra.io.read_sbml_model(path)           # round-trip check: ids, genes and growth must survive
        assert {r.id for r in back.reactions} == {r.id for r in m.reactions}, "reaction ids changed in round trip"
        assert {g.id for g in back.genes} == {g.id for g in m.genes}, "gene ids changed in round trip"
        a, b = m.slim_optimize(), back.slim_optimize()
        assert abs(a - b) < 1e-9, f"growth changed in round trip: {a} vs {b}"
        print("round trip OK:", m.id, "growth", round(b, 4))
    print("genes: core", len(core.genes), "| full", len(full.genes), "| reactions: core", len(core.reactions), "| full", len(full.reactions))
    print(pd.DataFrame(log_full)[["edit_id", "tier", "type", "target"]].to_string(index=False))


if __name__ == "__main__":
    main()
