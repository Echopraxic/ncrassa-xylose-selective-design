#!/usr/bin/env python3
"""
ncrassa_common.py -- shared, strict helpers for the v2 pipeline (iJDZ836).

Design rules (each fixes a defect found in the v1 scripts):
  * Gene IDs are resolved explicitly and FAIL LOUDLY (v1 swallowed KeyError, so
    the CRE-1 rules were silently never applied).
  * Media are EXPLICIT exchange-ID lists, never substring matches (v1 matched
    "gal" to UDP-GALACTOSE and "ala" to OXALACETATE).
  * Every carbon source is supplied at the SAME total carbon flux (carbon-
    normalized), so conditions are commensurable (v1 gave xylose one exchange
    and the "cocktails" 8-30 exchanges at the same per-reaction rate).
  * Wild-type reference values are computed at run time, never hard-coded.
"""
import logging
import re

import cobra
from cobra.manipulation.delete import knock_out_model_genes

import os as _os
MODEL_PATH = _os.environ.get("NC_MODEL", "iJDZ836.xml")

# Total carbon uptake offered in every single-carbon-source condition.
# 50 mmol C gDW-1 h-1 == 10 mmol xylose gDW-1 h-1 (the v1 xylose baseline).
C_BUDGET = 50.0

# ---------------------------------------------------------------------------
# Minimal inorganic base: exact L2R exchange IDs (supply = upper bound).
# CIT and SUCROSE L2R are deliberately NOT here: the stock model leaves citrate
# open at 1000 (a free carbon source) and sucrose at 1.5.
# ---------------------------------------------------------------------------
INORGANIC_L2R = [
    "K+-TRANS-RXN-L2R", "Pi-TRANS-RXN-L2R", "CL--TRANS-RXN-L2R",
    "NA+-TRANS-RXN-L2R", "FE+2-TRANS-RXN-L2R", "MG+2-TRANS-RXN-L2R",
    "WATER-TRANS-RXN-L2R", "BIOTIN-TRANS-RXN-L2R", "NITRATE-TRANS-RXN-L2R",
    "SULFATE-TRANS-RXN-L2R", "AMMONIUM-TRANS-RXN-L2R",
    "OXYGEN-MOLECULE-TRANS-RXN-L2R", "CARBON-DIOXIDE-TRANS-RXN-L2R",
    "OH-TRANS-RXN-L2R",
]

# ---------------------------------------------------------------------------
# Carbon sources: class -> {label: exchange reaction id}.
# R2L exchanges: uptake = NEGATIVE flux (lower_bound = -rate).
# L2R exchanges: uptake = POSITIVE flux (upper_bound = rate).
# ---------------------------------------------------------------------------
TARGET = {"xylose": "XYLOSE-TRANS-RXN-R2L"}

SUGARS = {   # hexoses and oligosaccharides: the "unwanted sugars"
    "alpha-glucose": "ALPHA-GLUCOSE-TRANS-RXN-R2L",
    "beta-glucose": "GLC-TRANS-RXN-R2L",
    "fructose": "BETA-D-FRUCTOSE-TRANS-RXN-R2L",
    "galactose": "GALACTOSE-TRANS-RXN-R2L",
    "sucrose": "SUCROSE-TRANS-RXN-R2L",
    "maltose": "MALTOSE-TRANS-RXN-R2L",
    "lactose": "LACTOSE-TRANS-RXN-R2L",
    "maltotetraose": "MALTOTETRAOSE-TRANS-RXN-R2L",
}

AMINO_ACIDS = {
    "Arg": "ARG-TRANS-RXN-R2L", "Asn": "ASN-TRANS-RXN-R2L",
    "Cys": "CYS-TRANS-RXN-R2L", "Gln": "GLN-TRANS-RXN-R2L",
    "Glu": "GLT-TRANS-RXN-R2L", "Gly": "GLY-TRANS-RXN-R2L",
    "His": "HIS-TRANS-RXN-R2L", "Ala": "L-ALPHA-ALANINE-TRANS-RXN-R2L",
    "Asp": "L-ASPARTATE-TRANS-RXN-R2L", "Leu": "LEU-TRANS-RXN-R2L",
    "Lys": "LYS-TRANS-RXN-R2L", "Met": "MET-TRANS-RXN-R2L",
    "Phe": "PHE-TRANS-RXN-R2L", "Pro": "PRO-TRANS-RXN-R2L",
    "Ser": "SER-TRANS-RXN-R2L", "Thr": "THR-TRANS-RXN-R2L",
    "Trp": "TRP-TRANS-RXN-R2L", "Tyr": "TYR-TRANS-RXN-R2L",
}

ORGANICS = {  # non-sugar, non-amino-acid carbon (acids, alcohols, polyols)
    "acetate": "ACET-TRANS-RXN-R2L", "butyrate": "BUTYRIC_ACID-TRANS-RXN-R2L",
    "formate": "FORMATE-TRANS-RXN-R2L", "glutarate": "GLUTARATE-TRANS-RXN-R2L",
    "glycerol": "GLYCEROL-TRANS-RXN-R2L", "ethanol": "ETOH-TRANS-RXN-R2L",
    "oxaloacetate": "OXALACETIC_ACID-TRANS-RXN-R2L",
    "quinate": "QUINATE-TRANS-RXN-R2L",
    "myo-inositol": "MYO-INOSITOL-TRANS-RXN-R2L",
    "xylitol": "XYLITOL-TRANS-RXN-R2L",
    "citrate": "CIT-TRANS-RXN-L2R",
}

CLASSES = {"sugar": SUGARS, "aa": AMINO_ACIDS, "organic": ORGANICS}

# Central-carbon subsystem keywords (applied to the reaction.subsystem string).
CENTRAL_CARBON_SUBSYSTEMS = ["glycolysis", "tca", "pyruvate", "pentose", "gluconeo"]


def load_model(path: str = MODEL_PATH) -> cobra.Model:
    model = cobra.io.read_sbml_model(path)
    for solver in ("gurobi", "cplex", "glpk"):
        try:
            model.solver = solver
            break
        except Exception:
            continue
    return model


# ---------------------------------------------------------------------------
# Gene-ID resolution -- strict
# ---------------------------------------------------------------------------
def resolve_rxn_ids(model: cobra.Model, rids):
    """Reaction ids that work on both the split (v0.2: X-L2R / X-R2L) and merged (v0.3: X) models.
    A missing id falls back to the id without its direction tag; duplicates are dropped."""
    out = []
    for rid in rids:
        if rid not in model.reactions:
            rid = rid.replace("-L2R", "").replace("-R2L", "")
        if rid not in model.reactions:
            raise KeyError(f"reaction {rid!r} not in model")
        if rid not in out:
            out.append(rid)
    return out


def resolve_gene_id(model: cobra.Model, gid: str):
    """Return the model gene matching `gid` or `gid + '.5'`; None if absent."""
    for cand in (gid, gid + ".5"):
        if cand in model.genes:
            return model.genes.get_by_id(cand)
    return None


def canon_ids(model: cobra.Model, names):
    """Gene names (bare NCU ids or '.5'-suffixed) -> this model's gene ids, so every script runs on the original and the merged models. Unknown names raise."""
    out = []
    for n in names:
        g = resolve_gene_id(model, str(n).strip().replace(".5", ""))
        if g is None:
            raise KeyError(f"gene {n!r} not in model")
        out.append(g.id)
    return out


def resolve_targets(model: cobra.Model, gene_ids, what: str = "targets"):
    """Split gene_ids into (present_gene_objects, missing_ids) and LOG both.

    Raises RuntimeError if nothing resolves, so a regulatory rule can never be
    silently applied to zero genes.
    """
    present, missing = [], []
    for gid in gene_ids:
        g = resolve_gene_id(model, gid)
        (present if g is not None else missing).append(g if g is not None else gid)
    logging.info("%s: %d/%d resolved in model", what, len(present), len(list(gene_ids)))
    if missing:
        logging.warning("%s NOT IN MODEL (rule cannot act on them): %s", what, missing)
    if not present:
        raise RuntimeError(f"None of the {what} resolve in the model -- refusing to continue.")
    return present, missing


# ---------------------------------------------------------------------------
# Media
# ---------------------------------------------------------------------------
# Formula missing in the SBML for these metabolites; carbon counts from chemistry.
CARBON_OVERRIDE = {"CIT-TRANS-RXN-L2R": 6}  # citrate C6H5O7


def n_carbon(model: cobra.Model, rxn_id: str) -> int:
    if rxn_id in CARBON_OVERRIDE:
        return CARBON_OVERRIDE[rxn_id]
    rxn = model.reactions.get_by_id(rxn_id)
    mets = list(rxn.metabolites)
    formula = mets[0].formula or ""
    m = re.search(r"C(\d*)(?![a-z])", formula)
    if not m:
        raise ValueError(f"No carbon in formula {formula!r} for {rxn_id}")
    return int(m.group(1) or 1)


def set_minimal_base(model: cobra.Model) -> None:
    """Close all L2R supply, reopen ONLY the explicit inorganic list. In-place."""
    for ex in model.exchanges:
        if ex.id.endswith("L2R"):
            ex.upper_bound = 0.0
    for rid in INORGANIC_L2R:
        model.reactions.get_by_id(rid).upper_bound = 1000.0


def all_conditions() -> dict:
    """label -> (class, exchange id). Target first."""
    out = {f"target:{k}": ("target", v) for k, v in TARGET.items()}
    for cls, d in CLASSES.items():
        for k, v in d.items():
            out[f"{cls}:{k}"] = (cls, v)
    return out


def carbon_rates(model: cobra.Model) -> dict:
    """label -> uptake rate (mmol/gDW/h) delivering exactly C_BUDGET mmol C."""
    return {lab: C_BUDGET / n_carbon(model, rid) for lab, (_, rid) in all_conditions().items()}


def apply_carbon(model: cobra.Model, rxn_id: str, rate: float) -> None:
    rxn = model.reactions.get_by_id(rxn_id)
    if rxn_id.endswith("L2R"):
        rxn.upper_bound = rate
    else:
        rxn.lower_bound = -rate


def validate_media(model: cobra.Model) -> None:
    """Assert every medium ID exists and no ID is used twice."""
    seen = {}
    for lab, (_, rid) in all_conditions().items():
        if rid not in model.reactions:
            raise KeyError(f"Medium exchange {rid} ({lab}) not in model")
        if rid in seen:
            raise ValueError(f"{rid} used by both {seen[rid]} and {lab}")
        seen[rid] = lab
    for rid in INORGANIC_L2R:
        if rid not in model.reactions:
            raise KeyError(f"Inorganic exchange {rid} not in model")


def growth_all_conditions(model: cobra.Model, rates: dict) -> dict:
    """FBA growth on each single-carbon condition; model state is restored."""
    out = {}
    conds = all_conditions()
    for lab, (_, rid) in conds.items():
        with model:
            apply_carbon(model, rid, rates[lab])
            out[lab] = model.slim_optimize(error_value=0.0)
    return out


def blocked_reactions(model: cobra.Model, genes) -> frozenset:
    """Reaction IDs disabled when `genes` are deleted (GPR-aware)."""
    with model:  # context: knockout is reverted on exit
        blocked = knock_out_model_genes(model, list(genes))
        return frozenset(r.id for r in blocked)
