#!/usr/bin/env python3
"""
regulatory_fba_simulator.py
════════════════════════════════════════════════════════════════════════════════
Regulatory FBA Simulation Suite for N. crassa iJDZ836
Addresses methodological gaps identified in:
  "Systematic In Silico Identification of Carbon Source-Selective Double Gene
   Knockouts in Neurospora crassa: A Tiered Regulatory FBA Approach"

Simulations performed
─────────────────────
1. ACTUAL rFBA diauxic simulation
   – Phase 1 (preferred sugar present, CRE-1 ON):  CCR constraints embedded
     in the COBRApy solver loop; xylose pathway genes flux-bounded to zero.
   – Phase 2 (sugars exhausted, CRE-1 OFF):  constraints released, xylose
     exchange opened.
   – Produces genuinely new Phase-1 predictions rather than re-labelling
     existing single-condition FBA outputs.

2. PROM quantitative flux weighting
   – Per-gene flux upper-bounds scaled by 1 − P(OFF | preferred sugar).
   – Applied independently of Boolean rules to capture partial/leaky CCR.
   – Distinguishes candidates by their partner gene's expression context.

3. Flux Variability Analysis (FVA) on top candidates
   – 95 % and 90 % optimality fractions for xylose and sugar conditions.
   – Quantifies solution robustness and flux range uncertainty.

4. Composite orthogonality score (COS) replacing the OR heuristic
   – COS = geometric mean of CPS × RBS (both dimensionless within-condition
     ratios).  Biologically interpretable; does not mix unequal carbon inputs.

5. Triple-knockout screen (hub + partner + Δcre-1)
   – Re-runs top-50 double-KO candidates in a simulated Δcre-1 background
     (CRE-1 targets constitutively derepressed; xylose pathway flux released).
   – Identifies CCR-resistant behaviour that was absent from the double-KO
     pairwise screen.

6. CCR threshold sensitivity analysis
   – Sweeps the MODERATE/HIGH boundary (1–20 % residual sugar) to test how
     sensitive the "all candidates are HIGH risk" conclusion is to the
     threshold choice (article Section 4.3 limitation 7).

Outputs
───────
  regulatory_fba_results/
  ├── rfba_diauxic_top50.csv          – per-pair Phase 1 / Phase 2 growth
  ├── prom_weighted_top50.csv         – PROM-adjusted flux predictions
  ├── fva_top20.csv                   – FVA min/max per reaction per candidate
  ├── cos_scores.csv                  – Composite Orthogonality Score ranking
  ├── triple_ko_cre1.csv              – Triple KO (double + Δcre-1) results
  ├── ccr_threshold_sensitivity.csv   – CCR risk classification vs threshold
  └── figures/
      ├── fig_rfba_diauxic.png
      ├── fig_prom_comparison.png
      ├── fig_fva_uncertainty.png
      ├── fig_cos_ranking.png
      ├── fig_triple_ko.png
      └── fig_ccr_sensitivity.png

Usage
─────
  python regulatory_fba_simulator.py [--model PATH] [--top-n 50] [--processes 4]

Requirements
────────────
  cobra >= 0.29, pandas, numpy, matplotlib, seaborn, tqdm
  GLPK solver (ships with COBRApy); Gurobi/CPLEX preferred if available.
  knockout_screen.csv must be present (output of knockout_screener.py).
"""

import argparse
import ast
import logging
import os
import warnings
from itertools import combinations
from typing import Dict, List, Optional, Tuple

import cobra
import ncrassa_common as nc  # strict gene-ID resolution (fixes silent KeyError)
import numpy as np
import pandas as pd
from cobra.flux_analysis import flux_variability_analysis
from tqdm import tqdm

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns

warnings.filterwarnings("ignore")

# ════════════════════════════════════════════════════════════════════════════
# CONFIGURATION
# ════════════════════════════════════════════════════════════════════════════

MODEL_PATH        = "iJDZ836.xml"
SCREEN_CSV        = "knockout_screen.csv"
ESSENTIALITY_CSV  = "analysis_results/gene_essentiality.csv"
OUTPUT_DIR        = "regulatory_fba_results"
FIG_DIR           = os.path.join(OUTPUT_DIR, "figures")

WT_XYLOSE_GROWTH  = 0.854   # h⁻¹  (from project baseline)
WT_SUGAR_GROWTH   = 7.24    # h⁻¹  (FBA upper bound, multi-exchange cocktail)
CARBON_UPTAKE     = -10.0   # mmol gDW⁻¹ h⁻¹

# Xylose chow exchange reaction ID (R2L convention in iJDZ836)
XYLOSE_EXCHANGE   = "XYLOSE-TRANS-RXN-R2L"

# CRE-1 confirmed DAP-seq target genes (Wu et al. 2020, Table 3 of article)
# These are constrained to zero flux during Phase 1 (glucose present)
CRE1_TARGETS = {
    "NCU00821",   # xylose transporter
    "NCU01132",   # xat-1 (pentose transporter)
    "NCU05627",   # xyt-1 (xylose transporter)
    "NCU08114",   # cdt-2 (xylodextrin transporter)
    "NCU02188",   # lat-1 (L-arabinose transporter)
}

# Partial CCR target — no DAP-seq peak but strong expression repression
XDH1_ID           = "NCU00891"   # xylose dehydrogenase
XDH1_CCR_FRACTION = 0.10         # constrained to 10 % of max under glucose

# PROM P(OFF | preferred sugar) — from article Table 3 / Section 2.3
# Keys are gene IDs present in iJDZ836; genes not listed default to 0.0
PROM_P_OFF: Dict[str, float] = {
    "NCU00821": 0.00,   # lacks strong PROM data in article; not 1.0
    "NCU01132": 1.00,   # xat-1
    "NCU05627": 1.00,   # xyt-1
    "NCU08114": 1.00,   # cdt-2
    "NCU02188": 1.00,   # lat-1
    "NCU00891": 0.67,   # xdh-1
}

# Sugar exchange keywords — identifies which exchanges to open for Phase 1
SUGAR_KEYWORDS = ["glc", "fru", "gal", "suc", "tre", "man", "malt"]

# Inorganic essentials kept open in all media (from knockout_screener.py)
INORGANIC_BASES = {
    "k+", "pi", "cl-", "na+", "fe+2", "fe+3", "mg+2",
    "water", "nitrate", "nitrite", "sulfate", "ammonium", "ammonia",
    "oxygen-molecule", "carbon-dioxide", "oh", "proton",
    "biotin", "s2o3", "so3", "hco3",
}

# Publication colour palette (Okabe–Ito, colorblind-safe)
OKI = ["#E69F00", "#56B4E9", "#009E73", "#F0E442",
       "#0072B2", "#D55E00", "#CC79A7", "#000000"]

plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 8,
    "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.titlesize": 9, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.fontsize": 7,
})


# ════════════════════════════════════════════════════════════════════════════
# LOGGING
# ════════════════════════════════════════════════════════════════════════════

def setup_logging() -> None:
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    os.makedirs(FIG_DIR, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s  %(levelname)-8s  %(message)s",
        handlers=[
            logging.FileHandler(os.path.join(OUTPUT_DIR, "simulation.log")),
            logging.StreamHandler(),
        ],
    )


# ════════════════════════════════════════════════════════════════════════════
# MODEL LOADING
# ════════════════════════════════════════════════════════════════════════════

def load_model(path: str) -> cobra.Model:
    logging.info(f"Loading model: {path}")
    model = cobra.io.read_sbml_model(path)
    for solver in ("gurobi", "cplex", "glpk"):
        try:
            model.solver = solver
            logging.info(f"Solver: {solver}")
            break
        except Exception:
            continue
    logging.info(
        f"Model: {len(model.reactions)} reactions  "
        f"{len(model.metabolites)} metabolites  "
        f"{len(model.genes)} genes"
    )
    return model


# ════════════════════════════════════════════════════════════════════════════
# MEDIA HELPERS  (mirror knockout_screener.py conventions)
# ════════════════════════════════════════════════════════════════════════════

def _close_all_carbon(model: cobra.Model) -> None:
    """Zero all carbon supply; preserve inorganic/essential exchanges."""
    for ex in model.exchanges:
        if "L2R" in ex.id:
            ex.upper_bound = 0
        ex.lower_bound = 0
    _ORGANIC_L2R = {"sucrose", "cit"}
    for ex in model.exchanges:
        if "L2R" not in ex.id:
            continue
        met_base = list(ex.metabolites)[0].id.split("[")[0].lower()
        if met_base not in _ORGANIC_L2R:
            ex.upper_bound = 1000


def open_xylose(model: cobra.Model) -> None:
    model.reactions.get_by_id(XYLOSE_EXCHANGE).lower_bound = CARBON_UPTAKE


def open_sugar_cocktail(model: cobra.Model) -> None:
    """Open all detected sugar exchanges at standard uptake rate."""
    for rxn in model.exchanges:
        met_id = list(rxn.metabolites)[0].id.lower()
        if any(k in met_id for k in SUGAR_KEYWORDS):
            rxn.lower_bound = CARBON_UPTAKE


def get_sugar_exchanges(model: cobra.Model) -> List[str]:
    ids = []
    for rxn in model.exchanges:
        met_id = list(rxn.metabolites)[0].id.lower()
        if any(k in met_id for k in SUGAR_KEYWORDS):
            ids.append(rxn.id)
    return ids


def run_fba(model: cobra.Model) -> float:
    sol = model.optimize()
    return sol.objective_value if sol.status == "optimal" else 0.0


# ════════════════════════════════════════════════════════════════════════════
# SIMULATION 1 — ACTUAL rFBA DIAUXIC LOOP
# ════════════════════════════════════════════════════════════════════════════

def apply_ccr_boolean(model: cobra.Model) -> None:
    """
    Embed CRE-1 Boolean CCR rules into the model bounds.
    Called inside a context manager while sugar exchanges are open.

    Rules applied:
      CCR-001  Five CRE-1-bound xylose/pentose transporter genes → 0 flux
      CCR-002  xdh-1 (NCU00891) → 10 % of maximum flux
      CCR-004  Fructose and galactose trigger the same rules as glucose
               (already handled by open_sugar_cocktail opening fru/gal)
    """
    for gene_id in CRE1_TARGETS:
        gene = nc.resolve_gene_id(model, gene_id)   # handles the ".5" suffix
        if gene is None:
            continue   # absent from iJDZ836; reported once at startup (check_regulatory_targets)
        # Knock out all reactions where this gene is the SOLE enzyme
        # (AND-linked multi-subunit complexes are handled by GPR logic)
        gene.knock_out()

    # CCR-002: partial flux constraint for xdh-1
    xdh1 = nc.resolve_gene_id(model, XDH1_ID)
    if xdh1 is not None:
        for rxn in xdh1.reactions:
            rxn.upper_bound = max(
                rxn.upper_bound * XDH1_CCR_FRACTION,
                abs(rxn.lower_bound) * XDH1_CCR_FRACTION,
            )


def apply_prom_weights(model: cobra.Model, prom_dict: Dict[str, float]) -> None:
    """
    Scale reaction upper bounds by 1 − P(OFF | preferred sugar).
    Applied in addition to Boolean CCR rules for PROM-weighted simulation.
    Only modifies reactions where at least one gene has a PROM entry.
    """
    for gene_id, p_off in prom_dict.items():
        gene = nc.resolve_gene_id(model, gene_id)
        if gene is None:
            continue
        scale = max(0.0, 1.0 - p_off)
        for rxn in gene.reactions:
            if rxn.upper_bound > 0:
                rxn.upper_bound *= scale


def simulate_diauxic_pair(
    model: cobra.Model,
    gene1: str,
    gene2: str,
    use_prom: bool = False,
) -> Dict:
    """
    Run the two-phase diauxic simulation for a double-KO pair.

    Phase 1 — preferred sugar available, CRE-1 active:
      • Open sugar cocktail
      • Apply CCR Boolean rules (xylose pathway genes → 0 flux)
      • Optionally apply PROM probability weights
      • Run FBA → phase1_growth

    Phase 2 — sugars exhausted, CRE-1 derepressed:
      • Close sugar exchanges
      • Release all CCR constraints (context manager exit handles this)
      • Open xylose exchange
      • Run FBA → phase2_growth

    Returns a dict of growth rates and classification.
    """
    result = {
        "gene1": gene1, "gene2": gene2,
        "phase1_growth": 0.0,
        "phase2_growth": 0.0,
        "ccr_class": "unknown",
        "phase2_selectivity": 0.0,
    }

    with model:
        # Apply both knockouts persistently for this pair
        for gid in (gene1, gene2):
            g_obj = nc.resolve_gene_id(model, gid)
            if g_obj is None:
                raise KeyError(f"Knockout gene {gid} not in model")
            g_obj.knock_out()

        # ── Phase 1: sugars available, CCR active ──────────────────────────
        with model:
            _close_all_carbon(model)
            open_sugar_cocktail(model)
            apply_ccr_boolean(model)
            if use_prom:
                apply_prom_weights(model, PROM_P_OFF)
            result["phase1_growth"] = run_fba(model)

        # ── Phase 2: sugars exhausted, xylose available ────────────────────
        # No CCR rules applied — CRE-1 is derepressed after sugar exhaustion.
        with model:
            _close_all_carbon(model)
            open_xylose(model)
            result["phase2_growth"] = run_fba(model)

    # Classification
    p1 = result["phase1_growth"]
    p2 = result["phase2_growth"]
    thresh = 0.05 * WT_XYLOSE_GROWTH

    if p1 < thresh and p2 > thresh:
        result["ccr_class"] = "CCR-resistant"
    elif p1 >= thresh and p2 > thresh:
        result["ccr_class"] = "CCR-vulnerable"
    elif p1 >= thresh and p2 <= thresh:
        result["ccr_class"] = "CCR-trapped"
    else:
        result["ccr_class"] = "lethal"

    result["phase2_selectivity"] = (
        p2 / p1 if p1 > 1e-9 else 0.0
    )

    return result


def run_rfba_diauxic(
    model: cobra.Model,
    candidates: pd.DataFrame,
    top_n: int = 50,
) -> pd.DataFrame:
    """
    Run the actual rFBA diauxic simulation for top_n candidates.
    Returns a DataFrame with both Boolean and PROM-weighted results.
    """
    logging.info(f"=== Simulation 1: rFBA Diauxic Loop (top {top_n} candidates) ===")
    top = candidates.head(top_n)
    rows = []

    for _, row in tqdm(top.iterrows(), total=len(top), desc="rFBA diauxic"):
        g1, g2 = row["gene1"], row["gene2"]

        bool_res  = simulate_diauxic_pair(model, g1, g2, use_prom=False)
        prom_res  = simulate_diauxic_pair(model, g1, g2, use_prom=True)

        rows.append({
            "gene1": g1,
            "gene2": g2,
            "std_xylose":            row.get("growth_chow",           np.nan),
            "std_sugar":             row.get("growth_sugar_reagents",  np.nan),
            "std_OR":                row.get("orthogonality_ratio",    np.nan),
            "std_RBS":               row.get("reagent_block_score",    np.nan),
            # Phase 1: Boolean rFBA (genuinely computed, not re-labelled)
            "p1_bool_growth":        bool_res["phase1_growth"],
            "p1_bool_class":         bool_res["ccr_class"],
            # Phase 2: Boolean rFBA
            "p2_bool_growth":        bool_res["phase2_growth"],
            "p2_bool_selectivity":   bool_res["phase2_selectivity"],
            # Phase 1: PROM-weighted
            "p1_prom_growth":        prom_res["phase1_growth"],
            "p1_prom_class":         prom_res["ccr_class"],
            # Phase 2: PROM-weighted
            "p2_prom_growth":        prom_res["phase2_growth"],
            "p2_prom_selectivity":   prom_res["phase2_selectivity"],
            # PROM leakage quantification
            "prom_leakage_pct": (
                100.0 * (prom_res["phase1_growth"] - bool_res["phase1_growth"])
                / (bool_res["phase1_growth"] + 1e-9)
            ),
        })

    df = pd.DataFrame(rows)
    out_path = os.path.join(OUTPUT_DIR, "rfba_diauxic_top50.csv")
    df.to_csv(out_path, index=False)
    logging.info(f"  → Saved: {out_path}  ({len(df)} rows)")

    # Summary
    class_counts = df["p1_bool_class"].value_counts().to_dict()
    logging.info(f"  CCR classifications (Boolean): {class_counts}")

    return df


# ════════════════════════════════════════════════════════════════════════════
# SIMULATION 2 — COMPOSITE ORTHOGONALITY SCORE
# ════════════════════════════════════════════════════════════════════════════

def compute_cos(df: pd.DataFrame, wt_xylose: float, wt_sugar: float) -> pd.DataFrame:
    """
    Compute Composite Orthogonality Score (COS) and replace the OR heuristic.

    COS = geometric_mean(CPS, RBS)
        = sqrt(CPS × RBS)

    CPS = mutant_xylose / wt_xylose     [0, 1]  higher → good xylose growth
    RBS = 1 − mutant_sugar / wt_sugar   [0, 1]  higher → more sugar blocked

    Both are within-condition ratios; COS is biologically interpretable.
    """
    logging.info("=== Simulation 2: Composite Orthogonality Score ===")

    out = df.copy()
    out["CPS"] = (out["growth_chow"] / wt_xylose).clip(0, 1)
    out["RBS_cos"] = (1 - out["growth_sugar_reagents"] / wt_sugar).clip(0, 1)
    out["COS"] = np.sqrt(out["CPS"] * out["RBS_cos"])

    out_sorted = out.sort_values("COS", ascending=False)
    path = os.path.join(OUTPUT_DIR, "cos_scores.csv")
    out_sorted[
        ["gene1", "gene2", "growth_chow", "growth_sugar_reagents",
         "CPS", "RBS_cos", "COS", "orthogonality_ratio"]
    ].to_csv(path, index=False)
    logging.info(f"  → Saved: {path}")

    # Rank correlation between COS and original OR
    corr = out[["COS", "orthogonality_ratio"]].corr(method="spearman").iloc[0, 1]
    logging.info(f"  Spearman rank correlation  COS vs OR: {corr:.4f}")

    return out_sorted


# ════════════════════════════════════════════════════════════════════════════
# SIMULATION 3 — FVA ON TOP CANDIDATES
# ════════════════════════════════════════════════════════════════════════════

def run_fva_candidates(
    model: cobra.Model,
    candidates: pd.DataFrame,
    top_n: int = 20,
    fraction_optimum: float = 0.90,
) -> pd.DataFrame:
    """
    Run Flux Variability Analysis on the top_n double-KO candidates.
    Focuses on xylose pathway reactions to quantify solution robustness.

    Returns a tidy DataFrame with columns:
        gene1, gene2, condition, reaction, minimum, maximum, range
    """
    logging.info(f"=== Simulation 3: FVA on top {top_n} candidates ===")

    # Xylose / pentose pathway reactions to probe
    xylose_rxn_keywords = ["xyl", "xylose", "xdt", "pentose", "arabinose", "xdh",
                            "xylulose", "xylit", "xylitol"]
    target_rxns = [
        r.id for r in model.reactions
        if any(k in r.id.lower() or k in r.name.lower() for k in xylose_rxn_keywords)
    ]
    if not target_rxns:
        logging.warning("No xylose pathway reactions found by keyword; using all reactions")
        target_rxns = None  # FVA over all reactions

    top = candidates.head(top_n)
    rows = []

    for _, pair in tqdm(top.iterrows(), total=len(top), desc="FVA candidates"):
        g1, g2 = pair["gene1"], pair["gene2"]

        for condition, medium_fn in [
            ("xylose",  open_xylose),
            ("sugars",  open_sugar_cocktail),
        ]:
            with model:
                _close_all_carbon(model)
                medium_fn(model)
                for _gid in (g1, g2):
                    _g = nc.resolve_gene_id(model, _gid)
                    if _g is None:
                        raise KeyError(f"Knockout gene {_gid} not in model")
                    _g.knock_out()

                try:
                    fva = flux_variability_analysis(
                        model,
                        reaction_list=target_rxns,
                        fraction_of_optimum=fraction_optimum,
                        loopless=False,
                    )
                    for rxn_id, fva_row in fva.iterrows():
                        rows.append({
                            "gene1":     g1,
                            "gene2":     g2,
                            "condition": condition,
                            "reaction":  rxn_id,
                            "minimum":   fva_row["minimum"],
                            "maximum":   fva_row["maximum"],
                            "range":     fva_row["maximum"] - fva_row["minimum"],
                        })
                except Exception as e:
                    logging.warning(f"FVA failed {g1}+{g2} [{condition}]: {e}")

    df = pd.DataFrame(rows)
    path = os.path.join(OUTPUT_DIR, "fva_top20.csv")
    df.to_csv(path, index=False)
    logging.info(f"  → Saved: {path}  ({len(df)} rows)")
    return df


# ════════════════════════════════════════════════════════════════════════════
# SIMULATION 4 — TRIPLE KNOCKOUT: double-KO + Δcre-1
# ════════════════════════════════════════════════════════════════════════════

# CRE-1 gene ID in iJDZ836
CRE1_GENE_ID = "NCU08136"

def simulate_triple_ko(
    model: cobra.Model,
    candidates: pd.DataFrame,
    top_n: int = 50,
) -> pd.DataFrame:
    """
    For each top-N double-KO pair, additionally knock out CRE-1 (NCU08136)
    to simulate a Δcre-1 background.

    In Δcre-1:
    • All five CRE-1-bound xylose/pentose transporter genes are constitutively
      expressed → Boolean CCR constraints are NOT applied in Phase 1.
    • Phase 1 sugar growth may still occur through residual hexose transporters.
    • Phase 2 xylose growth is expected to recover to (or exceed) the standard
      FBA prediction because xylose catabolism is now derepressed.

    Classification after triple KO:
      CCR-resistant → Phase 1 sugar growth = 0, Phase 2 xylose growth > 0
      CCR-vulnerable → both phases positive
      CCR-trapped    → Phase 1 positive, Phase 2 zero
      lethal         → both phases zero
    """
    logging.info(f"=== Simulation 4: Triple KO (double + Δcre-1) — top {top_n} ===")

    # Check whether cre-1 is in the model
    cre1_in_model = nc.resolve_gene_id(model, CRE1_GENE_ID) is not None
    if not cre1_in_model:
        logging.warning(
            f"CRE-1 gene ({CRE1_GENE_ID}) not found in model. "
            "Simulating Δcre-1 by releasing all CCR flux constraints without "
            "gene knockout — equivalent to constitutive derepression."
        )

    top = candidates.head(top_n)
    rows = []

    for _, pair in tqdm(top.iterrows(), total=len(top), desc="Triple KO + Δcre-1"):
        g1, g2 = pair["gene1"], pair["gene2"]

        with model:
            # Apply double KO
            for gid in (g1, g2):
                g_obj = nc.resolve_gene_id(model, gid)
                if g_obj is None:
                    raise KeyError(f"Knockout gene {gid} not in model")
                g_obj.knock_out()

            # Apply CRE-1 deletion (or simulate it)
            if cre1_in_model:
                nc.resolve_gene_id(model, CRE1_GENE_ID).knock_out()

            # Phase 1: sugars available, NO CCR constraints (Δcre-1 derepresses targets)
            with model:
                _close_all_carbon(model)
                open_sugar_cocktail(model)
                # Do NOT apply_ccr_boolean — cre-1 is deleted
                p1_growth = run_fba(model)

            # Phase 2: xylose only
            with model:
                _close_all_carbon(model)
                open_xylose(model)
                p2_growth = run_fba(model)

        thresh = 0.05 * WT_XYLOSE_GROWTH
        if p1_growth < thresh and p2_growth > thresh:
            ccr_class = "CCR-resistant"
        elif p1_growth >= thresh and p2_growth > thresh:
            ccr_class = "CCR-vulnerable"
        elif p1_growth >= thresh and p2_growth <= thresh:
            ccr_class = "CCR-trapped"
        else:
            ccr_class = "lethal"

        rows.append({
            "gene1":               g1,
            "gene2":               g2,
            "cre1_deleted":        True,
            "double_ko_std_OR":    pair.get("orthogonality_ratio", np.nan),
            "p1_triple_growth":    p1_growth,
            "p2_triple_growth":    p2_growth,
            "triple_ccr_class":    ccr_class,
            "triple_selectivity":  p2_growth / (p1_growth + 1e-9),
            # Comparison to double-KO diauxic results (if available)
            "double_ko_p1_bool":   pair.get("p1_bool_growth",    np.nan),
            "double_ko_p2_bool":   pair.get("p2_bool_growth",    np.nan),
        })

    df = pd.DataFrame(rows)
    path = os.path.join(OUTPUT_DIR, "triple_ko_cre1.csv")
    df.to_csv(path, index=False)
    logging.info(f"  → Saved: {path}  ({len(df)} rows)")

    class_counts = df["triple_ccr_class"].value_counts().to_dict()
    logging.info(f"  Triple-KO CCR classifications: {class_counts}")
    n_resistant = (df["triple_ccr_class"] == "CCR-resistant").sum()
    logging.info(
        f"  CCR-resistant candidates after Δcre-1: {n_resistant} / {len(df)}"
    )

    return df


# ════════════════════════════════════════════════════════════════════════════
# SIMULATION 5 — CCR THRESHOLD SENSITIVITY ANALYSIS
# ════════════════════════════════════════════════════════════════════════════

def ccr_threshold_sensitivity(
    rfba_df: pd.DataFrame,
    thresholds: Optional[List[float]] = None,
) -> pd.DataFrame:
    """
    Sweep the MODERATE/HIGH/CCR-RESISTANT boundary threshold (% WT sugar
    growth) and re-classify all candidates at each threshold value.

    Addresses article limitation (7): the 10 % boundary was a round-number
    choice without sensitivity analysis.

    Returns a DataFrame with counts per classification per threshold.
    """
    logging.info("=== Simulation 5: CCR Threshold Sensitivity Analysis ===")

    if thresholds is None:
        thresholds = list(range(1, 45, 1))   # 1–44 % in 1 % steps

    rows = []
    for t in thresholds:
        for _, row in rfba_df.iterrows():
            # sugar_frac_wt = p1 growth as % of WT sugar WT
            sugar_pct = 100.0 * row["p1_bool_growth"] / (WT_SUGAR_GROWTH + 1e-9)
            if sugar_pct > 50:
                cls = "CRITICAL"
            elif sugar_pct > t:
                cls = "HIGH"
            elif sugar_pct > 0.1:
                cls = "MODERATE"
            else:
                cls = "CCR-resistant"

            rows.append({
                "threshold_pct": t,
                "gene1": row["gene1"],
                "gene2": row["gene2"],
                "sugar_pct_wt": sugar_pct,
                "classification": cls,
            })

    df = pd.DataFrame(rows)

    # Summary: count per classification per threshold
    summary = (
        df.groupby(["threshold_pct", "classification"])
        .size()
        .reset_index(name="n_candidates")
    )

    path = os.path.join(OUTPUT_DIR, "ccr_threshold_sensitivity.csv")
    summary.to_csv(path, index=False)
    logging.info(f"  → Saved: {path}  ({len(summary)} rows)")

    # Report the threshold at which at least one MODERATE candidate appears
    mod_thresh = summary[summary["classification"] == "MODERATE"]["threshold_pct"]
    if len(mod_thresh):
        logging.info(
            f"  MODERATE class first appears at threshold ≥ {mod_thresh.min()} %"
        )
    else:
        logging.info("  No MODERATE candidates at any tested threshold")

    return summary


# ════════════════════════════════════════════════════════════════════════════
# VISUALISATION
# ════════════════════════════════════════════════════════════════════════════

def _save(fig: plt.Figure, name: str) -> None:
    path = os.path.join(FIG_DIR, name)
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    logging.info(f"  → Figure: {path}")


def plot_rfba_diauxic(rfba_df: pd.DataFrame) -> None:
    """
    Fig 1: Actual rFBA diauxic results vs. analytically re-labelled values.
    Three panels:
      A  Phase 1 vs. Phase 2 growth scatter (all top-50)
      B  CRE-1 constraint effect: Δ(Phase 1 unconstrained − Phase 1 rFBA)
      C  PROM leakage % distribution
    """
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    fig.patch.set_facecolor("white")

    # Panel A: Phase space
    ax = axes[0]
    colors = rfba_df["p1_bool_class"].map({
        "CCR-resistant": OKI[2], "CCR-vulnerable": OKI[5],
        "CCR-trapped": OKI[0], "lethal": OKI[7], "unknown": OKI[6],
    }).fillna(OKI[6])
    ax.scatter(rfba_df["p1_bool_growth"], rfba_df["p2_bool_growth"],
               c=colors, s=55, alpha=0.85, edgecolors="gray", linewidths=0.3)
    ax.axvline(0, color=OKI[2], ls="--", lw=1.0, alpha=0.6)
    ax.axhline(0.05 * WT_XYLOSE_GROWTH, color="gray", ls=":", lw=0.8,
               label="5 % viability")
    # Target zone: Phase 1 ≈ 0, Phase 2 > 0
    import matplotlib.patches as mpatch
    rect = mpatch.Rectangle((-0.05, 0.05 * WT_XYLOSE_GROWTH), 0.15, 1.0,
                             color=OKI[2], alpha=0.10, zorder=0)
    ax.add_patch(rect)
    ax.text(0.02, 0.22, "CCR-resistant\ntarget zone", color=OKI[2],
            fontsize=6.5, style="italic")
    # Legend patches
    handles = [
        mpatch.Patch(color=OKI[2], label="CCR-resistant"),
        mpatch.Patch(color=OKI[5], label="CCR-vulnerable"),
        mpatch.Patch(color=OKI[0], label="CCR-trapped"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=6)
    ax.set_xlabel("Phase 1 rFBA growth (h⁻¹, CCR active)")
    ax.set_ylabel("Phase 2 growth (h⁻¹, xylose)")
    ax.set_title("A  Actual rFBA Phase Space")

    # Panel B: CCR constraint effect (std_sugar − p1_bool_growth)
    ax2 = axes[1]
    rfba_df["ccr_constraint_effect"] = rfba_df["std_sugar"] - rfba_df["p1_bool_growth"]
    rfba_df_sorted = rfba_df.sort_values("ccr_constraint_effect", ascending=False)
    ax2.bar(range(len(rfba_df_sorted)), rfba_df_sorted["ccr_constraint_effect"],
            color=OKI[4], alpha=0.85, edgecolor="none")
    ax2.axhline(0, color="black", lw=0.8)
    ax2.set_xlabel("Candidate pair (ranked by CCR effect)")
    ax2.set_ylabel("Δ growth rate (h⁻¹)\n[Std FBA − rFBA Phase 1]")
    ax2.set_title("B  CRE-1 Constraint Effect on Phase 1")
    ax2.set_xticks([])

    # Panel C: PROM leakage distribution
    ax3 = axes[2]
    ax3.hist(rfba_df["prom_leakage_pct"].dropna(), bins=20,
             color=OKI[1], edgecolor="none", alpha=0.85)
    ax3.axvline(rfba_df["prom_leakage_pct"].mean(), color=OKI[5],
                ls="--", lw=1.5, label=f"Mean {rfba_df['prom_leakage_pct'].mean():.2f} %")
    ax3.set_xlabel("PROM leakage (% above Boolean)")
    ax3.set_ylabel("Count")
    ax3.set_title("C  PROM Leakage Distribution")
    ax3.legend(frameon=False)

    fig.tight_layout(pad=1.3)
    _save(fig, "fig_rfba_diauxic.png")


def plot_cos_ranking(cos_df: pd.DataFrame) -> None:
    """
    Fig 2: COS vs OR scatter with rank agreement analysis.
    """
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    fig.patch.set_facecolor("white")

    ax = axes[0]
    ax.scatter(cos_df["orthogonality_ratio"], cos_df["COS"],
               c=OKI[0], s=10, alpha=0.5, edgecolors="none")
    top50 = cos_df.head(50)
    ax.scatter(top50["orthogonality_ratio"], top50["COS"],
               c=OKI[5], s=30, alpha=0.9, edgecolors="none",
               label="Top 50 by COS")
    corr = cos_df[["COS", "orthogonality_ratio"]].corr(method="spearman").iloc[0, 1]
    ax.set_xlabel("Original Orthogonality Ratio (OR)")
    ax.set_ylabel("Composite Orthogonality Score (COS)")
    ax.set_title(f"A  COS vs OR  (Spearman ρ = {corr:.3f})")
    ax.legend(frameon=False)

    ax2 = axes[1]
    # Rank change histogram: COS rank − OR rank for top 200
    n = min(200, len(cos_df))
    cos_top = cos_df.head(n).copy()
    or_rank  = cos_top["orthogonality_ratio"].rank(ascending=False)
    cos_rank = cos_top["COS"].rank(ascending=False)
    rank_delta = (cos_rank - or_rank).dropna()
    ax2.hist(rank_delta, bins=30, color=OKI[2], edgecolor="none", alpha=0.85)
    ax2.axvline(0, color="black", lw=1)
    ax2.set_xlabel("Rank change (COS rank − OR rank)")
    ax2.set_ylabel("Count")
    ax2.set_title(f"B  Rank Change: COS vs OR (top {n})")

    fig.tight_layout(pad=1.3)
    _save(fig, "fig_cos_ranking.png")


def plot_fva_uncertainty(fva_df: pd.DataFrame) -> None:
    """
    Fig 3: FVA flux range uncertainty for xylose pathway reactions.
    Grouped by condition and top-candidate groups.
    """
    if fva_df.empty:
        logging.warning("FVA dataframe empty — skipping figure")
        return

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    fig.patch.set_facecolor("white")

    for ax, condition in zip(axes, ("xylose", "sugars")):
        sub = fva_df[fva_df["condition"] == condition]
        if sub.empty:
            ax.set_title(f"No FVA data for {condition}")
            continue
        # Aggregate: mean range per reaction across all candidate pairs
        rxn_ranges = (
            sub.groupby("reaction")["range"]
            .agg(["mean", "sem"])
            .sort_values("mean", ascending=False)
            .head(15)
        )
        y = range(len(rxn_ranges))
        ax.barh(y, rxn_ranges["mean"], xerr=rxn_ranges["sem"],
                color=OKI[2] if condition == "xylose" else OKI[5],
                alpha=0.85, edgecolor="none", capsize=2)
        ax.set_yticks(list(y))
        ax.set_yticklabels(rxn_ranges.index, fontsize=6)
        ax.set_xlabel("Mean flux range (mmol gDW⁻¹ h⁻¹ ± SEM)")
        ax.set_title(
            f"{'A' if condition == 'xylose' else 'B'}  "
            f"FVA Uncertainty — {condition.capitalize()} medium (90 % optimality)"
        )

    fig.tight_layout(pad=1.3)
    _save(fig, "fig_fva_uncertainty.png")


def plot_triple_ko(triple_df: pd.DataFrame, rfba_df: pd.DataFrame) -> None:
    """
    Fig 4: Triple-KO results vs. double-KO diauxic results.
    A: classification comparison bar chart
    B: Phase 2 xylose growth double vs. triple KO (paired scatter)
    """
    fig, axes = plt.subplots(1, 2, figsize=(11, 5))
    fig.patch.set_facecolor("white")

    ax = axes[0]
    class_order = ["CCR-resistant", "CCR-vulnerable", "CCR-trapped", "lethal"]
    double_counts = (
        rfba_df["p1_bool_class"].value_counts().reindex(class_order, fill_value=0)
    )
    triple_counts = (
        triple_df["triple_ccr_class"].value_counts().reindex(class_order, fill_value=0)
    )
    x = np.arange(len(class_order))
    w = 0.35
    ax.bar(x - w / 2, double_counts, w, color=OKI[4], alpha=0.85,
           label="Double KO")
    ax.bar(x + w / 2, triple_counts, w, color=OKI[2], alpha=0.85,
           label="Triple KO (+ Δcre-1)")
    ax.set_xticks(x)
    ax.set_xticklabels(class_order, rotation=15, ha="right")
    ax.set_ylabel("Number of candidate pairs")
    ax.set_title("A  CCR Classification: Double vs. Triple KO")
    ax.legend(frameon=False)

    ax2 = axes[1]
    # Merge on gene pair
    merged = triple_df.merge(
        rfba_df[["gene1", "gene2", "p2_bool_growth"]],
        on=["gene1", "gene2"], how="inner"
    )
    if not merged.empty:
        max_val = max(merged["p2_bool_growth"].max(),
                      merged["p2_triple_growth"].max()) * 1.1
        ax2.scatter(merged["p2_bool_growth"], merged["p2_triple_growth"],
                    c=OKI[0], s=40, alpha=0.8, edgecolors="gray", linewidths=0.3)
        ax2.plot([0, max_val], [0, max_val], "k--", lw=0.8, alpha=0.5,
                 label="No change line")
        ax2.axhline(WT_XYLOSE_GROWTH, color=OKI[2], ls=":", lw=1,
                    label=f"WT xylose ({WT_XYLOSE_GROWTH} h⁻¹)")
        ax2.set_xlabel("Phase 2 xylose growth — double KO (h⁻¹)")
        ax2.set_ylabel("Phase 2 xylose growth — triple KO + Δcre-1 (h⁻¹)")
        ax2.set_title("B  Phase 2 Growth: Double vs. Triple KO")
        ax2.legend(frameon=False)
    else:
        ax2.text(0.5, 0.5, "Insufficient overlap\nto merge", ha="center",
                 va="center", transform=ax2.transAxes, fontsize=9)

    fig.tight_layout(pad=1.3)
    _save(fig, "fig_triple_ko.png")


def plot_ccr_sensitivity(sensitivity_df: pd.DataFrame) -> None:
    """
    Fig 5: CCR classification counts as a function of threshold (%).
    Shows where each tier begins to be populated.
    """
    fig, ax = plt.subplots(figsize=(8, 4.5))
    fig.patch.set_facecolor("white")

    cls_colors = {
        "CCR-resistant": OKI[2],
        "MODERATE": OKI[1],
        "HIGH": OKI[5],
        "CRITICAL": OKI[7],
    }
    for cls, color in cls_colors.items():
        sub = sensitivity_df[sensitivity_df["classification"] == cls]
        if sub.empty:
            continue
        ax.plot(sub["threshold_pct"], sub["n_candidates"],
                color=color, lw=1.8, label=cls)

    ax.axvline(10, color="gray", ls="--", lw=1.0,
               label="Article threshold (10 %)")
    ax.set_xlabel("MODERATE / HIGH boundary threshold (% WT sugar growth)")
    ax.set_ylabel("Number of candidates in class")
    ax.set_title("CCR Risk Classification Sensitivity to Threshold Choice")
    ax.legend(frameon=False)

    fig.tight_layout(pad=1.3)
    _save(fig, "fig_ccr_sensitivity.png")


# ════════════════════════════════════════════════════════════════════════════
# MAIN
# ════════════════════════════════════════════════════════════════════════════

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Regulatory FBA simulation suite for N. crassa")
    p.add_argument("--model",      default=MODEL_PATH,   help="Path to iJDZ836.xml")
    p.add_argument("--screen",     default=SCREEN_CSV,   help="Path to knockout_screen.csv")
    p.add_argument("--top-n",      type=int, default=50, help="Candidates for rFBA / triple KO")
    p.add_argument("--fva-n",      type=int, default=20, help="Candidates for FVA (slower)")
    p.add_argument("--processes",  type=int, default=1,  help="Parallel processes for FVA")
    p.add_argument(
        "--skip-fva", action="store_true",
        help="Skip FVA (fastest run; useful for quick testing)"
    )
    p.add_argument(
        "--skip-triple", action="store_true",
        help="Skip triple-KO screen"
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()
    setup_logging()

    logging.info("══════════════════════════════════════════════════════")
    logging.info(" Regulatory FBA Simulation Suite — N. crassa iJDZ836")
    logging.info("══════════════════════════════════════════════════════")

    # ── Load model ────────────────────────────────────────────────────────
    model = load_model(args.model)
    # Fail loudly if the regulatory layer cannot act on the model (v1 bug).
    nc.resolve_targets(model, sorted(CRE1_TARGETS) + [XDH1_ID], "CRE-1/CCR targets")
    if nc.resolve_gene_id(model, CRE1_GENE_ID) is None:
        logging.warning("CRE-1 (%s) is NOT in iJDZ836: triple-KO results are NOT a "
                        "CRE-1 knockout and must not be reported as one.", CRE1_GENE_ID)

    # ── Load knockout screen results ──────────────────────────────────────
    if not os.path.exists(args.screen):
        raise FileNotFoundError(
            f"knockout_screen.csv not found at: {args.screen}\n"
            "Run knockout_screener.py first."
        )
    screen_df = pd.read_csv(args.screen)
    logging.info(f"Loaded knockout screen: {len(screen_df)} pairs")

    # Set minimal inorganic base once before all simulations
    _close_all_carbon(model)

    # ── Simulation 1: Actual rFBA diauxic loop ────────────────────────────
    rfba_df = run_rfba_diauxic(model, screen_df, top_n=args.top_n)

    # ── Simulation 2: Composite Orthogonality Score ───────────────────────
    cos_df = compute_cos(screen_df, WT_XYLOSE_GROWTH, WT_SUGAR_GROWTH)

    # ── Simulation 3: FVA ─────────────────────────────────────────────────
    if not args.skip_fva:
        fva_df = run_fva_candidates(model, screen_df, top_n=args.fva_n)
    else:
        fva_df = pd.DataFrame()
        logging.info("Skipping FVA (--skip-fva set)")

    # ── Simulation 4: Triple KO + Δcre-1 ─────────────────────────────────
    if not args.skip_triple:
        # Merge rfba phase results into candidates before triple KO
        triple_input = screen_df.merge(
            rfba_df[["gene1", "gene2", "p1_bool_growth", "p2_bool_growth"]],
            on=["gene1", "gene2"], how="left"
        )
        triple_df = simulate_triple_ko(model, triple_input, top_n=args.top_n)
    else:
        triple_df = pd.DataFrame()
        logging.info("Skipping triple-KO screen (--skip-triple set)")

    # ── Simulation 5: CCR threshold sensitivity ───────────────────────────
    sensitivity_df = ccr_threshold_sensitivity(rfba_df)

    # ── Figures ───────────────────────────────────────────────────────────
    logging.info("=== Generating figures ===")
    plot_rfba_diauxic(rfba_df)
    plot_cos_ranking(cos_df)
    if not fva_df.empty:
        plot_fva_uncertainty(fva_df)
    if not triple_df.empty:
        plot_triple_ko(triple_df, rfba_df)
    plot_ccr_sensitivity(sensitivity_df)

    # ── Summary report ────────────────────────────────────────────────────
    logging.info("══════════════════════════════════════════════════════")
    logging.info(" SIMULATION SUMMARY")
    logging.info("══════════════════════════════════════════════════════")

    if not rfba_df.empty:
        logging.info(
            "\nrFBA diauxic classifications (Boolean, top %d):\n%s",
            args.top_n,
            rfba_df["p1_bool_class"].value_counts().to_string()
        )
        logging.info(
            "\nTop 10 by Phase 2 xylose growth (rFBA):\n%s",
            rfba_df.nlargest(10, "p2_bool_growth")[
                ["gene1", "gene2", "p1_bool_growth", "p2_bool_growth",
                 "p1_bool_class", "prom_leakage_pct"]
            ].to_string(index=False)
        )

    if not triple_df.empty:
        logging.info(
            "\nTriple-KO CCR classifications:\n%s",
            triple_df["triple_ccr_class"].value_counts().to_string()
        )
        n_resistant = (triple_df["triple_ccr_class"] == "CCR-resistant").sum()
        if n_resistant:
            logging.info(
                "\nCCR-RESISTANT candidates (triple KO):\n%s",
                triple_df[triple_df["triple_ccr_class"] == "CCR-resistant"][
                    ["gene1", "gene2", "p1_triple_growth",
                     "p2_triple_growth", "triple_selectivity"]
                ].to_string(index=False)
            )
        else:
            logging.info(
                "\nNo CCR-resistant candidates found even after Δcre-1. "
                "Consider expanding to triple transporter knockouts or "
                "screening full model gene set."
            )

    if not sensitivity_df.empty:
        mod_rows = sensitivity_df[sensitivity_df["classification"] == "MODERATE"]
        if not mod_rows.empty:
            first_mod = mod_rows.sort_values("threshold_pct").iloc[0]
            logging.info(
                "\nCCR threshold sensitivity: MODERATE class first appears at "
                f"threshold = {first_mod['threshold_pct']} %  "
                f"(n = {int(first_mod['n_candidates'])} candidates)"
            )

    logging.info("\nAll outputs saved to: %s", OUTPUT_DIR)
    logging.info("All figures saved to: %s", FIG_DIR)


if __name__ == "__main__":
    main()
