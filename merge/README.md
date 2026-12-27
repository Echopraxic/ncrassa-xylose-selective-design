# Consensus N. crassa model -- working draft v0.1 (name to be decided)

Status: **first pass, not for citation.** Built from iJDZ836 (Dreyfuss et al. 2013) with evidence-tiered edits.

## Policy (decided with the author, 2026-11-21)
- **Tiered edits, every edit tagged** (`curation_tier` in the reaction annotation and in `changelog.csv`):
  **A** identifier/database-backed; **B** annotation-supported with independent data; **C** hypothesis-grade (switchable).
- Two variants: `ncrassa_merged_v0.1_core.xml` (A+B) and `ncrassa_merged_v0.1_full.xml` (A+B+C).
- Genes: mapped to the current OR74A genome (FungiDB release 71), `.5` suffix dropped, legacy id kept in the gene annotation.
  `s0001` (spontaneous pseudo-gene) and mitochondrial `NCU_160xx` ids kept and flagged. The G6PDH rule is reduced to NCU09111;
  the orphaned G2T-7, G2T-8 and *frost* (NCU07483) are removed, with the old rule recorded in the changelog.
- Naming, licence and hosting are **undecided** (author chose "build now, decide later").

## Edits applied
| ID | Tier | What |
|---|---|---|
| E00 | A | SBML-safe identifiers: ids starting with `_` + digit are prefixed (`rxn`/`met`); cobra's reader otherwise decodes `__1__` as a control character and GLPK rejects it (found and fixed during this build). |
| E01 | A | Gene-id remap (815 unchanged, 9 renamed/merged, 9 mitochondrial and 4 non-NCU kept). |
| E02/E02b | B | G6PDH rule -> NCU09111; 3 orphan genes removed. |
| E03 | B | NCU04401 (*fba-2*) added as an isozyme of fructose-1,6-bisphosphate aldolase. |
| E04 | C | 6-phosphogluconate dehydrogenase genes as isozymes, NCU11370 added. |
| E05 | C | Oxidoreductive galactose pathway (4 reactions, mass-balanced). |
| E06 | C | L-rhamnose: exchange, *sut-28* uptake, 4 Li steps (*lra-1*, *lrl-1*, *lrd-1*, KDR aldolase NCU03086 or NCU02734) + L-lactaldehyde oxidation (gene unassigned). |
| E07 | C | D-galacturonate: exchange, *gat-1* uptake, reductase (NCU09533), dehydratase (NCU07064), aldolase (NCU09532), L-glyceraldehyde reductase (NCU01906, inferred from phenotype). |
| E08 | C | D-mannose: exchange, uptake (transporter unassigned), hexokinase step (NCU02542/NCU06996/NCU04728) into the existing mannose-6-phosphate isomerase. |
| E09 | C | **Deliberately not added:** D-glucuronate pathway (wild type does not grow on it in Li Table S4; Li's pathway has a 'hypothetical reaction'). |

`flags.csv` lists eight issues recorded but **not** changed (TPI compartment mismatch, duplicated glucokinase rule, gene-less hexose
uptake reactions, the HMG-CoA/acetoacetate supply route, carbon sources with no wild-type growth, stock-medium free carbon, non-NCU
ids, missing sugar pathways).

## Regression results (`regression_report.txt`)
- Growth on all 21 growth-supporting carbon-normalised conditions: **identical** to the original in both variants.
- Single-gene essentiality calls (stock medium): **0 of 834/835 genes changed**. Agreement with knockout-recovery records is unchanged
  (specificity 0.93-0.94; sensitivity 0.29-0.30 with standard FBA at a 5% cut-off, lower than the 0.38 reported for the original published predictions).
- D1 (PFK + G6PDH): unchanged. D2 (*fba-1* + G6PDH): now **fails** (97% sugar growth) as intended; **D2' (*fba-1* + *fba-2* + G6PDH) works**.
- Galactose Leloir block: 0.0 in original and core; **1.0 in full** (tier C), as Li et al. 2026 observed.

## Li pathway validation (`validate_li_pathways.py`, `li_pathway_validation*.csv`)
Wild type grows on rhamnose (0.79 h-1), galacturonate (0.71) and mannose (0.86) at 50 mmol C gDW-1 h-1, as in the data. Single-deletion predictions vs Li Table S4:
**4 of 9 matched before any data-informed tuning** (`_PREFIT.csv`: *lrd-1*, *lrl-1*, *lga-1*, *emp-1*). Three mismatches revealed errors in my first gene assignments (NCU03086 as sole
aldolase although its deletion has no effect; *gar-1* and *gcy-2* as isozymes although deleting either is severe), which I then corrected from the data -> **7 of 9**.
**That gain is by construction, not independent validation.** Still unexplained: *sodh-1* on galacturonate (measured 0.26, predicted 1.0) and *ccl-1* on rhamnose (0.56 vs 1.0).
Regression after adding the pathways: growth on all 21 conditions unchanged; zero essentiality-call changes; FULL variant now 844 genes.

## Not done yet
`li_pathway_todo.csv` lists the remaining gaps (186 gene rows, 13 pathways). Rhamnose, galacturonate and mannose are now in the FULL variant; still missing are the
possible paralogs in TCA/glycolysis/glyoxylate/PPP (no EC given in Li's table; need function review), the gluconate steps and glucuronate (see E09). Also not done: transporter assignments for the
gene-less hexose uptake reactions, review of the HMG-CoA route, mass/charge-balance audit of the legacy reactions, MEMOTE/FROG reports,
the CRE-1 regulatory layer, naming and release.

## Rebuild
`python merge/build_merged_model.py` then `python merge/regression_tests.py` (from the project root).

## Follow-ups completed 2026-11-21
- Paralog review (flag F10): `paralog_triage.csv`, `paralog_sensitivity.py/.csv`. No paralog added; if NCU09470 (function unknown; listed by Li 2026 at the aldolase step) were an extra aldolase isozyme it would break D2' (its expression is near zero).
- HMG-CoA route (F04): explained by a leucine-catabolism route (see flag); the artefact in F09 (biomass FADH2) is a separate issue.
- Transporter candidates (F11): `transporter_candidates.csv`, not applied.
- Basic quality checks (F12): `quality_checks.py/.csv`, `imbalanced_reactions_inherited.csv`. MEMOTE/FROG not run (memote not installed).

## v0.2 (2026-11-21): `ncrassa_merged_v0.2_{core,full}.xml`, built by `build_v02.py` from v0.1; edits in `changelog_v02.csv`
E10 Fe2+ import (gene-less), E11 methionine-salvage completion (ARD NCU00147 + KMTB transaminase), E12 spermine synthase gene (NCU04698), E13 biomass cofactors (iJO1366 values as proxy), E14 FADH2 term removed.
Effect: essentiality vs Ahn 2026 on minimal sucrose, sensitivity 0.30 -> 0.42, specificity 0.935 -> 0.90 (both halves of a seeded 50/50 split agree). Designs D1/D2', leak tolerance, Li xylose rho 0.82 and the exhaustive pair search are unchanged; five previously listed designs become non-viable (impact/).
Not adopted after testing: E15 expression-filtered GPRs (merge/expr_gpr.py) and E-Flux capacity constraints (accuracy/eflux_test.py) gave no gain. Worklist for manual OR-isozyme review: accuracy/or_isozyme_review.csv. GAM/NGAM calibration was not possible: with carbon-normalised uptake every sugar gives the same predicted growth, so Li's WT masses cannot constrain them (accuracy/li_wt_yield.py).

## Running the design searches on the merged models (2026-11-21)
`NC_MODEL=merge/ncrassa_merged_v0.2_core.xml` selects the model for every script (`ncrassa_common.MODEL_PATH`). Gene names may be bare or '.5'-suffixed (`nc.canon_ids`); triples_search.py, design4_score.py, stress_v2.py, dfba_ccr.py and annotation_sensitivity.py were made id-agnostic (original-model output of annotation_sensitivity.py verified identical). Pair seeds for triples_search.py come from `TRIPLES_SEEDS_FILE` (use `impact/enum_v02/hit_sets.csv` for v0.2).
Validation: the exact search at depth 2 on v0.2 reproduces the exhaustive pair enumeration exactly (15/15 pairs). Full depth-3 run: `impact/triples_v02/` (about 3 h on 8 cores); compare with `python impact/compare_triples.py`.
Result (2026-11-21, 257 min, 1,520,287 nodes, 0 errors): 55 minimal triples on v0.2 vs 108 on the stock model; 52 shared. Of 56 stock-only: 51 used G2T-7/G2T-8/frost (replaced by 17 NCU09111 designs), 4 NAD/kynurenine, 1 PGL pair + fba-1 (fails once fba-2 is an aldolase). 3 v0.2-only: D2' and its two 6PGDH variants. Details: impact/triples_comparison.txt.

## Release note
Only the two `core` variants (v0.1, v0.2) are distributed with the study repository. The `*_full` variants are
not included; `build_merged_model.py` followed by `build_v02.py` regenerates them. `quality_checks.py` and
`validate_li_pathways.py` read the full variants and need that rebuild first.
