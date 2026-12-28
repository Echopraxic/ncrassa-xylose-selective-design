# In-silico accuracy experiments (2026-11-21) - exploratory, merged model NOT changed
Benchmark: single-gene essentiality on carbon-normalised minimal sucrose vs Ahn 2026 (heterokaryon-only = "essential-like"; n = 719 genes with a clear record, 228 heterokaryon-only).
- Baseline (merged core): sensitivity 0.30, specificity 0.935, AUC ~0.62-0.65. 160 false negatives; 142 have no growth effect at all: 59 delete no reaction (OR-isozyme redundancy), 29 delete only reactions that cannot carry flux on this medium, 54 are bypassed by an alternative route (`fn_classification.csv`).
- Removing the inherited biomass FADH2 term: no essentiality call changes (`ess_variants.py`).
- Adding fixed cofactor demands (CoA, NAD, NADP, FMN, FAD, THF, haem, ubiquinone-9, SAM at 0.001 mmol/gDW) to biomass first makes growth infeasible: the model cannot make pantothenate/CoA or haem on minimal medium. Causes found: (i) no beta-alanine source (pantothenate), (ii) cytosolic Fe2+ has no import route (haem). These are real gaps.
- With stand-in supplies for those two gaps: sensitivity 0.42, specificity 0.91 (`cofactor_biomass.py`, `cofactor_gapfilled_changes.csv`). 50 calls change: 28 heterokaryon-only (right), 11 homokaryon (wrong), 11 no record. The cofactor list was fixed a priori, not selected using the Ahn data, but the same data are used to score it, so this is a plausibility check, not a validated gain.

## Implemented 2026-11-21 (v0.2) - see merge/README.md
Items 1-2 implemented (merge/build_v02.py). Item 3: expression rule tested (no gain), manual worklist written (or_isozyme_review.csv, 79 gene-reaction pairs). Item 4: not identifiable from the available data. Item 5: E-Flux tested (no change in calls, WT growth falls). Paper impact: impact/ (rescore_designs.csv, leak_tolerance.csv, enum_v01/ enum_v02/, li_quant_*.csv).

## Reproducibility note
`ess_variants.log` records `sens 0.298 spec 0.935` (TP 68, FP 32, FN 160, TN 459, n = 719). Those numbers
reproduce exactly with `merge/ncrassa_merged_v0.1_core.xml`, not with the `v0.2_core` file the script now loads:
scoring against the shipped v0.2_core gives sensitivity 0.425 and specificity 0.905 (n = 720), because v0.2 adds
cofactor demands to the biomass reaction. The 0.30 in the first bullet above is therefore a v0.1_core figure.
Scoring the original iJDZ836 gives sensitivity 0.294 and specificity 0.934 (n = 729, 5% growth cut-off), which
are the figures quoted in the paper. Regenerate them with `python accuracy/ess_ijdz836.py` (reads `iJDZ836.xml` and
the Ahn et al. gene-master table listed in `DATA.md`; writes `accuracy/essentiality_ijdz836.csv`).
