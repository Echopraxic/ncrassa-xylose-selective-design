# ncrassa-xylose-selective-design

Code and results for **"Dead-ending hexose catabolism at its convergence point: a
degeneracy-aware cut-set analysis of xylose-selective strain design in *Neurospora crassa*"**
(manuscript in preparation for *Metabolic Engineering*).

The study asks which gene deletions in the genome-scale model iJDZ836 (Dreyfuss et al., 2013) let *N. crassa*
grow on xylose but not on other sugars, how robust those designs are to model error and leaky deletions, and
what carbon catabolite repression (CCR) does to them.

**Status:** companion repository for a manuscript in preparation. Nothing here has been peer reviewed.
**Archive:** every release is deposited on Zenodo. The concept DOI
[10.5281/zenodo.25704695](https://doi.org/10.5281/zenodo.25704695) always resolves to the latest version; each version
also has its own DOI, shown on its Zenodo record. The manuscript cites v1.0.1.
See [CITATION.cff](CITATION.cff) for how to cite.

**Licences (see [LICENSING.md](LICENSING.md)):** code is under the PolyForm Noncommercial License 1.0.0, data and
results are under CC BY-NC 4.0, and the SBML model files keep their CC0 notice. Academic use, modification and
redistribution are permitted; commercial use is not.

## Main results

- **D2′** (lead design): Δ*fba-1* (NCU07807) Δ*fba-2* (NCU04401) ΔNCU09111 (G6PDH). Xylose-only. All three
  strains have a homokaryon in the knockout collection.
- **D1** (conditional): ΔPFK (NCU00629) ΔG6PDH (NCU09111). Sugar-null. No PFK strain is listed.
- A completeness certificate over every 1- and 2-gene blocked-reaction set (417 single, 43,729 pair sets, zero
  witnesses outside the reported designs).
- Dynamic FBA shows CCR, not metabolism, limits both designs. Measured repression strength α is 0.757 to 1.0
  (median 0.9715) from Wu et al. (2020) expression data.
- An earlier public preprint (Mckenna, 2026) reported hub genes that were artifacts of GPR degeneracy,
  substring-defined media and silent software errors. That preprint is superseded and its conclusions are
  withdrawn (notice at https://ssrn.com/abstract=7170616). Its code is not distributed here.

## Layout

| Path | Contents |
|---|---|
| `ncrassa_common.py` | Strict gene-ID resolution, explicit carbon-normalized media. Build on this, not on `legacy_v1/`. |
| `screen_v2.py`, `mcs_v2.py`, `enum_cutsets.py`, `triples_search.py`, `design4_score.py`, `completeness_certificate.py` | Pair, cut-set, triple and quadruple searches and the completeness certificate |
| `dfba_ccr.py`, `ccr_*.py`, `regulatory_fba_simulator.py`, `wu_alpha.py`, `wu_prom.py`, `cre1_s5_check.py` | CCR model and its calibration against Wu et al. (2020) |
| `annotation_sensitivity.py`, `bypass_scan.py`, `fpk_bypass_test.py`, `stress_v2.py`, `galactose_oxidoreductive.py` | Robustness and sensitivity analyses |
| `li_check.py`, `li_quant_check.py`, `carrillo_check.py`, `accuracy/` | Comparison with measured phenotypes (Li 2026, Carrillo 2020, Ahn 2026) |
| `merge/` | Curated variants of iJDZ836: `v0.1_core` (annotation-corrected) and `v0.2_core` (refined), curation ledgers, regression tests. The tier-C `*_full` variants belong to a separate resource paper and are not included; run `merge/build_merged_model.py` then `merge/build_v02.py` to regenerate them. |
| `impact/` | Effect of the v0.2 edits on the design search |
| `*_results/`, `*.csv`, `*.out` | Processed outputs |
| `manuscript/` | Figure scripts, supplementary tables and dFBA trajectories. The manuscript text itself is not included. |
| `tools/` | Helper for the Carrillo et al. phenotype table |
| `refcheck/`, `manuscript/REFERENCE_AUDIT_2026-12-03.md` | Reference verification record |

## Reproducing

```
python -m venv .venv && . .venv/Scripts/activate      # Windows; use bin/activate elsewhere
pip install -r requirements.txt                        # cobra 0.30.0, GLPK via swiglpk
```

1. Obtain the third-party inputs listed in [DATA.md](DATA.md) and place them at the stated paths. They are not
   redistributed here. The iJDZ836 model itself (`iJDZ836.xml`) and the two core model variants are included.
2. Run scripts from the repository root, because paths are repo-relative.
3. Regenerate the figures from the repository root with `python manuscript/make_figures.py` (writes to
   `manuscript/figures/`). The manuscript source itself is not part of this repository.

## Notes

- GLPK is the only solver needed. Results were produced with Python 3.13 on Windows 11.
- CRE-1 is not in iJDZ836, so CCR is represented by an explicit parametric rule (α, τ), not a mechanistic model.
- The design-gene homokaryon calls for G6PDH and *fba-1* are inferred from listed strains in Ahn et al. (2026).
- The Carrillo et al. (2020) phenotypes cannot validate the designs: only 88 of 1,168 mutants are model genes and
  none of the design genes were assayed.
