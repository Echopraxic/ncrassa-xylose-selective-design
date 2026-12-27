# Licensing

This repository uses three licences, depending on the kind of file. Nothing here grants commercial rights.

| What | Licence | Where |
|---|---|---|
| **Code**: Python scripts, `requirements.txt` | [PolyForm Noncommercial License 1.0.0](LICENSE) | all `*.py` files |
| **Data, results and documentation**: CSV tables, result logs (`*.out`, `*.log`), supplementary tables, trajectories, Markdown files | [CC BY-NC 4.0](LICENSE-DATA) | everything else except the model files below |
| **Model files**: `iJDZ836.xml`, `merge/ncrassa_merged_v0.1_core.xml`, `merge/ncrassa_merged_v0.2_core.xml` | CC0 1.0 (public-domain dedication), as carried in the SBML | the three files named |

## In plain terms

You may use, copy, modify and redistribute the code and the data for non-commercial purposes, including
academic research and teaching, provided you keep the licence text and attribute the work (CC BY-NC) or keep the
`Required Notice` line (PolyForm). You may not use them commercially. Commercial licensing is reserved to the
copyright holder: ask through this repository's issue tracker.

"Non-commercial" has the meaning given in each licence's own text. The PolyForm licence names educational
institutions and public research organisations as permitted users. This summary is not legal advice and does not
replace the licence texts.

## Model files and upstream material

- `iJDZ836.xml` is the Dreyfuss et al. (2013) model as distributed by BioModels (MODEL1212060001). BioModels
  dedicates its models to the public domain (CC0 1.0), and the file carries that notice.
- The two `merge/` models are modified versions of it and keep the same CC0 notice. Their v0.2 biomass cofactor
  coefficients use *E. coli* iJO1366 values as a proxy (Orth et al., 2011); the edit log in `merge/` records this.
- Please cite Dreyfuss et al. (2013) when you use any of these models.

## Third-party inputs

Data from Ahn et al. (2026), Wu et al. (2020), Li et al. (2026), Carrillo et al. (2020) and FungiDB are **not**
redistributed here. They keep their publishers' terms; see [DATA.md](DATA.md) for sources and the paths the
scripts expect.

Required Notice: Copyright (c) 2026 Michael Mckenna
