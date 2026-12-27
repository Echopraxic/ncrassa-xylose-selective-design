#!/usr/bin/env python3
"""
cre1_s5_check.py -- check the manuscript's CRE-1 target assumptions against Wu et al. 2020 Dataset S5
(CRE-1 DAP-seq peaks + Delta-cre-1 microarray fold changes) and ask which model/design genes CRE-1 binds.
"""
import logging
import pandas as pd
import ncrassa_common as nc

CSV = "external_data/wu2020_s5_csv/pnas.1915611117.sd05__CRE-1.csv"
d = pd.read_csv(CSV, skiprows=1, low_memory=False)
d = d.rename(columns=lambda c: str(c).strip())
print("columns:", list(d.columns))
d = d[d["Gene_ID"].astype(str).str.match(r"^NCU\d+")].copy()
for c in ["negLog_10_qVal", "Fold_Enrich", "Distance_to_ATG"]:
    d[c] = pd.to_numeric(d[c], errors="coerce")
mcols = [c for c in d.columns if "fold change" in c.lower()]
print("microarray columns:", mcols)
for c in mcols:
    d[c] = pd.to_numeric(d[c], errors="coerce")
print(f"\npeak rows: {len(d)} | unique bound genes: {d.Gene_ID.nunique()}  (paper: 329 sites in 318 promoters)")
print("distance to ATG: median %.0f, 90th pct %.0f, max %.0f" % (d.Distance_to_ATG.median(), d.Distance_to_ATG.quantile(.9), d.Distance_to_ATG.max()))
best = d.sort_values("Fold_Enrich", ascending=False).drop_duplicates("Gene_ID").set_index("Gene_ID")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 38)

Q = {"NCU00821": "'xylose transporter' (manuscript, CCR-repressed)", "NCU01132": "xat-1 (manuscript)", "NCU05627": "xyt-1 (manuscript) / ght-1 (Wu)",
     "NCU08114": "cdt-2 (manuscript)", "NCU02188": "lat-1 (manuscript)", "NCU00891": "xdh-1 (manuscript: no peak)", "NCU04527": "manuscript xylose transporter",
     "NCU04537": "monosaccharide transporter (Wu text)", "NCU10021": "hgt-1 glucose", "NCU04963": "glt-1 glucose", "NCU05897": "sut-28",
     "NCU00801": "cdt-1", "NCU05853": "cbt-1", "NCU06971": "xlr-1", "NCU08136": "cre-1", "NCU05414": "ara-1", "NCU07846": "clr-1?",
     "NCU08384": "xylose reductase xr", "NCU11353": "xylulokinase xyk-1", "NCU00629": "PFK", "NCU09111": "G6PDH", "NCU07807": "fba-1", "NCU04401": "fba-2",
     "NCU02542": "hexokinase emp-1", "NCU04728": "hexokinase-1", "NCU06996": "hexokinase-2", "NCU00575": "glucokinase gki-2", "NCU02702": "glucokinase"}
rows = []
for g, role in Q.items():
    if g in best.index:
        r = best.loc[g]
        rows.append({"gene": g, "role": role, "CRE1_peak": "BOUND", "fold_enrich": round(r.Fold_Enrich, 1), "-log10q": round(r.negLog_10_qVal, 1),
                     "dist_ATG": int(r.Distance_to_ATG), **{c[:26]: r[c] for c in mcols}})
    else:
        rows.append({"gene": g, "role": role, "CRE1_peak": "no peak"})
print("\n" + pd.DataFrame(rows).to_string(index=False))

logging.disable(logging.CRITICAL)
m = nc.load_model()
model_ids = {g.id.replace(".5", "") for g in m.genes}
bound = set(d.Gene_ID)
ov = sorted(bound & model_ids)
print(f"\nCRE-1-bound genes in iJDZ836 (837 genes): {len(ov)}")
ann = dict(zip(d.Gene_ID, d["Broad v12 annotation"]))
for g in ov:
    gene = m.genes.get_by_id(g + ".5")
    rx = [r.id for r in gene.reactions][:2]
    print(f"  {g}  {str(ann.get(g))[:40]:40s} {rx}")
pd.DataFrame(rows).to_csv("cre1_s5_check.csv", index=False)
