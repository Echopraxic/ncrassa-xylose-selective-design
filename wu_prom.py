#!/usr/bin/env python3
"""
wu_prom.py -- PROM P(gene OFF | preferred sugar) exactly as the manuscript's Methods 2.4 define it
(replicate OFF if expression < 25th percentile of that gene's expression across ALL wild-type
samples), computed from Wu et al. 2020 Dataset S1, for the six CRE-1-linked genes and for the
whole dataset.  Compares with the values the v1 code hard-coded.
"""
import re
import numpy as np
import pandas as pd

CSV = "external_data/wu2020_csv/pnas.1915611117.sd01__Dataset_2_Normalized_counts.csv.csv"
HARDCODED = {"NCU00821": 0.00, "NCU01132": 1.00, "NCU05627": 1.00, "NCU08114": 1.00, "NCU02188": 1.00, "NCU00891": 0.67}
d = pd.read_csv(CSV, low_memory=False).set_index("GeneID")
ann = d["annotation"]
num = d.drop(columns=["annotation"]).apply(pd.to_numeric, errors="coerce")
wt_cols = [c for c in num.columns if not c.lower().startswith("d")]
suc = [c for c in num.columns if c.startswith("2% sucrose")]
print("WT sample columns:", len(wt_cols), "| sucrose replicates:", suc)
q25 = num[wt_cols].quantile(0.25, axis=1)
poff = (num[suc].lt(q25, axis=0)).mean(axis=1)
print(f"\nGenome-wide P(OFF | sucrose): mean {poff.mean():.3f}; genes with P(OFF)=1.0: {(poff==1).sum()} of {len(poff)}")
print("\ngene        manuscript/code   computed   sucrose_reps(<q25?)   q25")
for g, h in HARDCODED.items():
    print(f"{g}   {h:>8.2f}        {poff[g]:>6.2f}    {[round(v,1) for v in num.loc[g,suc]]}   {q25[g]:.1f}")
pd.DataFrame({"annotation": ann, "q25": q25, "P_OFF_sucrose": poff}).to_csv("wu_prom_P_OFF.csv")
