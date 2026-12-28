"""Essentiality concordance of the ORIGINAL iJDZ836 with Ahn et al. (2026) knockout-recovery records.

Regenerates the figures quoted in the manuscript: sensitivity 0.294 and specificity 0.934
(n = 729 genes, 5% growth cut-off).

Method: standard FBA on the model as distributed (iJDZ836.xml, stock medium); a single-gene deletion
that leaves < 5% of wild-type growth is predicted essential. Reference: 'heterokaryon_only' = essential
in reality, 'homokaryon_available' = non-essential; genes with any other status are not scored.

Usage, from the repository root:
    python accuracy/ess_ijdz836.py [path/to/gene_master.csv]
The default path is the one listed in DATA.md. Writes accuracy/essentiality_ijdz836.csv.
"""
import logging, sys
import cobra
import pandas as pd
from cobra.flux_analysis import single_gene_deletion

logging.disable(logging.CRITICAL)
GM = (sys.argv[1] if len(sys.argv) > 1 else
      "external_data/ahn2026_csv/Data_S1_-_Knockout_Recovery_G3-2026-407212__gene_master.csv")
CUTOFF = 0.05

G = pd.read_csv(GM, skiprows=2, low_memory=False).set_index("ncu_id")
G = G[~G.index.duplicated()]

model = cobra.io.read_sbml_model("iJDZ836.xml")
wt = model.slim_optimize()
res = single_gene_deletion(model, processes=1)
res["gene"] = res["ids"].apply(lambda s: list(s)[0])
res["rel"] = res["growth"].fillna(0) / wt

rows = []
for g, rel in zip(res["gene"], res["rel"]):
    key = g.split(".")[0]                      # model ids carry a '.5' suffix
    if key not in G.index:
        continue
    status = G.loc[key, "ko_gene_status"]
    if status not in ("homokaryon_available", "heterokaryon_only"):
        continue
    rows.append((key, rel, status, status == "heterokaryon_only"))
d = pd.DataFrame(rows, columns=["gene", "rel", "ko_gene_status", "het"]).set_index("gene")
d["pred_essential"] = d["rel"] < CUTOFF

tp = int((d.pred_essential & d.het).sum());  fp = int((d.pred_essential & ~d.het).sum())
fn = int((~d.pred_essential & d.het).sum()); tn = int((~d.pred_essential & ~d.het).sum())
print(f"wild-type growth {wt:.4f} | model genes {len(model.genes)} | scored genes n = {len(d)}")
print(f"TP {tp}  FP {fp}  FN {fn}  TN {tn}")
print(f"sensitivity {tp/(tp+fn):.3f}  specificity {tn/(tn+fp):.3f}  (cut-off {CUTOFF:.0%} of wild type)")
d.to_csv("accuracy/essentiality_ijdz836.csv")
