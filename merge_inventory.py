#!/usr/bin/env python3
"""
merge_inventory.py -- first reconciliation pass for the consensus-model project.
(1) Map every iJDZ836 gene to the current N. crassa OR74A gene IDs (FungiDB release 71 alias table).
(2) Compare Li et al. 2026 Table S2 (sugar-pathway gene/reaction assignments) with iJDZ836 content.
"""
import csv, re, logging
import pandas as pd
import ncrassa_common as nc

AL = "external_data/fungidb71/FungiDB-71_NcrassaOR74A_GeneAliases.txt"
LI = "external_data/li2026_csv/mmc4__Table_1.csv"
logging.disable(logging.CRITICAL)

# ---- (1) ID reconciliation
cur, alias2cur = set(), {}
for line in open(AL, encoding="utf-8"):
    f = line.rstrip("\n").split("\t")
    if not f or not f[0].startswith("NCU"):
        continue
    cur.add(f[0])
    for a in f:
        alias2cur.setdefault(a.split(".")[0], set()).add(f[0])
m = nc.load_model()
rows = []
for g in m.genes:
    base = g.id.replace(".5", "")
    if base in cur:
        status = "current"
    elif base in alias2cur:
        status = "renamed/merged -> " + ",".join(sorted(alias2cur[base]))
    elif base.startswith("NCU_16"):
        status = "mitochondrial-encoded id (not in nuclear annotation)"
    elif not base.startswith("NCU"):
        status = "non-NCU model id (BioCyc)"
    else:
        status = "not found in release 71"
    rows.append((g.id, base, status, len(g.reactions)))
D = pd.DataFrame(rows, columns=["model_gene", "base", "status", "n_reactions"])
D.to_csv("model_gene_id_map.csv", index=False)
print("iJDZ836 genes:", len(D))
print(D.status.str.split(" ->").str[0].value_counts().to_string())
print("\nrenamed / merged / unresolved examples:")
print(D[~D.status.eq("current")].sort_values("n_reactions", ascending=False).head(14).to_string(index=False))

# ---- (2) Li Table S2
rows = list(csv.reader(open(LI, encoding="utf-8")))
hdr_i = next(i for i, r in enumerate(rows) if r and r[0].strip() == "Pathways")
hdr = [h.strip() for h in rows[hdr_i]]
print("\nLi Table S2 columns:", hdr)
_seen = {}
for _i, _h in enumerate(hdr):          # two columns are both called 'Current gene name' (A. niger, N. crassa)
    _seen[_h] = _seen.get(_h, 0) + 1
    if _seen[_h] > 1:
        hdr[_i] = f"{_h} [{_seen[_h]}]"
L = pd.DataFrame([r + [""] * (len(hdr) - len(r)) for r in rows[hdr_i + 1:] if any(c.strip() for c in r)], columns=hdr)
print("rows:", len(L))
pcol = "Pathways"; L[pcol] = L[pcol].replace("", pd.NA).ffill()
gcol = "N. crassa"                  # column holding N. crassa gene ids (one or several per row)
L["ncu"] = L[gcol].astype(str).str.findall(r"NCU\d{5}")
L = L.explode("ncu").reset_index(drop=True)
print("rows with an NCU id:", int(L.ncu.notna().sum()), "| unique genes:", L.ncu.nunique())
modelset = {x.replace(".5", "") for x in (g.id for g in m.genes)}
L["in_ijdz836"] = L.ncu.isin(modelset)
summ = L.groupby(pcol).agg(rows=("ncu", "size"), genes=("ncu", "nunique"), in_model=("in_ijdz836", "sum")).sort_values("rows", ascending=False)
print("\nPathway content vs iJDZ836 (rows with gene; genes already in the model):")
print(summ.to_string())
L.to_csv("li_table_s2_parsed.csv", index=False)
