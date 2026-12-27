"""Item 3: curation worklist - heterokaryon-only genes the model calls dispensable only because an OR-partner isozyme exists."""
import logging, sys, cobra, pandas as pd, numpy as np
sys.path.insert(0, "."); sys.path.insert(0, "merge"); logging.disable(logging.CRITICAL)
import expr_gpr as eg
G = pd.read_csv("external_data/ahn2026_csv/Data_S1_-_Knockout_Recovery_G3-2026-407212__gene_master.csv", skiprows=2, low_memory=False).set_index("ncu_id")
m = cobra.io.read_sbml_model("merge/ncrassa_merged_v0.2_core.xml")
rows = []
for g in m.genes:
    if g.id not in G.index or G.loc[g.id, "ko_gene_status"] != "heterokaryon_only": continue
    for r in g.reactions:
        with m:
            g.knock_out(); dead = r.bounds == (0, 0)
        if dead: continue
        partners = sorted({x.id for x in r.genes if x.id != g.id})
        if not partners: continue
        rows.append(dict(gene=g.id, reaction=r.id, gpr=r.gene_reaction_rule[:90], expr_gene=round(eg.EXPR.get(g.id, np.nan), 0),
                         partners=";".join(partners), partner_expr=";".join(str(round(eg.EXPR.get(p, np.nan), 0)) for p in partners),
                         partner_ahn=";".join(str(G.loc[p, "ko_gene_status"]) if p in G.index else "no_record" for p in partners)))
d = pd.DataFrame(rows).drop_duplicates(["gene", "gpr"])
d["suggestion"] = np.where(d.partner_ahn.str.contains("heterokaryon_only"), "partner also heterokaryon-only: isozymes may be non-redundant (check complex/AND logic)",
                  np.where(d.expr_gene > 3 * pd.to_numeric(d.partner_expr.str.split(";").str[0], errors="coerce").fillna(0), "gene far more expressed than partner: partner likely minor", "review annotation of partners"))
d.to_csv("accuracy/or_isozyme_review.csv", index=False)
print(len(d), "gene-reaction pairs;", d.gene.nunique(), "genes"); print(d.suggestion.value_counts().to_string())
