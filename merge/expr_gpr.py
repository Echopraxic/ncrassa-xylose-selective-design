"""E15: drop silent isozyme branches from top-level OR GPRs (a-priori rule, not tuned on Ahn data):
a branch is silent when its expression (min over its genes of the highest mean count among Wu 2020 sucrose/xylose/glycerol) is < MINC counts
AND < FRAC of the strongest branch.  Never removes every branch."""
import ast, pandas as pd, numpy as np
MINC, FRAC = 20.0, 0.05
_w = pd.read_csv("external_data/wu2020_csv/pnas.1915611117.sd01__Dataset_2_Normalized_counts.csv.csv", low_memory=False).set_index("GeneID").drop(columns=["annotation"]).apply(pd.to_numeric, errors="coerce")
_cols = [[c for c in _w.columns if c.lower().startswith(p)] for p in ("2% sucrose", "2mm xylose", "2mm glycerol")]
EXPR = pd.concat([_w[c].mean(axis=1) for c in _cols], axis=1).max(axis=1)
def _genes(node): return [n.id for n in ast.walk(node) if isinstance(n, ast.Name)]
def _txt(node):
    if isinstance(node, ast.Name): return node.id
    op = " and " if isinstance(node.op, ast.And) else " or "
    return "(" + op.join(_txt(v) for v in node.values) + ")"
def filter_gpr(rule):
    if not rule or " or " not in rule: return rule, []
    body = ast.parse(rule.replace(" and ", " and ").replace(" or ", " or "), mode="eval").body
    if not (isinstance(body, ast.BoolOp) and isinstance(body.op, ast.Or)): return rule, []
    br = []
    for v in body.values:
        gs = _genes(v); e = min((EXPR.get(g, np.nan) for g in gs), default=np.nan)
        br.append((v, e))
    known = [e for _, e in br if not np.isnan(e)]
    if not known: return rule, []
    top = max(known); keep, drop = [], []
    for v, e in br:
        (drop if (not np.isnan(e) and e < MINC and e < FRAC * top) else keep).append(v)
    if not drop or not keep: return rule, []
    new = " or ".join(_txt(v) if isinstance(v, ast.Name) else _txt(v) for v in keep)
    return new, sorted({g for v in drop for g in _genes(v)})
def apply(m, log=None):
    n = 0
    for r in m.reactions:
        new, dropped = filter_gpr(r.gene_reaction_rule)
        if dropped:
            old = r.gene_reaction_rule; r.gene_reaction_rule = new; n += 1
            r.annotation.update({"curation_tier": "C", "edit": "E15", "dropped_silent_isozymes": ",".join(dropped)})
            if log: log("E15", "C", "drop silent isozyme(s)", r.id, old, new, f"silent in Wu 2020 sucrose/xylose/glycerol (<{MINC:g} counts and <{FRAC:.0%} of strongest isozyme): {','.join(dropped)}", "Wu 2020 Dataset S1; a-priori rule")
    return n
if __name__ == "__main__":
    import cobra, logging, sys
    logging.disable(logging.CRITICAL); sys.path.insert(0, "accuracy")
    import eval_model as ev
    m = cobra.io.read_sbml_model("merge/ncrassa_merged_v0.2_core.xml")
    print("reactions edited:", apply(m))
    s, w = ev.essentiality(m); A, B = ev.split_genes(s.index)
    print("all  ", ev.score(s)); print("halfA", ev.score(s, A)); print("halfB", ev.score(s, B))
