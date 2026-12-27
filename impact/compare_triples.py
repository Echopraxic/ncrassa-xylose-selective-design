"""Compare the exact 3-gene searches: stock iJDZ836 (paper run) vs merged v0.2 (impact/triples_v02). Writes impact/triples_comparison.txt"""
import pandas as pd
def load(p):
    d = pd.read_csv(p); d = d[d.verified & d.minimal]
    return {tuple(sorted(g.replace(".5", "") for g in x.genes.split(";"))): (x.phenotype, x.size) for x in d.itertuples()}
A = load("triples_results/triples.csv"); B = load("impact/triples_v02/triples.csv")
three = lambda D: {k: v for k, v in D.items() if v[1] == 3}
a, b = three(A), three(B)
out = [f"stock: {len(a)} minimal triples | v0.2: {len(b)}", f"shared {len(set(a) & set(b))} | stock-only {len(set(a) - set(b))} | v0.2-only {len(set(b) - set(a))}"]
pd_ = lambda D: pd.Series([v[0] for v in D.values()]).value_counts().to_dict()
out += [f"phenotypes stock {pd_(a)}", f"phenotypes v0.2 {pd_(b)}", "v0.2-only triples:"] + [f"  {k} {b[k][0]}" for k in sorted(set(b) - set(a))]
out += ["stock-only triples (first 40):"] + [f"  {k} {a[k][0]}" for k in sorted(set(a) - set(b))[:40]]
open("impact/triples_comparison.txt", "w", encoding="utf-8").write("\n".join(out)); print("\n".join(out))
