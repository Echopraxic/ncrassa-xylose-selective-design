import pandas as pd
def pairs(p):
    d = pd.read_csv(p); return {tuple(sorted([a.replace(".5", ""), b.replace(".5", "")])) for a, b in zip(d.gene1, d.gene2)}
S = {"stock (paper v2 screen)": pairs("enum_results/hits_pairs.csv"), "merged v0.1": pairs("impact/enum_v01/hits_pairs.csv"), "merged v0.2": pairs("impact/enum_v02/hits_pairs.csv")}
for k, v in S.items(): print(k, len(v))
a, b = S["merged v0.1"], S["merged v0.2"]
print("v0.1 only:", sorted(a - b)); print("v0.2 only:", sorted(b - a)); print("shared:", len(a & b))
for k in ("merged v0.1", "merged v0.2"):
    f = pd.read_csv(f"impact/enum_{'v01' if k.endswith('0.1') else 'v02'}/design_families.csv"); print(k, "families:\n", f.iloc[:, :6].to_string()[:1800])
