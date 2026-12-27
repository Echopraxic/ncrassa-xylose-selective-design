import logging; logging.disable(logging.CRITICAL)
import collections, pandas as pd, ncrassa_common as nc
m=nc.load_model()
d=pd.read_csv("triples_results/triples.csv"); d=d[d.verified&d.minimal]
OXPPP={"G2T-7","G2T-8","NCU09111.5","NCU07483.5","NCU00837.5","NCU03100.5"}
cnt=collections.Counter(g for s in d.genes for g in s.split(";") if g not in OXPPP)
print("partner genes across 108 minimal triples (count):")
for g,c in cnt.most_common():
    gene=m.genes.get_by_id(g); rx=list(gene.reactions)
    print(f"  {g:11s} x{c:3d} | {len(rx)} rxn | "+" ; ".join(f"{r.id[:46]} [{(r.subsystem or '')[:26]}]" for r in rx[:2]))
print("\ntriples with an oxPPP gene:",sum(any(g in OXPPP for g in s.split(';')) for s in d.genes),"of",len(d))
print("\nPhenotype counts:",d.phenotype.value_counts().to_dict())
