import logging; logging.disable(logging.CRITICAL)
import pandas as pd, ncrassa_common as nc
m=nc.load_model(); nc.set_minimal_base(m); rates=nc.carbon_rates(m); conds=nc.all_conditions(); wt=nc.growth_all_conditions(m,rates)
sup=[c for c in conds if wt[c]>=0.01]
def prof(K):
    out={}
    for c in sup:
        with m:
            for g in K: m.genes.get_by_id(g).knock_out()
            nc.apply_carbon(m,conds[c][1],rates[c]); out[c]=m.slim_optimize(error_value=0)/wt[c]
    return out
designs={"PFK only":["NCU00629.5"],"G6PDH only (NCU09111.5)":["NCU09111.5"],
 "PFK + G6PDH(NCU09111.5)":["NCU00629.5","NCU09111.5"],"PFK + G6PDH(G2T-7)":["NCU00629.5","G2T-7"],
 "PFK + NCU03100.5":["NCU00629.5","NCU03100.5"],"aldolase + NCU00837.5":["NCU07807.5","NCU00837.5"]}
rows={k:prof(v) for k,v in designs.items()}
d=pd.DataFrame(rows).T
pd.set_option("display.width",250)
cls=lambda p:[c for c in sup if c.startswith(p)]
summ=pd.DataFrame({"xylose":d["target:xylose"],"sugars_max":d[cls("sugar:")].max(axis=1),"sugars_mean":d[cls("sugar:")].mean(axis=1),
 "aa_mean":d[cls("aa:")].mean(axis=1),"organic_mean":d[cls("organic:")].mean(axis=1)}).round(3)
print(summ.to_string())
print("\nPer-sugar, PFK+G6PDH(NCU09111.5):"); print(d.loc["PFK + G6PDH(NCU09111.5)",cls("sugar:")].round(3).to_string())
print("\nUptake sweep, PFK+NCU09111.5  (xylose rel | glucose rel):")
K=["NCU00629.5","NCU09111.5"]; X=nc.TARGET["xylose"]; G=nc.SUGARS["beta-glucose"]
for u in [2,5,10,20,50,100,200]:
    r=[]
    for rid in (X,G):
        with m:
            nc.apply_carbon(m,rid,u); w=m.slim_optimize(error_value=0)
        with m:
            for g in K: m.genes.get_by_id(g).knock_out()
            nc.apply_carbon(m,rid,u); k=m.slim_optimize(error_value=0)
        r.append(k/w if w else 0)
    print(f"  {u:>4}: xylose {r[0]:.3f} | glucose {r[1]:.3f}")
# mixed glucose+xylose (10 xylose + 10 glucose): can the strain grow ON glucose in the mix? growth vs xylose alone
with m:
    for g in K: m.genes.get_by_id(g).knock_out()
    nc.apply_carbon(m,X,10); gx=m.slim_optimize(error_value=0)
    nc.apply_carbon(m,G,10); gm=m.slim_optimize(error_value=0)
print(f"\nKO strain: xylose alone {gx:.3f} | xylose + glucose (10+10) {gm:.3f}  -> glucose adds {gm-gx:+.3f}")
