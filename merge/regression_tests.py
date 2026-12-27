#!/usr/bin/env python3
"""regression_tests.py -- compare the original iJDZ836 with the merged CORE and FULL variants.
Checks: (1) growth on every carbon-normalised condition, (2) single-gene essentiality on the stock medium versus knockout-recovery
records (Ahn 2026), (3) the two designs, (4) the galactose Leloir-block rescue.  Writes merge/regression_report.txt."""
import logging, sys
import numpy as np, pandas as pd
import cobra
from cobra.flux_analysis import single_gene_deletion
sys.path.insert(0, ".")
import ncrassa_common as nc
logging.disable(logging.CRITICAL)
OUT = []
def say(s=""):
    print(s); OUT.append(s)

G = pd.read_csv("external_data/ahn2026_csv/Data_S1_-_Knockout_Recovery_G3-2026-407212__gene_master.csv", skiprows=2, low_memory=False).set_index("ncu_id")

def load(name):
    if name == "original":
        m = cobra.io.read_sbml_model("iJDZ836.xml"); suffix = ".5"
    else:
        m = cobra.io.read_sbml_model(f"merge/ncrassa_merged_v0.1_{name}.xml"); suffix = ""
    return m, suffix

def gid(m, base, suffix):
    for c in (base + suffix, base, base + ".5"):
        if c in m.genes: return c
    return None

models = {n: load(n) for n in ("original", "core", "full")}
say("=== 1. Growth (h-1) on carbon-normalised single-carbon conditions: WT, original vs merged ===")
rows = {}
for n, (m, sfx) in models.items():
    with m:
        nc.set_minimal_base(m); r = nc.carbon_rates(m); wt = nc.growth_all_conditions(m, r)
    rows[n] = wt
D = pd.DataFrame(rows); sup = D[D.original >= 0.01]
say(f"conditions supporting growth: original {len(sup)}; core {(D.core>=0.01).sum()}; full {(D.full>=0.01).sum()}")
chg = D[(D.core - D.original).abs() > 1e-6]
say("conditions whose WT growth differs from original in CORE: " + (", ".join(chg.index) if len(chg) else "none"))
chg = D[(D.full - D.original).abs() > 1e-6]
say("conditions whose WT growth differs from original in FULL: " + (", ".join(chg.index) if len(chg) else "none"))

say("\n=== 2. Single-gene essentiality on the stock medium (growth < 5% of WT = essential) vs knockout recovery (Ahn 2026) ===")
ess = {}
for n, (m, sfx) in models.items():
    wt = m.slim_optimize()
    res = single_gene_deletion(m, processes=1)
    res["gene"] = res["ids"].apply(lambda s: list(s)[0]); res["rel"] = res["growth"].fillna(0) / wt
    ess[n] = res.set_index("gene")["rel"]
    say(f"{n}: WT {wt:.4f} h-1 | essential genes {(ess[n] < 0.05).sum()} of {len(ess[n])}")
def concord(n, suffix):
    s = ess[n]; tp = fp = fn = tn = 0
    for g, rel in s.items():
        b = g[:-2] if g.endswith(".5") else g
        if b not in G.index: continue
        st = G.loc[b, "ko_gene_status"]
        if st not in ("homokaryon_available", "heterokaryon_only"): continue
        pe, oe = rel < 0.05, st == "heterokaryon_only"
        tp += pe and oe; fp += pe and not oe; fn += (not pe) and oe; tn += (not pe) and not oe
    return tp, fp, fn, tn
for n in models:
    tp, fp, fn, tn = concord(n, "")
    say(f"  {n:9s} vs recovery: TP {tp} FP {fp} FN {fn} TN {tn} | sensitivity {tp/max(tp+fn,1):.3f} specificity {tn/max(tn+fp,1):.3f} (n={tp+fp+fn+tn})")
def base(g): return g[:-2] if g.endswith(".5") else g
a = ess["original"].rename(index=base); b = ess["core"].rename(index=base); c = ess["full"].rename(index=base)
for lab, x in (("CORE", b), ("FULL", c)):
    j = pd.concat([a, x], axis=1, keys=["orig", "new"]).dropna()
    diff = j[((j.orig < 0.05) != (j.new < 0.05))]
    say(f"{lab}: genes whose essential/non-essential call changed vs original: {len(diff)}  {list(diff.index)[:12]}")

say("\n=== 3. Designs (relative growth on xylose / worst sugar / mean amino acid / mean organic) ===")
def design(m, sfx, genes):
    with m:
        nc.set_minimal_base(m); r = nc.carbon_rates(m); cd = nc.all_conditions(); wt = nc.growth_all_conditions(m, r)
        ids = [gid(m, g, sfx) for g in genes]
        if None in ids: return None
        def g_(c):
            with m:
                for i in ids: m.genes.get_by_id(i).knock_out()
                nc.apply_carbon(m, cd[c][1], r[c]); return m.slim_optimize(error_value=0) / wt[c]
        sug = [c for c in cd if c.startswith("sugar:") and wt[c] > 0.01]; aa = [c for c in cd if c.startswith("aa:") and wt[c] > 0.01]
        org = [c for c in cd if c.startswith("organic:") and wt[c] > 0.01]
        return (g_("target:xylose"), max(g_(c) for c in sug), np.mean([g_(c) for c in aa]), np.mean([g_(c) for c in org]))
for lab, genes in (("D1  PFK + G6PDH", ["NCU00629", "NCU09111"]), ("D2  fba-1 + G6PDH", ["NCU07807", "NCU09111"]), ("D2' fba-1 + fba-2 + G6PDH", ["NCU07807", "NCU04401", "NCU09111"])):
    say(lab)
    for n, (m, sfx) in models.items():
        r = design(m, sfx, genes)
        say(f"   {n:9s} " + ("gene absent" if r is None else "xylose %.3f | worst sugar %.3f | aa %.3f | organic %.3f" % r))

say("\n=== 4. Galactose: Leloir block (gpu-1 NCU04460) relative to WT galactose growth ===")
for n, (m, sfx) in models.items():
    with m:
        nc.set_minimal_base(m); r = nc.carbon_rates(m); cd = nc.all_conditions()
        nc.apply_carbon(m, cd["sugar:galactose"][1], r["sugar:galactose"]); w = m.slim_optimize()
        m.genes.get_by_id(gid(m, "NCU04460", sfx)).knock_out(); say(f"   {n:9s} {m.slim_optimize(error_value=0)/w:.3f}")
open("merge/regression_report.txt", "w", encoding="utf-8").write("\n".join(OUT))
