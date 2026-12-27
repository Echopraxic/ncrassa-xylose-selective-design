"""MEMOTE-style basic checks (memote itself is not installed): size, element-balance, GPR coverage, blocked reactions. Writes merge/quality_checks.csv"""
import logging, sys, cobra, pandas as pd
from cobra.flux_analysis import find_blocked_reactions
logging.disable(logging.CRITICAL)
def stats(path):
    m = cobra.io.read_sbml_model(path)
    imb = chk = nogpr = 0
    for r in m.reactions:
        if r.boundary or len(r.metabolites) < 2: continue
        if not r.gene_reaction_rule: nogpr += 1
        if any(not x.formula for x in r.metabolites): continue
        chk += 1
        if {k: v for k, v in r.check_mass_balance().items() if k != "charge"}: imb += 1
    bl = len(find_blocked_reactions(m, open_exchanges=True, processes=1))
    return dict(reactions=len(m.reactions), metabolites=len(m.metabolites), genes=len(m.genes), balance_checkable=chk, element_imbalanced=imb, no_gpr_nonboundary=nogpr, blocked_open_exchanges=bl)
if __name__ == "__main__":
    rows = {n: stats(p) for n, p in [("original", "iJDZ836.xml"), ("core", "merge/ncrassa_merged_v0.1_core.xml"), ("full", "merge/ncrassa_merged_v0.1_full.xml")]}
    df = pd.DataFrame(rows); print(df.to_string()); df.to_csv("merge/quality_checks.csv")
