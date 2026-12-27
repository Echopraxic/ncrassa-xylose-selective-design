import logging, sys, cobra, pandas as pd
from cobra.manipulation import knock_out_model_genes
sys.path.insert(0, "."); logging.disable(logging.CRITICAL)
import ncrassa_common as nc
from cobra.flux_analysis import flux_variability_analysis
d = pd.read_csv("accuracy/essentiality_minimal_sucrose.csv", index_col=0)
fn = d[(d.rel >= 0.99) & d.het]
m = cobra.io.read_sbml_model("merge/ncrassa_merged_v0.1_core.xml"); cd = nc.all_conditions()
with m:
    nc.set_minimal_base(m); r = nc.carbon_rates(m); nc.apply_carbon(m, cd["sugar:sucrose"][1], r["sugar:sucrose"])
    fva = flux_variability_analysis(m, fraction_of_optimum=0.0, processes=1)  # capability (any feasible flux)
    opt = m.slim_optimize()
    capable = set(fva.index[(fva.maximum.abs() > 1e-7) | (fva.minimum.abs() > 1e-7)])
rows = []
for g in fn.index:
    if g not in m.genes: continue
    gene = m.genes.get_by_id(g)
    with m:
        blocked = [x.id for x in gene.reactions]
        gene.knock_out()
        killed = [x.id for x in gene.reactions if x.bounds == (0, 0)]
    rows.append((g, len(gene.reactions), len(killed), sum(1 for x in killed if x in capable)))
x = pd.DataFrame(rows, columns=["gene", "n_rxn", "n_rxn_killed", "n_killed_capable"]).set_index("gene")
print("FN genes", len(x))
print("gene deletion kills no reaction (isozyme/OR redundancy):", int((x.n_rxn_killed == 0).sum()))
print("kills reactions but none can carry flux on this medium (not needed/blocked):", int(((x.n_rxn_killed > 0) & (x.n_killed_capable == 0)).sum()))
print("kills flux-capable reactions but growth unchanged (alternative route):", int((x.n_killed_capable > 0).sum()))
x.to_csv("accuracy/fn_classification.csv")
