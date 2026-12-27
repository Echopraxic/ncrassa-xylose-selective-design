#!/usr/bin/env python3
"""
completeness_certificate.py -- certificate that the glucose-only reduction used by
triples_search.py loses no minimal all-sugar design of size <= 3.

WHY THIS IS NEEDED
------------------
triples_search.py branches on SEARCH = ["sugar:beta-glucose"] only. In _dfs, when
glucose is blocked the node is recorded (if xylose survives) and the function
RETURNS, so the other six sugars never drive branching and the node is never
extended. The reduction is therefore sound only under the premise:

    every gene set that blocks beta-glucose while retaining xylose
    also blocks all seven sugars.

If that premise holds for all sets of size 1 and 2, then no minimal all-sugar
design of size <= 3 can be lost. Proof: early termination happens only at a node
whose blocked set stops glucose. If every such node also stops all seven sugars,
that node is itself a valid design, so every superset of it is non-minimal and is
correctly excluded. A 3-gene design can only be discarded through a size-1 or
size-2 prefix, and those are exactly the sets enumerated here.

WHAT IS COUNTED
---------------
A "witness" is a gene set with
    xylose >= XYL_MIN,  beta-glucose <= SUGAR_MAX,  max(other six sugars) > SUGAR_MAX.
Zero witnesses => the certificate holds. Any witness must be extended by a third
gene exhaustively, and the exactness claim needs rewording.

Criterion and media are identical to enum_cutsets.py / triples_search.py.
Output: certificate_results/
  certificate.json   the counts and the verdict
  witnesses.csv      any offending sets (empty if the certificate holds)
"""
import itertools
import json
import logging
import multiprocessing as mp
import os
import time

import pandas as pd

import ncrassa_common as nc

SUGAR_MAX, XYL_MIN = 0.05, 0.5
GLC = "sugar:beta-glucose"                 # the sugar triples_search.py branches on
SUG = ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose", "sugar:galactose",
       "sugar:sucrose", "sugar:maltose", "sugar:lactose"]
OTHER = [s for s in SUG if s != GLC]
_W = {}


def _init():
    logging.disable(logging.CRITICAL)
    m = nc.load_model()
    nc.set_minimal_base(m)
    _W.update(model=m, rates=nc.carbon_rates(m), conds=nc.all_conditions())
    _W["wt"] = nc.growth_all_conditions(m, _W["rates"])


def _grow(m, c):
    with m:
        nc.apply_carbon(m, _W["conds"][c][1], _W["rates"][c])
        return m.slim_optimize(error_value=0.0) / _W["wt"][c]


def _classify(blocked):
    """Return (verdict, xylose, glucose, worst_other).

    verdict: 'xyl_dead'   xylose lost -- irrelevant (pruned soundly by monotonicity)
             'glc_grows'  glucose still grows -- node keeps branching, no gap
             'all_sugars' glucose blocked and all six others blocked -- a valid design
             'WITNESS'    glucose blocked, xylose kept, another sugar still grows
    """
    m = _W["model"]
    with m:
        for rid in blocked:
            m.reactions.get_by_id(rid).bounds = (0.0, 0.0)
        x = _grow(m, "target:xylose")
        if x < XYL_MIN:
            return ("xyl_dead", x, None, None)
        g = _grow(m, GLC)
        if g > SUGAR_MAX:
            return ("glc_grows", x, g, None)
        worst = 0.0
        for c in OTHER:
            worst = max(worst, _grow(m, c))
        return (("WITNESS" if worst > SUGAR_MAX else "all_sugars"), x, g, worst)


def main(out="certificate_results", workers=None):
    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    os.makedirs(out, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.FileHandler(os.path.join(out, "run.log"), mode="w"),
                                  logging.StreamHandler()])
    logging.getLogger("cobra").setLevel(logging.ERROR)
    t0 = time.time()
    model = nc.load_model()
    nc.validate_media(model)
    nc.set_minimal_base(model)
    genes = [g for g in model.genes if not g.id.lower().startswith("s0")]
    gobj = {g.id: g for g in genes}
    logging.info("genes: %d", len(genes))

    # ---- size 1 -------------------------------------------------------------
    single = {g.id: nc.blocked_reactions(model, [g]) for g in genes}
    uniq1 = sorted({v for v in single.values()}, key=lambda s: (len(s), sorted(s)))
    logging.info("unique single-deletion blocked sets: %d", len(uniq1))
    with mp.Pool(workers, initializer=_init) as P:
        res1 = P.map(_classify, uniq1, chunksize=8)
    cls1 = dict(zip(uniq1, res1))

    # the viable pool triples_search.py would branch from
    viable = [g.id for g in genes if cls1[single[g.id]][0] != "xyl_dead"]
    logging.info("xylose-viable single deletions: %d / %d", len(viable), len(genes))

    # ---- size 2 -------------------------------------------------------------
    pairs = list(itertools.combinations(viable, 2))
    logging.info("pairs: %d -> blocked sets ...", len(pairs))
    pset = {ab: nc.blocked_reactions(model, [gobj[ab[0]], gobj[ab[1]]]) for ab in pairs}
    uniq2 = sorted({v for v in pset.values()}, key=lambda s: (len(s), sorted(s)))
    logging.info("unique pair blocked sets: %d (%.1fx dedupe) [%.1f min]",
                 len(uniq2), len(pairs) / max(1, len(uniq2)), (time.time() - t0) / 60)
    with mp.Pool(workers, initializer=_init) as P:
        res2 = P.map(_classify, uniq2, chunksize=32)
    cls2 = dict(zip(uniq2, res2))
    logging.info("pair sets classified [%.1f min]", (time.time() - t0) / 60)

    # ---- collect ------------------------------------------------------------
    rows, counts = [], {}
    for size, uniq, cls, owner in ((1, uniq1, cls1, single), (2, uniq2, cls2, pset)):
        members = {}
        for k, v in owner.items():
            members.setdefault(v, []).append(k)
        for u in uniq:
            v, x, g, w = cls[u]
            counts[f"size{size}_{v}"] = counts.get(f"size{size}_{v}", 0) + 1
            if v == "WITNESS":
                for mem in members[u]:
                    rows.append({"size": size,
                                 "genes": ";".join(mem) if isinstance(mem, tuple) else mem,
                                 "xylose_rel": x, "beta_glucose_rel": g,
                                 "worst_other_sugar_rel": w, "n_blocked": len(u)})
    W = pd.DataFrame(rows)
    W.to_csv(os.path.join(out, "witnesses.csv"), index=False)

    n_wit = int(counts.get("size1_WITNESS", 0) + counts.get("size2_WITNESS", 0))
    cert = {
        "criterion": {"xylose_min_rel": XYL_MIN, "sugar_max_rel": SUGAR_MAX,
                      "branch_sugar": GLC, "other_sugars": OTHER},
        "n_genes": len(genes), "n_xylose_viable_singles": len(viable),
        "n_pairs": len(pairs),
        "n_unique_blocked_sets_size1": len(uniq1),
        "n_unique_blocked_sets_size2": len(uniq2),
        "counts": counts,
        "n_witness_unique_sets": n_wit,
        "n_witness_gene_sets": int(len(W)),
        "certificate_holds": n_wit == 0,
        "claim": ("every gene set of size <= 2 that blocks beta-glucose while retaining xylose "
                  "also blocks all seven sugars; therefore the glucose-only reduction in "
                  "triples_search.py loses no minimal all-sugar design of size <= 3"),
        "runtime_min": round((time.time() - t0) / 60, 2),
    }
    with open(os.path.join(out, "certificate.json"), "w") as f:
        json.dump(cert, f, indent=2)
    logging.info("counts: %s", counts)
    logging.info("WITNESSES: %d unique sets, %d gene sets", n_wit, len(W))
    logging.info("CERTIFICATE HOLDS: %s", n_wit == 0)
    logging.info("DONE %.1f min", (time.time() - t0) / 60)


if __name__ == "__main__":
    mp.freeze_support()
    main()
