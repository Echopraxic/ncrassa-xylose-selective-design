#!/usr/bin/env python3
"""
screen_v2.py -- degeneracy-aware, carbon-normalized double-knockout screen.

Differences from v1 (knockout_screener.py):
  1. Pairs are grouped by the exact SET OF REACTIONS the knockout disables
     (GPR-aware).  FBA is solved once per unique set, so GPR-equivalent
     genes (e.g. the 8 AND-linked cytochrome c oxidase subunits) are
     recognised as one class instead of 8 spurious "independent" hits.
  2. Media are explicit exchange lists, each carbon source tested ALONE at
     an identical total carbon flux (ncrassa_common.py).
  3. A differential selectivity metric is reported next to the v1 metrics.
  4. Non-essentiality is determined on xylose medium inside this script
     (no dependency on analysis_results/).

Usage:  python screen_v2.py [--out screen_v2_results] [--workers 8]
"""
import argparse
import itertools
import logging
import multiprocessing as mp
import os
import time

import numpy as np
import pandas as pd

import ncrassa_common as nc

XYL_VIABLE = 0.05      # min fraction of WT xylose growth (same as v1)
WT_MIN = 0.01          # a condition is "supporting" only if WT grows >= this

_W = {}                # per-worker globals


def _init_worker():
    logging.disable(logging.CRITICAL)
    m = nc.load_model()
    nc.set_minimal_base(m)
    _W["model"] = m
    _W["rates"] = nc.carbon_rates(m)
    _W["conds"] = nc.all_conditions()


def _solve_set(blocked):
    """Growth on every condition with `blocked` reactions disabled."""
    m = _W["model"]
    out = {}
    with m:
        for rid in blocked:
            r = m.reactions.get_by_id(rid)
            r.bounds = (0.0, 0.0)
        for lab, (_, rid) in _W["conds"].items():
            with m:
                nc.apply_carbon(m, rid, _W["rates"][lab])
                out[lab] = m.slim_optimize(error_value=0.0)
    return out


def build_pool(model):
    """All genes of transport reactions + central-carbon-subsystem reactions."""
    pool, why = set(), {}
    for rxn in model.reactions:
        if rxn.id in {e.id for e in model.exchanges} or not rxn.genes:
            continue
        is_transport = len({m.compartment for m in rxn.metabolites}) > 1
        sub = (rxn.subsystem or "").lower()
        is_central = any(k in sub for k in nc.CENTRAL_CARBON_SUBSYSTEMS)
        if is_transport or is_central:
            for g in rxn.genes:
                pool.add(g.id)
                why.setdefault(g.id, set()).add("transport" if is_transport else "central")
                if is_transport and is_central:
                    why[g.id].add("central")
    return sorted(pool), why


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="screen_v2_results")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--max-genes", type=int, default=0, help="debug: truncate pool")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.FileHandler(os.path.join(args.out, "run.log"), mode="w"),
                                  logging.StreamHandler()])
    logging.getLogger("cobra").setLevel(logging.ERROR)
    t0 = time.time()

    model = nc.load_model()
    nc.validate_media(model)
    nc.set_minimal_base(model)
    rates = nc.carbon_rates(model)
    conds = nc.all_conditions()
    gated = [rid for _, rid in conds.values() if model.reactions.get_by_id(rid).genes]
    assert not gated, f"Medium exchanges are gene-controlled (knockouts could be overridden): {gated}"

    # ---- WT baseline & supporting conditions ----------------------------
    wt = nc.growth_all_conditions(model, rates)
    supporting = [c for c in conds if wt[c] >= WT_MIN]
    dropped = [c for c in conds if wt[c] < WT_MIN]
    logging.info("WT xylose growth = %.4f", wt["target:xylose"])
    logging.info("Supporting conditions: %d / %d.  Non-supporting (excluded): %s",
                 len(supporting), len(conds), dropped)
    assert abs(wt["target:xylose"] - 0.854) < 0.01, "WT xylose baseline moved"
    pd.DataFrame({"condition": list(conds), "class": [conds[c][0] for c in conds],
                  "exchange": [conds[c][1] for c in conds],
                  "uptake_rate": [rates[c] for c in conds],
                  "wt_growth": [wt[c] for c in conds],
                  "supporting": [wt[c] >= WT_MIN for c in conds]}
                 ).to_csv(os.path.join(args.out, "wt_baseline.csv"), index=False)

    # ---- gene pool & single knockouts ----------------------------------
    pool, why = build_pool(model)
    if args.max_genes:
        pool = pool[:args.max_genes]
    logging.info("Candidate gene pool: %d genes", len(pool))

    single_blocked = {g: nc.blocked_reactions(model, [model.genes.get_by_id(g)]) for g in pool}

    # gene equivalence classes (identical single-KO blocked set, non-empty)
    by_set = {}
    for g, b in single_blocked.items():
        by_set.setdefault(b, []).append(g)
    rows = []
    for i, (b, gs) in enumerate(sorted(by_set.items(), key=lambda kv: (-len(kv[1]), sorted(kv[0])[:1]))):
        for g in gs:
            rows.append({"gene": g, "class_id": f"C{i:03d}", "class_size": len(gs),
                         "n_blocked_single": len(b),
                         "blocked_example": ";".join(sorted(b)[:3]),
                         "roles": ",".join(sorted(why.get(g, [])))})
    classes = pd.DataFrame(rows)
    classes.to_csv(os.path.join(args.out, "gene_classes.csv"), index=False)
    logging.info("Gene classes (identical single-KO phenotype): %d unique among %d genes; "
                 "%d genes have NO single-KO effect (redundant isozymes)",
                 classes["class_id"].nunique(), len(classes),
                 int((classes["n_blocked_single"] == 0).sum()))
    gclass = dict(zip(classes["gene"], classes["class_id"]))

    # ---- single-KO growth (unique sets) ---------------------------------
    uniq_single = list(by_set.keys())
    logging.info("Solving %d unique single-KO sets ...", len(uniq_single))
    with mp.Pool(args.workers, initializer=_init_worker) as P:
        res = P.map(_solve_set, uniq_single, chunksize=4)
    single_growth = dict(zip(uniq_single, res))

    viable = [g for g in pool
              if single_growth[single_blocked[g]]["target:xylose"] >= XYL_VIABLE * wt["target:xylose"]]
    logging.info("Single-KO viable on xylose: %d / %d (%d xylose-lethal removed)",
                 len(viable), len(pool), len(pool) - len(viable))

    # ---- pairs grouped by blocked set -----------------------------------
    gobj = {g: model.genes.get_by_id(g) for g in viable}
    pair_set = {}
    pairs = list(itertools.combinations(viable, 2))
    logging.info("Enumerating %d pairs and computing blocked-reaction sets ...", len(pairs))
    for a, b in pairs:
        pair_set[(a, b)] = nc.blocked_reactions(model, [gobj[a], gobj[b]])
    uniq = {}
    for k, v in pair_set.items():
        uniq.setdefault(v, len(uniq))
    logging.info("Unique blocked-reaction sets among pairs: %d  (degeneracy factor %.1fx)",
                 len(uniq), len(pairs) / max(1, len(uniq)))

    todo = [s for s in uniq if s not in single_growth]
    logging.info("Solving %d new unique sets (x %d conditions) on %d workers ...",
                 len(todo), len(conds), args.workers)
    with mp.Pool(args.workers, initializer=_init_worker) as P:
        res = P.map(_solve_set, todo, chunksize=8)
    growth = dict(single_growth)
    growth.update(dict(zip(todo, res)))
    logging.info("Solves finished in %.1f min", (time.time() - t0) / 60)

    # ---- metrics per unique set -----------------------------------------
    sup_by_class = {c: [x for x in supporting if conds[x][0] == c] for c in ("sugar", "aa", "organic")}
    wxyl = wt["target:xylose"]
    recs = []
    for blocked, sid in uniq.items():
        g = growth[blocked]
        rel = {c: g[c] / wt[c] for c in supporting}
        xyl = rel["target:xylose"]
        cls_mean = {c: float(np.mean([rel[x] for x in v])) if v else np.nan
                    for c, v in sup_by_class.items()}
        others = [rel[c] for c in supporting if c != "target:xylose"]
        cmean = float(np.nanmean(list(cls_mean.values())))
        rec = {"set_id": sid, "n_blocked": len(blocked),
               "xyl_rel": xyl,
               "sugar_rel": cls_mean["sugar"], "aa_rel": cls_mean["aa"], "organic_rel": cls_mean["organic"],
               "nonxyl_class_mean": cmean,
               "nonxyl_worst": float(np.max(others)),
               # differential selectivity: bounded in [-1, 1]
               "S_mean": xyl - cmean,
               "S_worst": xyl - float(np.max(others)),
               "S_sugar": xyl - cls_mean["sugar"],
               # v1-compatible: geometric mean of CPS and (1 - mean class growth)
               "COS3": float(np.sqrt(max(xyl, 0) * max(1 - cmean, 0))),
               "blocked_rxns": ";".join(sorted(blocked))}
        for c in conds:
            rec[f"g::{c}"] = g[c]
        recs.append(rec)
    sets = pd.DataFrame(recs).sort_values("set_id")
    sets.to_csv(os.path.join(args.out, "sets.csv"), index=False)

    prow = [{"gene1": a, "gene2": b, "class1": gclass[a], "class2": gclass[b],
             "set_id": uniq[s]} for (a, b), s in pair_set.items()]
    pd.DataFrame(prow).to_csv(os.path.join(args.out, "pairs.csv"), index=False)
    pd.DataFrame({"gene": pool, "single_viable": [g in set(viable) for g in pool]}
                 ).to_csv(os.path.join(args.out, "pool.csv"), index=False)
    logging.info("DONE. %d pairs -> %d unique phenotypes. Total %.1f min.",
                 len(pairs), len(uniq), (time.time() - t0) / 60)


if __name__ == "__main__":
    mp.freeze_support()
    main()
