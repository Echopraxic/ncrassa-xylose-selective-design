#!/usr/bin/env python3
"""
enum_cutsets.py -- EXHAUSTIVE enumeration of 2-gene cut sets over ALL genes.

Criterion (identical to mcs_v2.py): xylose >= 50% WT and every unwanted sugar
<= 5% WT, carbon-normalized single-substrate media.

Unlike screen_v2.py there is NO keyword-built pool: every gene is a candidate,
because the keyword pool previously missed the oxidative-PPP genes.

Output (enum_results/):
  hits_pairs.csv      every gene pair that satisfies the criterion
  hit_sets.csv        one row per unique blocked-reaction set, with full phenotype
  design_families.csv hits grouped by their MINIMAL reaction-level cut
"""
import itertools
import logging
import multiprocessing as mp
import os
import time

import numpy as np
import pandas as pd

import ncrassa_common as nc

SUGAR_MAX, XYL_MIN = 0.05, 0.5
SUG = ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose", "sugar:galactose",
       "sugar:sucrose", "sugar:maltose", "sugar:lactose"]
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


def _screen(blocked):
    """Early-exit screen: (xylose_rel, worst_sugar_rel or None)."""
    m = _W["model"]
    with m:
        for rid in blocked:
            m.reactions.get_by_id(rid).bounds = (0.0, 0.0)
        x = _grow(m, "target:xylose")
        if x < XYL_MIN:
            return (x, None)
        worst = 0.0
        for c in SUG:
            g = _grow(m, c)
            worst = max(worst, g)
            if g > SUGAR_MAX:
                return (x, worst)
        return (x, worst)


def _profile(blocked):
    m = _W["model"]
    out = {}
    with m:
        for rid in blocked:
            m.reactions.get_by_id(rid).bounds = (0.0, 0.0)
        for c in _W["conds"]:
            if _W["wt"][c] >= 0.01:
                out[c] = _grow(m, c)
    return out


def _passes(m, blocked):
    x, w = _screen(blocked)
    return x >= XYL_MIN and w is not None and w <= SUGAR_MAX


def _minimal_reaction_cut(blocked):
    """Greedy minimal subset of `blocked` reactions still satisfying the criterion."""
    keep = sorted(blocked)
    for r in list(keep):
        trial = [k for k in keep if k != r]
        if trial and _passes(None, trial):
            keep = trial
    return tuple(sorted(keep))


def _shrink_job(blocked):
    return _minimal_reaction_cut(blocked)


def main(out="enum_results", workers=None):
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
    logging.info("All genes (no keyword pool): %d", len(genes))

    single = {g.id: nc.blocked_reactions(model, [g]) for g in genes}
    uniq_single = list({v for v in single.values()})
    with mp.Pool(workers, initializer=_init) as P:
        res = P.map(_screen, uniq_single, chunksize=8)
    sx = dict(zip(uniq_single, [r[0] for r in res]))
    viable = [g.id for g in genes if sx[single[g.id]] >= XYL_MIN]
    logging.info("xylose-viable single deletions: %d / %d", len(viable), len(genes))

    gobj = {g.id: model.genes.get_by_id(g.id) for g in genes}
    pairs = list(itertools.combinations(viable, 2))
    logging.info("Pairs: %d -> computing blocked sets ...", len(pairs))
    pset = {}
    for a, b in pairs:
        pset[(a, b)] = nc.blocked_reactions(model, [gobj[a], gobj[b]])
    uniq = list({v for v in pset.values()})
    logging.info("Unique blocked-reaction sets: %d (%.1fx dedupe)  [%.1f min]",
                 len(uniq), len(pairs) / len(uniq), (time.time() - t0) / 60)

    with mp.Pool(workers, initializer=_init) as P:
        res = P.map(_screen, uniq, chunksize=32)
    ok = [u for u, (x, w) in zip(uniq, res) if x >= XYL_MIN and w is not None and w <= SUGAR_MAX]
    logging.info("Unique sets passing the criterion: %d  [%.1f min]", len(ok), (time.time() - t0) / 60)
    okset = set(ok)
    hits = [(a, b) for (a, b), s in pset.items() if s in okset]
    logging.info("Gene pairs passing: %d", len(hits))

    with mp.Pool(workers, initializer=_init) as P:
        profs = P.map(_profile, ok, chunksize=4)
        mins = P.map(_shrink_job, ok, chunksize=2)

    rows = []
    for i, (u, pr, mn) in enumerate(zip(ok, profs, mins)):
        sug = [pr[c] for c in SUG]
        aa = [v for k, v in pr.items() if k.startswith("aa:")]
        org = [v for k, v in pr.items() if k.startswith("organic:")]
        aam, orgm = float(np.mean(aa)), float(np.mean(org))
        phen = ("xylose-only" if aam < 0.1 and orgm < 0.1 else
                "sugar-null" if aam >= 0.5 and orgm >= 0.5 else "mixed")
        rows.append({"set_id": i, "n_blocked": len(u), "xylose_rel": pr["target:xylose"],
                     "sugar_max": max(sug), "aa_mean": aam, "organic_mean": orgm,
                     "phenotype": phen, "min_reaction_cut": ";".join(mn),
                     "n_min_cut": len(mn)})
    S = pd.DataFrame(rows)
    sid = {u: i for i, u in enumerate(ok)}
    P_ = pd.DataFrame([{"gene1": a, "gene2": b, "set_id": sid[pset[(a, b)]]} for a, b in hits])
    S.to_csv(os.path.join(out, "hit_sets.csv"), index=False)
    P_.to_csv(os.path.join(out, "hits_pairs.csv"), index=False)

    fam = (P_.merge(S, on="set_id").groupby(["min_reaction_cut", "phenotype"])
           .agg(n_gene_pairs=("set_id", "size"), n_sets=("set_id", "nunique"),
                xylose_rel=("xylose_rel", "mean"), aa_mean=("aa_mean", "mean"),
                organic_mean=("organic_mean", "mean")).reset_index()
           .sort_values("n_gene_pairs", ascending=False))
    fam.to_csv(os.path.join(out, "design_families.csv"), index=False)
    logging.info("Design families (distinct minimal reaction-level cuts): %d", len(fam))
    logging.info("DONE %.1f min", (time.time() - t0) / 60)


if __name__ == "__main__":
    mp.freeze_support()
    main()
