#!/usr/bin/env python3
"""
triples_search.py -- exact search for MINIMAL gene cut sets of size <= 3.

Criterion (same as enum_cutsets.py): xylose >= 50% WT, all 7 sugars <= 5% WT.

Exact method (support-hitting branching, a Reiter/Hadicke-style search):
  * Any valid cut set K* containing K must, for every sugar still growing under K,
    disable at least one reaction in the flux support of a growing solution.
    So we branch only on genes that appear in the GPR of an unblocked support
    reaction (this includes isozyme genes whose joint deletion is needed).
  * At the last level the gene must hit EVERY still-growing sugar's support
    (intersection), which prunes almost everything.
  * Monotonicity: growth cannot increase when more reactions are blocked, so a
    node whose blocked set already contains a known pair design is skipped
    (not minimal), and nodes that kill xylose are pruned with all descendants.
  * Genes with identical single-knockout effect AND identical reaction sets
    (e.g. AND-linked subunits) are branched once and expanded afterwards.

Pair designs already known (enum_results) are used as pruning seeds, so every
reported triple is a NEW minimal design (no pair or single subset passes).
"""
import argparse
import itertools
import logging
import multiprocessing as mp
import os
import time

import numpy as np
import pandas as pd
from cobra.flux_analysis import pfba

import ncrassa_common as nc

SUGAR_MAX, XYL_MIN, TOL = 0.05, 0.5, 1e-7
SUG = ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose", "sugar:galactose",
       "sugar:sucrose", "sugar:maltose", "sugar:lactose"]
SEARCH = ["sugar:beta-glucose"]   # exact reduction: all-sugar solutions are a subset of glucose solutions
ARTIFACT_GENES = {"NCU03922.5", "NCU01830.5", "NCU05499.5", "NCU05537.5"}  # HMGCS / Tyr degradation
_W = {}
ANCHOR_ENV = "TRIPLES_ANCHOR"


def _ids(m, names):
    """Map gene names to this model's ids whether the model uses bare NCU ids (merged v0.x) or the original '.5' suffix; unknown names are dropped."""
    out = []
    for n in names:
        g = nc.resolve_gene_id(m, str(n).strip().replace(".5", ""))
        if g is not None:
            out.append(g.id)
    return out


def _init(maxd, excl):
    logging.disable(logging.CRITICAL)
    m = nc.load_model()
    nc.set_minimal_base(m)
    if os.environ.get("TRIPLES_V1"):            # annotation correction: fba-2 (NCU04401) is a fructose-bisphosphate aldolase
        for rid in nc.resolve_rxn_ids(m, ("F16ALDOLASE-RXN-L2R", "F16ALDOLASE-RXN-R2L")):
            m.reactions.get_by_id(rid).gene_reaction_rule = " or ".join(_ids(m, ["NCU07807", "NCU04401"]))
    _W["m"], _W["rates"], _W["conds"] = m, nc.carbon_rates(m), nc.all_conditions()
    _W["wt"] = nc.growth_all_conditions(m, _W["rates"])
    _W["maxd"] = maxd
    _W["excl"] = set(_ids(m, excl)) | set(excl)
    exch = {e.id for e in m.exchanges}
    genes = [g for g in m.genes if not g.id.lower().startswith("s0")]
    _W["single"] = {g.id: nc.blocked_reactions(m, [g]) for g in genes}
    # candidate genes: single knockout keeps xylose >= XYL_MIN and not excluded
    viable = []
    for g in genes:
        if g.id in _W["excl"]:
            continue
        b = _W["single"][g.id]
        if _growth_blocked(b, "target:xylose") >= XYL_MIN:
            viable.append(g.id)
    _W["viable"] = set(viable)
    # branching classes: identical single effect + identical reaction set
    cls = {}
    for g in viable:
        b = _W["single"][g]
        if b:
            cls.setdefault((b, frozenset(r.id for r in m.genes.get_by_id(g).reactions)), []).append(g)
    _W["rep"] = {}
    _W["members"] = {}
    for key, gs in cls.items():
        for g in gs:
            _W["rep"][g] = gs[0]
        _W["members"][gs[0]] = gs
    _W["anchor"] = _ids(m, [x for x in os.environ.get(ANCHOR_ENV, "").split(",") if x])
    _W["seeds"] = _load_seeds()
    sg = os.environ.get("TRIPLES_SEEDGENES")      # extra pruning seeds: gene sets of already-known designs
    if sg and os.path.exists(sg):
        for gs in pd.read_csv(sg)["genes"].dropna():
            _W["seeds"].append(_blocked(_ids(m, gs.split(";"))))
    _W["memo"] = set()
    _W["found"] = []
    _W["nodes"] = 0


def _init_seeds(maxd, excl, no_seeds):
    _init(maxd, excl)
    if no_seeds:
        _W['seeds'] = []


def _load_seeds():
    f = os.environ.get("TRIPLES_SEEDS_FILE") or os.path.join("enum_results", "hit_sets.csv")
    if not os.path.exists(f):
        return []
    S = pd.read_csv(f)
    return [frozenset(x.split(";")) for x in S["min_reaction_cut"].dropna()]


def _growth_blocked(blocked, cond):
    m = _W["m"]
    with m:
        for rid in blocked:
            m.reactions.get_by_id(rid).bounds = (0.0, 0.0)
        nc.apply_carbon(m, _W["conds"][cond][1], _W["rates"][cond])
        return m.slim_optimize(error_value=0.0) / _W["wt"][cond]


def _support(blocked, cond):
    m = _W["m"]
    with m:
        for rid in blocked:
            m.reactions.get_by_id(rid).bounds = (0.0, 0.0)
        nc.apply_carbon(m, _W["conds"][cond][1], _W["rates"][cond])
        s = pfba(m)
        return {r.id for r in m.reactions if abs(s.fluxes[r.id]) > TOL}


def _blocked(K):
    m = _W["m"]
    return nc.blocked_reactions(m, [m.genes.get_by_id(g) for g in K])


def _cand_from_support(supp, B, K, banned=frozenset()):
    m = _W["m"]
    out = set()
    for rid in supp:
        if rid in B:
            continue
        for g in m.reactions.get_by_id(rid).genes:
            if g.id in _W["viable"] and g.id not in K and _W["rep"].get(g.id, g.id) not in banned:
                out.add(g.id)
    return out


def _dedupe(cands):
    seen, reps = set(), []
    for g in sorted(cands):
        r = _W["rep"].get(g, g)
        if r not in seen:
            seen.add(r)
            reps.append(r)
    return reps


def _dfs(K, banned):
    """Reiter-style tree: after branch j is explored its class is banned for later siblings."""
    _W["nodes"] += 1
    B = _blocked(K)
    if any(sd <= B for sd in _W["seeds"]):
        return                                           # contains a known pair design
    r = _W["maxd"] - len(K)
    gr = {s: _growth_blocked(B, s) for s in SEARCH}      # glucose first: cheap rejection
    growing = [s for s in SEARCH if gr[s] > SUGAR_MAX]
    if not growing:
        x = _growth_blocked(B, "target:xylose")
        if x >= XYL_MIN:
            _W["found"].append((tuple(sorted(K)), x, max(gr.values())))
        return
    if r == 0:
        return
    if _growth_blocked(B, "target:xylose") < XYL_MIN:
        return                                           # monotone: descendants also kill xylose
    cands_by, inter = {}, None
    for s in growing:
        c = _cand_from_support(_support(B, s), B, set(K), banned)
        cands_by[s] = c
        if r == 1:
            inter = c if inter is None else inter & c
            if not inter:
                return
    branch = inter if r == 1 else min(cands_by.values(), key=len)
    if not branch:
        return
    reps = _dedupe(branch)
    ban = set(banned)
    for g in reps:
        _dfs(list(K) + [g], frozenset(ban))
        ban.add(_W["rep"].get(g, g))


def _worker(task):
    first_gene, banned = task
    try:
        _dfs(list(_W["anchor"]) + [first_gene], frozenset(banned))
    except Exception as e:                                # report, never hide
        return ("ERR", first_gene, repr(e))
    return ("OK", first_gene, list(_W["found"]), (os.getpid(), _W["nodes"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maxd", type=int, default=3)
    ap.add_argument("--out", default="triples_results")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--allow-artifacts", action="store_true")
    ap.add_argument("--anchor", default="", help="comma-separated genes always deleted (counted in --maxd)")
    ap.add_argument("--homokaryon-only", action="store_true", help="candidates limited to genes with a homokaryon strain (Ahn 2026 Data S1)")
    ap.add_argument("--v1-aldolase", action="store_true", help="use the annotation-corrected model (fba-2 is an aldolase)")
    ap.add_argument("--seed-genes-csv", default="", help="CSV with a genes column (a;b;c) of known designs to prune")
    ap.add_argument("--no-seeds", action="store_true", help="validation: do not prune known pair designs")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.FileHandler(os.path.join(a.out, "run.log"), mode="w"),
                                  logging.StreamHandler()])
    t0 = time.time()
    excl = [] if a.allow_artifacts else sorted(ARTIFACT_GENES)
    if a.anchor:
        os.environ[ANCHOR_ENV] = a.anchor
    if a.v1_aldolase:
        os.environ["TRIPLES_V1"] = "1"
    if a.seed_genes_csv:
        os.environ["TRIPLES_SEEDGENES"] = os.path.abspath(a.seed_genes_csv)
    if a.homokaryon_only:
        gm = pd.read_csv("external_data/ahn2026_csv/Data_S1_-_Knockout_Recovery_G3-2026-407212__gene_master.csv",
                         skiprows=2, low_memory=False).set_index("ncu_id")
        okset = set(gm.index[gm.ko_gene_status == "homokaryon_available"])
        mm = nc.load_model()
        anch = {x.replace(".5", "") for x in a.anchor.split(",") if x}
        notok = [g.id for g in mm.genes if g.id.replace(".5", "") not in okset and g.id.replace(".5", "") not in anch]
        excl = sorted(set(excl) | set(notok))
        logging.info("homokaryon-only filter: %d model genes excluded (heterokaryon-only, no record, or non-NCU model ids)", len(notok))
    _init(a.maxd, excl)                                  # main process builds root branching
    logging.disable(logging.NOTSET)                      # _init silenced logging; restore for main
    if a.no_seeds:
        _W['seeds'] = []
    logging.info("viable candidate genes: %d | branching classes: %d | seeds (known pair designs): %d",
                 len(_W["viable"]), len(set(_W["rep"].values())), len(_W["seeds"]))
    B0 = _blocked(_W["anchor"]) if _W["anchor"] else frozenset()
    root_c = {}
    for s in SEARCH:
        root_c[s] = _cand_from_support(_support(B0, s), B0, set(_W["anchor"]))
        logging.info("  root candidates hitting %-22s support: %d", s, len(root_c[s]))
    first = _dedupe(min(root_c.values(), key=len))
    logging.info("anchor genes (always deleted): %s", _W["anchor"])
    logging.info("Root branches: %d (smallest support-hitting set)", len(first))
    tasks, ban = [], []
    for g in first:
        tasks.append((g, tuple(ban)))
        ban.append(_W["rep"].get(g, g))

    with mp.Pool(a.workers, initializer=_init_seeds, initargs=(a.maxd, excl, a.no_seeds)) as P:
        results = []
        for i, res in enumerate(P.imap_unordered(_worker, tasks), 1):
            results.append(res)
            if res[0] == "ERR":
                logging.error("worker error %s", res)
            if i % 5 == 0 or i == len(tasks):
                logging.info("  %d/%d root branches done (%.1f min)", i, len(tasks), (time.time() - t0) / 60)

    errs = [r for r in results if r[0] == "ERR"]
    per = {}
    for r in results:
        if r[0] == "OK":
            per[r[3][0]] = max(per.get(r[3][0], 0), r[3][1])
    nodes = sum(per.values())
    found = {}
    for r in results:
        if r[0] == "OK":
            for K, x, w in r[2]:
                found[frozenset(K)] = (x, w)
    logging.info("Search nodes: %d | worker errors: %d | raw passing sets: %d", nodes, len(errs), len(found))

    # expand class representatives to all gene realisations, verify each, check minimality
    m = _W["m"]
    out, seen_combo = [], set()
    for K in found:
        groups = [[x for x in _W["members"].get(_W["rep"].get(g, g), [g]) if x in _W["viable"] or x in _W["anchor"]] or [g] for g in sorted(K)]
        for combo in itertools.product(*groups):
            if len(set(combo)) < len(combo):
                continue
            if frozenset(combo) in seen_combo:
                continue
            seen_combo.add(frozenset(combo))
            B = _blocked(list(combo))
            x = _growth_blocked(B, "target:xylose")
            ws = max(_growth_blocked(B, s) for s in SUG)
            ok = x >= XYL_MIN and ws <= SUGAR_MAX
            minimal = True
            for k in range(1, len(combo)):
                for sub in itertools.combinations(combo, k):
                    Bs = _blocked(list(sub))
                    if _growth_blocked(Bs, "target:xylose") >= XYL_MIN and \
                       max(_growth_blocked(Bs, s) for s in SUG) <= SUGAR_MAX:
                        minimal = False
            if ok:
                aa = [c for c in _W["conds"] if c.startswith("aa:") and _W["wt"][c] >= 0.01]
                org = [c for c in _W["conds"] if c.startswith("organic:") and _W["wt"][c] >= 0.01]
                aam = float(np.mean([_growth_blocked(B, c) for c in aa]))
                orm = float(np.mean([_growth_blocked(B, c) for c in org]))
            else:
                aam = orm = np.nan
            out.append({"genes": ";".join(combo), "size": len(combo), "verified": ok, "minimal": minimal,
                        "xylose_rel": x, "sugar_max": ws, "aa_mean": aam, "organic_mean": orm,
                        "n_blocked": len(B), "blocked_rxns": ";".join(sorted(B)[:12])})
    df = pd.DataFrame(out)
    if not df.empty:
        df["phenotype"] = np.where(df.aa_mean.lt(0.1) & df.organic_mean.lt(0.1), "xylose-only",
                                   np.where(df.aa_mean.ge(0.5) & df.organic_mean.ge(0.5), "sugar-null", "mixed"))
        df = df.sort_values(["size", "xylose_rel"], ascending=[True, False])
    df.to_csv(os.path.join(a.out, "triples.csv"), index=False)
    logging.info("DONE %.1f min | verified=%d minimal=%d",
                 (time.time() - t0) / 60,
                 int(df.verified.sum()) if not df.empty else 0,
                 int((df.verified & df.minimal).sum()) if not df.empty else 0)


if __name__ == "__main__":
    mp.freeze_support()
    main()
