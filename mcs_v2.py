#!/usr/bin/env python3
"""
mcs_v2.py -- gene-level minimal cut sets for xylose-selective growth (iJDZ836).

Question: what is the smallest set of gene deletions that abolishes growth on
every unwanted sugar (<= SUGAR_MAX of WT) while keeping xylose growth
(>= XYL_MIN of WT)?  Each carbon source is tested alone at equal total carbon.

Method (lazy hitting-set, counterexample guided; GLPK MILP via optlang):
  * Binary x_g per candidate gene.  GPR logic is encoded exactly:
        blocked(A and B) <= blocked(A) + blocked(B)      (any subunit kills)
        blocked(A or  B) <= blocked(A), blocked(B)       (every isozyme must go)
  * For each unwanted sugar, any growing flux distribution has a support set R
    of active reactions; a valid cut set must disable >= 1 reaction in R.
    Supports are generated lazily from solutions that still grow.
  * Xylose protection: if a candidate kills xylose, it is shrunk to a minimal
    killing subset and all of its supersets are forbidden (no-good cut).
  * Because the objective minimises |K| and every cut is valid, the first
    verified solution is a minimum-cardinality cut set.

Modes:
  gene     -- only genes may be deleted (the model as published).
  curated  -- reactions with NO gene rule become deletable pseudo-genes
              "rxn::<id>".  This is a LOWER BOUND on what a curated model
              (with hexose-transporter genes added) would need.
"""
import argparse
import json
import logging
import os
import re
import time

import pandas as pd
from optlang import Model as OModel, Variable, Constraint, Objective
from cobra.flux_analysis import pfba

import ncrassa_common as nc

SUGAR_MAX = 0.05
XYL_MIN = 0.5
SUPPORT_TOL = 1e-7

TARGET_SETS = {
    "glucose": ["sugar:alpha-glucose", "sugar:beta-glucose"],
    "glucose_fructose": ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose"],
    "all_sugars": ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose",
                   "sugar:galactose", "sugar:sucrose", "sugar:maltose", "sugar:lactose"],
}


# ------------------------------------------------------------------ GPR parse
def parse_gpr(rule: str):
    """-> nested ('g',id) | ('and',[..]) | ('or',[..]) ; None for empty rule."""
    toks = re.findall(r"\(|\)|[^\s()]+", rule or "")
    pos = [0]

    def peek():
        return toks[pos[0]] if pos[0] < len(toks) else None

    def expr():
        items = [term()]
        while peek() and peek().lower() == "or":
            pos[0] += 1
            items.append(term())
        return items[0] if len(items) == 1 else ("or", items)

    def term():
        items = [factor()]
        while peek() and peek().lower() == "and":
            pos[0] += 1
            items.append(factor())
        return items[0] if len(items) == 1 else ("and", items)

    def factor():
        t = peek()
        if t == "(":
            pos[0] += 1
            e = expr()
            assert peek() == ")", f"unbalanced GPR: {rule}"
            pos[0] += 1
            return e
        pos[0] += 1
        return ("g", t)

    return expr() if toks else None


# ------------------------------------------------------------------ MILP
class CutSetMILP:
    def __init__(self, model, candidates, pseudo):
        self.model = model
        self.cands = list(candidates)
        self.pseudo = pseudo                       # {"rxn::id": rxn_id}
        self.m = OModel(name="mcs")
        self.m.configuration.timeout = 120
        self.x = {g: Variable(f"x_{i}", type="binary") for i, g in enumerate(self.cands)}
        self.xname = {v.name: g for g, v in self.x.items()}
        self.m.add(list(self.x.values()))
        self.m.objective = Objective(sum(self.x.values()), direction="min")
        self._z = {}
        self._n = 0
        self._ncons = 0

    def _node(self, tree):
        if tree is None:
            return None
        kind = tree[0]
        if kind == "g":
            return self.x.get(tree[1])
        kids = [self._node(t) for t in tree[1]]
        v = Variable(f"n{self._n}", lb=0, ub=1)
        self._n += 1
        if kind == "or":                            # all isozymes must be gone
            if any(k is None for k in kids):
                return None
            self.m.add(v)
            for k in kids:
                self._add(Constraint(v - k, ub=0))
        else:                                       # any subunit suffices
            kids = [k for k in kids if k is not None]
            if not kids:
                return None
            self.m.add(v)
            self._add(Constraint(v - sum(kids), ub=0))
        return v

    def _add(self, c):
        self.m.add(c)
        self._ncons += 1

    def rxn_var(self, rxn):
        """Variable that can be 1 only if `rxn` is disabled by the chosen genes."""
        if rxn.id in self._z:
            return self._z[rxn.id]
        pseudo_id = f"rxn::{rxn.id}"
        if pseudo_id in self.x:
            z = self.x[pseudo_id]
        else:
            z = self._node(parse_gpr(rxn.gene_reaction_rule))
        self._z[rxn.id] = z
        return z

    def add_support(self, rxn_ids):
        zs = [self.rxn_var(self.model.reactions.get_by_id(r)) for r in rxn_ids]
        zs = [z for z in zs if z is not None]
        if not zs:
            return False                            # no gene can disable this support
        self._add(Constraint(sum(zs), lb=1))
        return True

    def add_nogood(self, genes):
        vs = [self.x[g] for g in genes if g in self.x]
        self._add(Constraint(sum(vs), ub=len(vs) - 1))

    def solve(self):
        st = self.m.optimize()
        if st != "optimal":
            return None
        return sorted(self.xname[v.name] for v in self.x.values() if v.primal > 0.5)


# ------------------------------------------------------------------ simulation
def apply_ko(model, K):
    for g in K:
        if g.startswith("rxn::"):
            model.reactions.get_by_id(g[5:]).bounds = (0.0, 0.0)
        else:
            model.genes.get_by_id(g).knock_out()


def growth(model, K, cond, conds, rates):
    with model:
        apply_ko(model, K)
        nc.apply_carbon(model, conds[cond][1], rates[cond])
        return model.slim_optimize(error_value=0.0)


def support_of(model, K, cond, conds, rates):
    with model:
        apply_ko(model, K)
        nc.apply_carbon(model, conds[cond][1], rates[cond])
        sol = pfba(model)
        return [r.id for r in model.reactions if abs(sol.fluxes[r.id]) > SUPPORT_TOL]


def shrink_xylose_killer(model, K, conds, rates, wt_x):
    """Greedy minimal subset of K that still kills xylose."""
    keep = list(K)
    for g in list(K):
        trial = [k for k in keep if k != g]
        if growth(model, trial, "target:xylose", conds, rates) < XYL_MIN * wt_x:
            keep = trial
    return keep


# ------------------------------------------------------------------ main
def run(mode, target_name, max_iter, max_sol, out, exclude=()):
    t0 = time.time()
    model = nc.load_model()
    nc.validate_media(model)
    nc.set_minimal_base(model)
    rates = nc.carbon_rates(model)
    conds = nc.all_conditions()
    wt = nc.growth_all_conditions(model, rates)
    targets = TARGET_SETS[target_name]
    wx = wt["target:xylose"]
    exch = {e.id for e in model.exchanges}

    # candidate set: single deletions that keep xylose >= XYL_MIN
    cands, pseudo = [], {}
    for g in model.genes:
        if g.id.lower().startswith("s0"):           # spontaneous pseudo-gene
            continue
        if growth(model, [g.id], "target:xylose", conds, rates) >= XYL_MIN * wx:
            cands.append(g.id)
    if exclude:
        cands = [c for c in cands if c not in set(exclude)]
        logging.info("Excluded %d genes from the candidate set: %s", len(exclude), list(exclude))
    n_gene = len(cands)
    if mode == "curated":
        for r in model.reactions:
            if r.id in exch or r.genes or r.id.startswith("biomass"):
                continue
            if r.lower_bound == 0 and r.upper_bound == 0:
                continue
            if growth(model, [f"rxn::{r.id}"], "target:xylose", conds, rates) >= XYL_MIN * wx:
                pseudo[f"rxn::{r.id}"] = r.id
                cands.append(f"rxn::{r.id}")
    logging.info("[%s/%s] candidates: %d genes%s", mode, target_name, n_gene,
                 f" + {len(pseudo)} gene-less reactions" if pseudo else "")

    mil = CutSetMILP(model, cands, pseudo)
    infeasible_targets = set()
    for c in targets:                               # seed: WT supports
        sup = support_of(model, [], c, conds, rates)
        if not mil.add_support(sup):
            infeasible_targets.add(c)
    if infeasible_targets:
        logging.warning("No admissible deletion can disable the WT route for: %s", infeasible_targets)

    solutions, it = [], 0
    while it < max_iter and len(solutions) < max_sol:
        it += 1
        K = mil.solve()
        if K is None:
            logging.info("MILP infeasible/timeout after %d iterations -> no further cut sets.", it)
            break
        grow = {c: growth(model, K, c, conds, rates) / wt[c] for c in targets}
        leaking = [c for c in targets if grow[c] > SUGAR_MAX]
        if leaking:
            added = 0
            for c in leaking:
                sup = support_of(model, K, c, conds, rates)
                if mil.add_support(sup):
                    added += 1
                else:
                    infeasible_targets.add(c)
            if not added:
                logging.warning("Leak on %s cannot be cut by any admissible gene.", leaking)
                break
            if it % 10 == 0:
                logging.info("  it %d |K|=%d leaking=%d cons=%d (%.0fs)", it, len(K),
                             len(leaking), mil._ncons, time.time() - t0)
            continue
        xr = growth(model, K, "target:xylose", conds, rates) / wx
        if xr < XYL_MIN:
            bad = shrink_xylose_killer(model, K, conds, rates, wx)
            mil.add_nogood(bad)
            logging.info("  it %d: |K|=%d kills xylose (%.2f); forbid %d-subset", it, len(K), xr, len(bad))
            continue
        # verified cut set
        sol = {"size": len(K), "cuts": K, "xylose_rel": xr,
               "sugar_rel": {c: grow[c] for c in targets}}
        solutions.append(sol)
        logging.info("SOLUTION %d  |K|=%d  xylose=%.2f  K=%s", len(solutions), len(K), xr, K)
        mil.add_nogood(K)                           # enumerate the next one

    # annotate
    rows = []
    for i, s in enumerate(solutions):
        for g in s["cuts"]:
            if g.startswith("rxn::"):
                rx = [model.reactions.get_by_id(g[5:])]
            else:
                rx = list(model.genes.get_by_id(g).reactions)
            rows.append({"solution": i + 1, "size": s["size"], "cut": g,
                         "reactions": ";".join(r.id[:50] for r in rx[:4]),
                         "subsystems": ";".join(sorted({(r.subsystem or "")[:30] for r in rx}))[:120]})
    os.makedirs(out, exist_ok=True)
    tag = f"{mode}__{target_name}" + ("__excl" if exclude else "")
    pd.DataFrame(rows).to_csv(os.path.join(out, f"mcs_{tag}.csv"), index=False)
    json.dump({"mode": mode, "targets": targets, "candidates_genes": n_gene,
               "candidates_pseudo": len(pseudo), "iterations": it,
               "infeasible_targets": sorted(infeasible_targets),
               "solutions": solutions, "minutes": (time.time() - t0) / 60},
              open(os.path.join(out, f"mcs_{tag}.json"), "w"), indent=1)
    logging.info("[%s/%s] done: %d solutions, %d iterations, %.1f min", mode, target_name,
                 len(solutions), it, (time.time() - t0) / 60)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["gene", "curated"], default="gene")
    ap.add_argument("--targets", choices=list(TARGET_SETS), default="glucose")
    ap.add_argument("--max-iter", type=int, default=400)
    ap.add_argument("--max-sol", type=int, default=5)
    ap.add_argument("--out", default="mcs_results")
    ap.add_argument("--exclude", default="", help="comma-separated gene IDs forbidden from cut sets")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.FileHandler(os.path.join(a.out, f"run_{a.mode}_{a.targets}{"_excl" if a.exclude else ""}.log"), mode="w"),
                                  logging.StreamHandler()])
    logging.getLogger("cobra").setLevel(logging.ERROR)
    run(a.mode, a.targets, a.max_iter, a.max_sol, a.out, [x for x in a.exclude.split(',') if x])
