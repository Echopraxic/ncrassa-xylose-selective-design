#!/usr/bin/env python3
"""Regenerates ALL manuscript figures from current result files (nothing from the retracted v1 analysis).
Run from the project root:  python manuscript/make_figures.py
Inputs: li_quant_check.csv, wu_alpha_results.csv, design_gene_knockout_status.csv, manuscript/data/traj_*.csv
        plus on-the-fly FBA with ncrassa_common (annotation-corrected model)."""
import logging, sys, warnings
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from cobra.flux_analysis import pfba
sys.path.insert(0, ".")
import ncrassa_common as nc

logging.disable(logging.CRITICAL); warnings.filterwarnings("ignore")
OUT = "manuscript/figures/"
C = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "verm": "#D55E00", "sky": "#56B4E9",
     "pink": "#CC79A7", "grey": "#7F7F7F", "black": "#000000", "yellow": "#F0E442"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8.5,
                     "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 100, "pdf.fonttype": 42, "ps.fonttype": 42})

# --- figure export -------------------------------------------------------------
# Metabolic Engineering prefers vector artwork (EPS/PDF) for line drawings and requires
# 1000 dpi for bitmapped line art. We therefore emit a vector PDF for submission and a
# high-resolution PNG, which build_manuscript.js embeds in the review copy.
SUBMIT_DPI = 600          # raster fallback; the PDF is the submission artwork
def save(fig, name, **kw):
    kw.setdefault("bbox_inches", "tight")
    fig.savefig(OUT + name + ".pdf", **kw)                 # vector, for submission
    fig.savefig(OUT + name + ".png", dpi=SUBMIT_DPI, **kw)  # raster, for the docx
    print("wrote", name + ".pdf /", name + ".png")

SUG = ["sugar:alpha-glucose", "sugar:beta-glucose", "sugar:fructose", "sugar:galactose", "sugar:sucrose", "sugar:maltose", "sugar:lactose"]


def panel(ax, s, dx=-0.12, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")


def model():
    m = nc.load_model(); nc.set_minimal_base(m)
    for rid in ("F16ALDOLASE-RXN-L2R", "F16ALDOLASE-RXN-R2L"):
        m.reactions.get_by_id(rid).gene_reaction_rule = "NCU07807.5 or NCU04401.5"
    return m


# ---------------------------------------------------------------- Fig 1: search funnel and design-space composition
def fig1():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw={"width_ratios": [1.15, 1]})
    steps = [("Genes in iJDZ836", 836), ("Xylose-viable single deletions", 696), ("Gene pairs screened", 241860),
             ("Unique phenotypes (blocked-reaction sets)", 43729), ("Pairs meeting criterion", 36), ("Mechanistic gene pairs", 12)]
    y = np.arange(len(steps))[::-1]
    cols = [C["grey"]] * 4 + [C["sky"], C["blue"]]
    a.barh(y, [s[1] for s in steps], color=cols, height=0.65)
    a.set_xscale("log"); a.set_yticks(y); a.set_yticklabels([s[0] for s in steps])
    for yi, s in zip(y, steps):
        a.text(s[1] * 1.15, yi, f"{s[1]:,}", va="center", fontsize=7.5)
    a.set_xlim(5, 2e6); a.set_xlabel("Count (log scale)")
    panel(a, "a", -0.62)
    cats = ["Mechanistic dead-end", "Plausible, unexplained (RPE-based)", "Implausible (TPI pair)", "Unexplained, model-dependent"]
    cc = [C["blue"], C["orange"], C["pink"], C["verm"]]
    data = {"2 genes\nexhaustive": [12, 0, 0, 24], "3 genes\nexact": [2, 4, 6, 96], "4 genes\nanchored": [0, 0, 0, 1]}
    x = np.arange(len(data)); bottom = np.zeros(len(data))
    tot = np.array([sum(v) for v in data.values()])
    for i, (cat, col) in enumerate(zip(cats, cc)):
        vals = np.array([v[i] for v in data.values()])
        frac = vals / tot * 100
        b.bar(x, frac, bottom=bottom, color=col, width=0.62, label=cat)
        for xi, (f, v, bt) in enumerate(zip(frac, vals, bottom)):
            if v > 0 and f > 6:
                b.text(xi, bt + f / 2, str(v), ha="center", va="center", color="white", fontsize=8, fontweight="bold")
        bottom += frac
    for xi, t in enumerate(tot):
        b.text(xi, 102, f"n = {t}", ha="center", fontsize=7.5)
    b.set_xticks(x); b.set_xticklabels(list(data.keys()), fontsize=7); b.set_ylabel("Share of minimal designs (%)")
    b.set_ylim(0, 112); b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), frameon=False, ncol=1, fontsize=7)
    panel(b, "b", -0.17)
    fig.tight_layout(); save(fig, "Fig1_design_space"); plt.close(fig)


# ---------------------------------------------------------------- Fig 2: dead-end logic + leak tolerance
def box(ax, xy, w, h, txt, fc, ec="none", fs=7.5, tc="black"):
    ax.add_patch(FancyBboxPatch(xy, w, h, boxstyle="round,pad=0.02,rounding_size=0.04", fc=fc, ec=ec, lw=1))
    ax.text(xy[0] + w / 2, xy[1] + h / 2, txt, ha="center", va="center", fontsize=fs, color=tc)


def arrow(ax, p, q, col="black", lw=1.2, style="-|>"):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=9, lw=lw, color=col))


def cross(ax, x, y, s=0.045, col=C["verm"]):
    ax.plot([x - s, x + s], [y - s, y + s], color=col, lw=2.2); ax.plot([x - s, x + s], [y + s, y - s], color=col, lw=2.2)


def leak_curves(m):
    rates, conds = nc.carbon_rates(m), nc.all_conditions()
    wt = nc.growth_all_conditions(m, rates)
    with m:
        nc.apply_carbon(m, conds["sugar:beta-glucose"][1], rates["sugar:beta-glucose"]); ref = pfba(m).fluxes.to_dict()
    nonsug = [c for c in conds if (c.startswith("aa:") or c.startswith("organic:")) and wt[c] >= 0.01]
    designs = {"D1": ["NCU00629.5", "NCU09111.5"], "D2'": ["NCU04401.5", "NCU07807.5", "NCU09111.5"]}
    fr = np.array([0, 0.01, 0.025, 0.05, 0.075, 0.10, 0.15, 0.25, 0.5])
    res = {}
    for dn, K in designs.items():
        blocked = nc.blocked_reactions(m, [m.genes.get_by_id(g) for g in K])
        s_curve, n_curve = [], []
        for f in fr:
            def g(c):
                with m:
                    for rid in blocked:
                        r = m.reactions.get_by_id(rid); v = abs(ref.get(rid, 0.0)) or 10.0
                        r.upper_bound = min(r.upper_bound, f * v); r.lower_bound = max(r.lower_bound, -f * v)
                    nc.apply_carbon(m, conds[c][1], rates[c]); return m.slim_optimize(error_value=0.0) / wt[c]
            s_curve.append(max(g(c) for c in SUG)); n_curve.append(float(np.mean([g(c) for c in nonsug])))
        res[dn] = (s_curve, n_curve)
    return fr, res


def fig2(m):
    fig = plt.figure(figsize=(7.2, 3.5))
    ax = fig.add_axes([0.0, 0.0, 0.58, 1.0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.text(0.0, 0.99, "a", fontsize=11, fontweight="bold", va="top")
    box(ax, (0.03, 0.82), 0.40, 0.11, "Glucose, fructose, galactose,\nsucrose, maltose, lactose", "#DCEBF7")
    box(ax, (0.58, 0.82), 0.18, 0.11, "D-xylose", "#FBE7C6")
    box(ax, (0.12, 0.64), 0.26, 0.09, "G6P  ⇄  F6P pool", "#F2F2F2", ec=C["grey"])
    arrow(ax, (0.23, 0.82), (0.25, 0.73))
    box(ax, (0.03, 0.44), 0.20, 0.09, "Oxidative PPP", "#EDEDED", ec=C["grey"])
    box(ax, (0.28, 0.44), 0.22, 0.09, "Upper glycolysis", "#EDEDED", ec=C["grey"])
    arrow(ax, (0.19, 0.64), (0.13, 0.53)); cross(ax, 0.16, 0.585)
    arrow(ax, (0.31, 0.64), (0.39, 0.53)); cross(ax, 0.35, 0.585)
    ax.text(0.13, 0.385, "ΔG6PDH\n(NCU09111)", fontsize=7, color=C["verm"], ha="center", va="center")
    ax.text(0.39, 0.385, "ΔPFK  or\nΔfba-1 Δfba-2", fontsize=7, color=C["verm"], ha="center", va="center")
    box(ax, (0.60, 0.67), 0.14, 0.07, "Xylitol", "#FBE7C6"); box(ax, (0.60, 0.53), 0.14, 0.07, "Xylulose", "#FBE7C6")
    box(ax, (0.60, 0.39), 0.14, 0.07, "X5P", "#FBE7C6")
    arrow(ax, (0.67, 0.82), (0.67, 0.74)); arrow(ax, (0.67, 0.67), (0.67, 0.60)); arrow(ax, (0.67, 0.53), (0.67, 0.46))
    ax.text(0.77, 0.705, "xr", fontsize=7, style="italic", va="center"); ax.text(0.77, 0.565, "xyd-1, xyk-1", fontsize=7, style="italic", va="center")
    box(ax, (0.56, 0.24), 0.22, 0.07, "F6P + GAP", "#FBE7C6")
    arrow(ax, (0.67, 0.39), (0.67, 0.31), col=C["blue"]); ax.text(0.69, 0.35, "TKT / TAL", fontsize=7, style="italic", color=C["blue"], va="center")
    box(ax, (0.26, 0.06), 0.52, 0.09, "GAP → lower glycolysis, TCA, biomass", "#E8F4EC", ec=C["green"])
    arrow(ax, (0.67, 0.24), (0.62, 0.15), col=C["blue"])
    ax.add_patch(FancyArrowPatch((0.48, 0.44), (0.46, 0.15), arrowstyle="-|>", mutation_scale=9, lw=1.0, color=C["grey"], ls="--"))
    ax.text(0.03, 0.19, "no flux (blocked\nupstream)", fontsize=6.5, color=C["grey"], va="center")
    fr, res = leak_curves(m)
    b = fig.add_axes([0.66, 0.19, 0.32, 0.70])
    sug = np.array(res["D1"][0]) * 100
    b.plot(fr * 100, sug, color="black", lw=2.0, label="Sugar growth (D1 = D2′)")
    b.plot(fr * 100, np.array(res["D1"][1]) * 100, color=C["blue"], lw=1.6, ls="--", label="D1 non-sugar growth")
    b.plot(fr * 100, np.array(res["D2'"][1]) * 100, color=C["verm"], lw=1.6, ls="--", label="D2′ non-sugar growth")
    b.axhline(5, color=C["grey"], lw=0.8, ls=":"); b.text(49, 7.5, "5% criterion", fontsize=6.8, color=C["grey"], ha="right")
    b.set_xlabel("Residual activity of each deleted\nstep (% of wild type)"); b.set_ylabel("Growth (% of wild type)")
    b.set_ylim(-2, 104); b.legend(frameon=False, fontsize=6.6, loc="center right", bbox_to_anchor=(1.0, 0.6))
    b.text(-0.2, 1.06, "b", transform=b.transAxes, fontsize=11, fontweight="bold")
    save(fig, "Fig2_mechanism_leak"); plt.close(fig)
    return res


# ---------------------------------------------------------------- Fig 3: pitfalls
def fig3(m):
    rates, conds = nc.carbon_rates(m), nc.all_conditions()
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1.05, 1, 1.05]})
    a = ax[0]; a.set_xlim(0, 9); a.set_ylim(0, 3.6); a.axis("off")
    subs = ["NCU05457", "NCU05689", "NCU05816", "NCU06695", "NCU06741", "NCU_16003", "NCU_16016", "NCU_16028"]
    for j, s in enumerate(subs):
        for i, g in enumerate(["PFK", "fba-1"]):
            a.add_patch(plt.Rectangle((j + 0.05, 1.75 - i * 0.85), 0.9, 0.7, fc=C["sky"], ec="white"))
        a.text(j + 0.5, 1.25 - 0.0, "", ha="center")
    for i, g in enumerate(["PFK", "aldolase"]):
        a.text(-0.1, 2.1 - i * 0.85, g, ha="right", va="center", fontsize=7.5)
    for j, s in enumerate(subs):
        a.text(j + 0.5, 2.55, s.replace("NCU", "").replace("_", ""), rotation=90, ha="center", va="bottom", fontsize=6)
    a.text(4.5, 3.35, "8 AND-linked cytochrome c oxidase subunits", ha="center", fontsize=7.2)
    a.text(4.5, 0.55, "16 'independent' pairs = 2 × 8\nidentical phenotypes (one GPR rule)", ha="center", va="center", fontsize=7.2)
    a.text(-2.3, 3.5, "a", fontsize=11, fontweight="bold", transform=a.transData)
    b = ax[1]
    up = np.array([2, 5, 10, 20, 50, 100, 200]); K = ["NCU00629.5", "NCU06695.5"]
    def grow(cond, u, ko):
        with m:
            for g in ko: m.genes.get_by_id(g).knock_out()
            nc.apply_carbon(m, conds[cond][1], u); return m.slim_optimize(error_value=0.0)
    xr = [grow("target:xylose", u, K) / grow("target:xylose", u, []) for u in up]
    gr = [grow("sugar:beta-glucose", u, K) / grow("sugar:beta-glucose", u, []) for u in up]
    b.plot(up, np.array(xr) * 100, "o-", color=C["orange"], label="Xylose", ms=4); b.plot(up, np.array(gr) * 100, "s-", color=C["blue"], label="Glucose", ms=4)
    b.set_xscale("log"); b.set_ylim(0, 60); b.set_xlabel("Uptake rate (mmol gDW$^{-1}$ h$^{-1}$)"); b.set_ylabel("Growth of PFK + COX (% of WT)")
    b.legend(frameon=False, loc="lower right"); b.text(0.5, 0.93, "no selectivity", transform=b.transAxes, ha="center", fontsize=7.5, color=C["grey"])
    panel(b, "b", -0.2)
    c = ax[2]
    G6, H = "GLU6PDEHYDROG-RXN-L2R", "HYDROXYMETHYLGLUTARYL-COA-SYNTHASE-RXN-L2R"
    def g2(blocks, cond):
        with m:
            for r in blocks: m.reactions.get_by_id(r).bounds = (0, 0)
            nc.apply_carbon(m, conds[cond][1], rates[cond]); return m.slim_optimize(error_value=0.0)
    wt = {k: g2([], k) for k in ["target:xylose", "sugar:beta-glucose", "aa:Pro", "organic:glycerol"]}
    labs = ["Xylose", "Glucose", "Proline", "Glycerol"]; xs = np.arange(4); w = 0.26
    for k, (blk, nm, col) in enumerate([([G6], "ΔG6PDH", C["sky"]), ([H], "ΔHMGCS", C["orange"]), ([G6, H], "both", C["verm"])]):
        v = [g2(blk, c) / wt[c] * 100 for c in wt]
        c.bar(xs + (k - 1) * w, v, w, color=col, label=nm)
        if k == 2:
            for xi, vv in zip(xs, v):
                if vv < 5:
                    c.text(xi + w, 3, "0", ha="center", fontsize=7.5, color=C["verm"], fontweight="bold")
    c.set_xticks(xs); c.set_xticklabels(labs, rotation=30, ha="right"); c.set_ylabel("Growth (% of WT)"); c.set_ylim(0, 118)
    c.legend(frameon=False, ncol=3, loc="upper center", fontsize=7); panel(c, "c", -0.2)
    fig.tight_layout(); save(fig, "Fig3_pitfalls"); plt.close(fig)


# ---------------------------------------------------------------- Fig 4: CCR dFBA
def fig4():
    fig = plt.figure(figsize=(7.2, 5.0))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.05], hspace=0.52, wspace=0.42)
    ax = [fig.add_subplot(gs[0, k]) for k in range(3)]
    specs = [("WT", "Wild type", C["black"], "-", 1.6),
             ("D1_cre1", "D1, CRE-1 intact", C["verm"], "-", 1.6),
             ("D2p_cre1", "D2\u2032, CRE-1 intact", C["verm"], "--", 1.1),
             ("D1_dcre1", "D1, \u0394cre-1", C["blue"], "-", 1.6),
             ("D2p_dcre1", "D2\u2032, \u0394cre-1", C["blue"], "--", 1.1)]
    for name, lab, col, ls, lw in specs:
        d = pd.read_csv(f"manuscript/data/traj_{name}.csv")
        ax[0].plot(d.t, d.X, color=col, lw=lw, ls=ls, label=lab)
        ax[1].plot(d.t, d.glc, color=col, lw=lw, ls=ls)
        ax[2].plot(d.t, d.xyl, color=col, lw=lw, ls=ls)
    ax[0].set_yscale("log"); ax[0].set_ylabel("Biomass (gDW L$^{-1}$)")
    ax[1].set_ylabel("Glucose (mM)"); ax[2].set_ylabel("Xylose (mM)")
    for a, l in zip(ax, "abc"):
        a.set_xlabel("Time (h)"); panel(a, l, -0.30)
    ax[0].legend(frameon=False, fontsize=5.6, loc="center right", bbox_to_anchor=(1.02, 0.55))

    # (d) time to consume 90% of the xylose against repression strength, 480 h horizon
    b = fig.add_subplot(gs[1, 0:3])
    P = pd.read_csv("ccr_sweep_results/panel.csv")
    CEIL = 480.0
    b.axvspan(0.757, 1.0, color=C["grey"], alpha=0.16, lw=0,
              label="measured \u03b1 range (six CRE-1-linked genes)")
    b.axhline(96.0, color=C["grey"], ls=":", lw=1)
    b.text(0.505, 101, "96 h window of panels a-c", fontsize=5.8, color=C["grey"])
    for strain, col, ls, lw, mk in (("D1", C["verm"], "-", 1.6, "o"),
                                    ("D2prime", C["black"], "--", 1.1, None)):
        d = P[(P.strain == strain) & (P.cre1 == "intact") & (P.tau == 3.0)].sort_values("alpha")
        fin = d[d.t_xyl90.notna()]
        b.plot(fin.alpha, fin.t_xyl90, color=col, ls=ls, lw=lw,
               marker=mk, ms=3, label=("D1" if strain == "D1" else "D2\u2032"))
        for a_ in d[d.t_xyl90.isna()].alpha:
            b.plot([a_], [CEIL], marker="^", ms=4, mfc="none", color=col, clip_on=False)
    chk = P[(P.cre1 == "intact") & (P.tau != 3.0) & (P.t_xyl90.notna())]
    b.scatter(chk.alpha, chk.t_xyl90, s=9, facecolor="none", edgecolor=C["sky"], lw=0.8, zorder=4,
              label="\u03c4 = 0 and 6 h (same outcome)")
    dk = P[(P.strain == "D2prime") & (P.cre1 == "deleted")]
    if len(dk) and pd.notna(dk.t_xyl90.iloc[0]):
        b.axhline(float(dk.t_xyl90.iloc[0]), color=C["blue"], lw=1.2)
        b.text(0.60, float(dk.t_xyl90.iloc[0]) + 30, "\u0394cre-1 (6.75 h)",
               fontsize=6, color=C["blue"])
    b.axvline(0.9715, color=C["verm"], ls="--", lw=1)
    b.text(0.9735, 130, "measured\nmedian 0.97", fontsize=6, color=C["verm"], ha="left", va="center")
    b.text(0.968, CEIL - 25, "\u25b3 (\u03b1 = 1.0) not within 480 h", fontsize=5.8, color=C["grey"], ha="right")
    b.set_xlim(0.50, 1.005); b.set_ylim(0, CEIL)
    b.set_xlabel("Repression strength \u03b1")
    b.set_ylabel("Time to consume 90%\nof the xylose (h)")
    b.legend(frameon=False, fontsize=5.8, loc="upper left", bbox_to_anchor=(0.0, 0.97))
    panel(b, "d", -0.085)
    save(fig, "Fig4_CCR_dFBA"); plt.close(fig)


# ---------------------------------------------------------------- Fig 5: validation panel
NAMES = {"NCU11353": "xyk-1", "NCU00891": "xyd-1", "NCU08384": "xr", "NCU01905": "sodh-1", "NCU00643": "ard-1", "NCU04510": "gcy-3",
         "NCU04442": "aep-3", "NCU04460": "gpu-1", "NCU08516": "aep-1", "NCU00575": "gki-2", "NCU02542": "emp-1", "NCU02734": "ccl-1", "NCU06142": "tal-2"}


def stagger_labels(a, pts, xoff=0.07, gap=0.075):
    pts = sorted(pts, key=lambda t: t[1]); last = -9
    for x, y, lab in pts:
        ly = max(y, last + gap); last = ly
        a.annotate(lab, (x, y), (x + xoff, ly), fontsize=6, va="center",
                   arrowprops=dict(arrowstyle="-", lw=0.4, color=C["grey"], shrinkA=0, shrinkB=2))


def fig5():
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1.0], hspace=0.5, wspace=0.55)
    L = pd.read_csv("li_quant_check.csv"); L = L[L.in_model]
    for k, (carbon, title) in enumerate([("Xylose", "D-xylose"), ("Glucose", "D-glucose"), ("Galactose", "D-galactose")]):
        a = fig.add_subplot(gs[0, k]); d = L[L.carbon == carbon].copy(); d["nm"] = d.gene.map(lambda g: NAMES.get(g, g[3:]))
        if carbon == "Glucose":
            d = d.sort_values("obs_ratio"); yy = np.arange(len(d))
            a.axvline(1.0, color=C["grey"], ls=":", lw=1); a.scatter(d.obs_ratio, yy, color=C["blue"], s=14, zorder=3)
            a.set_yticks(yy); a.set_yticklabels(d.nm, fontsize=5.6); a.set_xlabel("Measured (rel. WT)"); a.set_xlim(0.6, 1.2)
            a.text(1.01, len(d) - 0.2, "predicted = 1.0\nfor every gene", fontsize=6, color=C["grey"], va="top")
        else:
            a.plot([0, 1.15], [0, 1.15], color=C["grey"], lw=0.8, ls=":")
            a.scatter(d.pred_ratio, d.obs_ratio.clip(upper=1.3), s=22, color=C["blue"], zorder=3)
            stagger_labels(a, [(r.pred_ratio, min(r.obs_ratio, 1.3), r.nm) for _, r in d.iterrows()], xoff=0.12 if carbon == "Galactose" else 0.08)
            a.set_xlabel("Predicted (rel. WT)"); a.set_ylabel("Measured (rel. WT)")
            a.set_xlim(-0.1, 1.45); a.set_ylim(-0.12, 1.4)
        a.set_title(title, fontsize=8.5); panel(a, "abc"[k], -0.32)
    W = pd.read_csv("wu_alpha_results.csv"); W = W[W.in_dataset.fillna(False).astype(bool)]
    keep = ["NCU00821", "NCU05627", "NCU00891", "NCU01132", "NCU08114", "NCU02188", "NCU10021", "NCU04963"]
    lab = {"NCU00821": "NCU00821", "NCU05627": "xyt-1/ght-1", "NCU00891": "xdh-1", "NCU01132": "xat-1", "NCU08114": "cdt-2", "NCU02188": "lat-1", "NCU10021": "hgt-1", "NCU04963": "glt-1"}
    W = W[W.gene.isin(keep)].set_index("gene").loc[keep]
    d = fig.add_subplot(gs[1, 0:2]); yy = np.arange(len(W))[::-1]
    d.hlines(yy, W.alpha_lo, W.alpha_hi, color=C["blue"], lw=2); d.scatter(W.alpha, yy, color=C["blue"], zorder=3, s=20)
    d.axvline(0.972, color=C["verm"], ls="--", lw=1); d.text(0.9725, len(W) - 0.35, "median 0.97", color=C["verm"], fontsize=7, ha="left")
    d.set_yticks(yy); d.set_yticklabels([lab[g] for g in W.index]); d.set_xlim(0.6, 1.02); d.set_xlabel("Repression strength α (1 − sucrose / xylose expression)")
    panel(d, "d", -0.17)
    K = pd.read_csv("design_gene_knockout_status.csv")
    sel = ["NCU00629", "NCU09111", "NCU07807", "NCU04401", "NCU07483", "NCU03100", "NCU00087", "NCU00519"]
    nm = {"NCU00629": "PFK", "NCU09111": "G6PDH", "NCU07807": "fba-1", "NCU04401": "fba-2", "NCU07483": "frost", "NCU03100": "6PGDH", "NCU00087": "6PGL", "NCU00519": "RPE"}
    e = fig.add_subplot(gs[1, 2]); e.axis("off"); e.set_xlim(0, 1); e.set_ylim(0, len(sel) + 1)
    colmap = {"homokaryon_available": C["green"], "heterokaryon_only": C["orange"]}
    for i, g in enumerate(sel):
        r = K[K.gene == g].iloc[0]; col = colmap.get(r.knockout_status, C["grey"])
        y = len(sel) - i - 0.2
        e.add_patch(plt.Rectangle((0.42, y - 0.35), 0.56, 0.7, fc=col, ec="white"))
        e.text(0.38, y, nm[g], ha="right", va="center", fontsize=7.5)
        stt = "homokaryon" if col == C["green"] else "heterokaryon" if col == C["orange"] else "no strain"
        e.text(0.70, y, stt, ha="center", va="center", fontsize=6.5, color="white", fontweight="bold")
    e.text(0.5, len(sel) + 0.55, "Knockout recovery", ha="center", fontsize=8)
    e.text(-0.05, len(sel) + 0.9, "e", fontsize=11, fontweight="bold")
    save(fig, "Fig5_validation"); plt.close(fig)


if __name__ == "__main__":
    m = model()
    fig1(); print("fig1")
    res = fig2(m); print("fig2")
    fig3(m); print("fig3")
    fig4(); print("fig4")
    fig5(); print("fig5")
    pd.DataFrame({"resid": [0, 1, 2.5, 5, 7.5, 10, 15, 25, 50], "D1_sugar": res["D1"][0], "D1_nonsugar": res["D1"][1],
                  "D2p_sugar": res["D2'"][0], "D2p_nonsugar": res["D2'"][1]}).round(4).to_csv("manuscript/data/leak_curves_D1_D2prime.csv", index=False)
