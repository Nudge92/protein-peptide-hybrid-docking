#!/usr/bin/env python3
"""Plot the performance-comparison figures used in README.md.

This script was written for the public repository. It does NOT run any
prediction, docking or scoring: it only reads the result CSVs that are already
in `results/` and draws them. Every number it prints is re-derived from those
CSVs and checked against the value published in the reports; a mismatch raises
and nothing is written (fail loud, not quietly wrong).

Usage (from the repository root):
    python -I scripts/evaluation/60_plot_figures.py
    python -I scripts/evaluation/60_plot_figures.py --self-test   # see below

--self-test corrupts one input value in memory and confirms the consistency
check actually fires. A check that cannot fail is not a check.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
BENCH = ROOT / "results" / "benchmark_81_complexes"
HYB = ROOT / "results" / "hybrid_three_targets"
OUT = ROOT / "figures"

# ---------------------------------------------------------------- style -----
# Categorical slots in fixed order (never cycled). Light-mode palette.
C1, C2, C3 = "#257de0", "#f47230", "#00b894"   # blue, orange, aqua
INK, INK2, GRID = "#191919", "#666666", "#dcdcdc"

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 150,
    "savefig.bbox": "tight",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "axes.edgecolor": GRID,
    "axes.labelcolor": INK,
    "axes.titlecolor": INK,
    "text.color": INK,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "legend.frameon": False,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

TARGET_LABEL = {
    "mdm2p53": "MDM2–p53\n1YCR · α-helix",
    "36ou": "PSD-95 PDZ3–CRIPT\n36OU · extended",
    "8kdx": "Fyn SH3–tau\n8KDX · PPII",
}
TARGET_ORDER = ["mdm2p53", "36ou", "8kdx"]

# CAPRI DockQ class boundaries (DockQ 2.1.3)
CAPRI = [(0.23, "acceptable"), (0.49, "medium"), (0.80, "high")]

# the report counts a model improved/worsened only outside this DockQ dead band
# (scripts/evaluation/47_compare_methods.py:212-214)
DEAD_BAND = 0.01


def tidy(ax, ygrid=True):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if ygrid:
        ax.set_axisbelow(True)
        ax.yaxis.grid(True)
        ax.xaxis.grid(False)


def capri_bands(ax, x=1.005):
    for v, name in CAPRI:
        ax.axhline(v, color=GRID, lw=0.6, ls=(0, (4, 3)), zorder=0)
        ax.text(x, v, f" {name}", transform=ax.get_yaxis_transform(),
                va="center", ha="left", fontsize=7, color=INK2)


class CheckFailed(RuntimeError):
    pass


def check(name, got, want, tol=5e-4):
    """Re-derived value must match the value published in the reports."""
    if got is None or not np.isfinite(got) or abs(got - want) > tol:
        raise CheckFailed(f"{name}: re-derived {got!r} != published {want!r}")
    print(f"  ok  {name}: {got:.4f} == published {want}")


# ----------------------------------------------------------------- data -----
def load(corrupt=False):
    d = {}
    d["scales"] = pd.read_csv(BENCH / "20_dockq_three_scales.csv")
    d["g1"] = pd.read_csv(BENCH / "graph_data" / "g1_method_comparison.csv")
    d["conf_between"] = pd.read_csv(BENCH / "22_confidence_between_complexes.csv")
    d["g3"] = pd.read_csv(BENCH / "graph_data" / "g3_confidence_vs_dockq.csv")
    d["conf_within"] = pd.read_csv(BENCH / "22_confidence_within_complex.csv")
    d["headline"] = pd.read_csv(HYB / "48_headline_comparison.csv")
    d["selector"] = pd.read_csv(HYB / "48_selector_quality.csv")
    d["paired"] = pd.read_csv(HYB / "graph_data" / "g06_paired_before_after.csv")
    d["paired_change"] = pd.read_csv(HYB / "48_paired_hybrid_change.csv")
    d["conf_hyb"] = pd.read_csv(HYB / "graph_data" / "g08_confidence_vs_dockq.csv")
    if corrupt:  # --self-test: the check must notice this
        d["scales"].loc[d["scales"]["set"] == "postcutoff", "official_dockq"] += 0.25
    return d


# ------------------------------------------------------------- figure 1 -----
def fig1_cofolding_vs_docking(d):
    """Paired per-complex comparison, BOTH arms on the in-house scale.

    The physics-docking arm was only ever scored on the in-house scale, so this
    is the only apples-to-apples pairing available (the project's own table
    mixes scales and says so).
    """
    # co-folding, in-house scale: straight from the scoring table (g1 only carries
    # the in-house co-folding rows for set49, so use the source CSV for both sets)
    cof_all = d["scales"][["set", "pdb_id", "inhouse_dockq"]]
    g = d["g1"]
    g = g[(g["scale"] == "in-house") & (g.method == "smina docking (blind)")]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=True)
    # published paired medians, in-house scale
    # (results/benchmark_81_complexes/21_cofolding_vs_docking_by_scale.csv)
    want = {"set49": (44, 0.9469, 0.2403), "postcutoff": (25, 0.6119, 0.0913)}
    for ax, st, title in zip(axes, ("set49", "postcutoff"),
                             ("set49 — inside the training window\n(1991–2019)",
                              "post-cutoff — after 2023-06-01\n(2023-06-28 … 2026-11-04)")):
        cof = cof_all[cof_all["set"] == st].set_index("pdb_id").inhouse_dockq
        doc = g[g["set"] == st].set_index("pdb_id").dockq
        ids = sorted(set(cof.index) & set(doc.index))
        a, b = cof[ids].to_numpy(float), doc[ids].to_numpy(float)
        keep = np.isfinite(a) & np.isfinite(b)
        a, b = a[keep], b[keep]
        for ya, yb in zip(a, b):
            ax.plot([0, 1], [ya, yb], color=GRID, lw=0.7, zorder=1)
        ax.scatter(np.zeros_like(a), a, s=26, color=C1, zorder=3,
                   edgecolor="white", linewidth=0.8)
        ax.scatter(np.ones_like(b), b, s=26, color=C2, zorder=3,
                   edgecolor="white", linewidth=0.8)
        for x, y, col in ((0, np.median(a), C1), (1, np.median(b), C2)):
            ax.plot([x - 0.17, x + 0.17], [y, y], color=col, lw=2.4, zorder=4)
            ax.annotate(f"median {y:.3f}", (x, y), xytext=(0, 9),
                        textcoords="offset points", ha="center",
                        fontsize=8, fontweight="bold", color=col)
        ax.set_xlim(-0.45, 1.45)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Boltz-2\nco-folding\n(sequence only)",
                            "smina docking\n(blind)"])
        ax.set_title(f"{title}\nn = {len(a)} paired complexes", fontsize=9)
        tidy(ax)
        n_want, cof_want, doc_want = want[st]
        check(f"fig1 {st} n_paired", float(len(a)), float(n_want), tol=0.0)
        check(f"fig1 {st} co-folding median (in-house)", float(np.median(a)), cof_want)
        check(f"fig1 {st} docking median (in-house)", float(np.median(b)), doc_want)
    axes[0].set_ylabel("DockQ  (in-house scale, CA 5 Å)")
    axes[0].set_ylim(0, 1.0)
    capri_bands(axes[1])
    fig.suptitle("AI co-folding beats physics docking on both sets —\nbut it was given less information",
                 fontsize=10.5, fontweight="bold", y=1.19)
    fig.text(0.5, -0.20,
             "Paired per complex (Wilcoxon p = 3.5e-11 set49, 9.6e-05 post-cutoff). "
             "Both arms scored on the in-house scale, the only scale the docking arm has.\n"
             "Source: results/benchmark_81_complexes/graph_data/g1_method_comparison.csv",
             ha="center", fontsize=7.5, color=INK2)
    fig.savefig(OUT / "fig1_cofolding_vs_docking.png")
    plt.close(fig)


# ------------------------------------------------------------- figure 2 -----
def fig2_dockq_by_set(d):
    s = d["scales"]
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    rng = np.random.default_rng(0)
    groups = [("set49", "set49\n1991–2019\n(in training window)", C1),
              ("postcutoff", "post-cutoff\n2023-06-28 … 2026-11-04\n(after training cutoff)", C2)]
    meds = {}
    for i, (st, lab, col) in enumerate(groups):
        v = s.loc[s["set"] == st, "official_dockq"].dropna().to_numpy(float)
        meds[st] = float(np.median(v))
        x = i + rng.uniform(-0.13, 0.13, len(v))
        ax.scatter(x, v, s=24, color=col, alpha=0.75, zorder=3,
                   edgecolor="white", linewidth=0.7)
        ax.plot([i - 0.22, i + 0.22], [meds[st]] * 2, color=col, lw=2.6, zorder=4)
        ax.annotate(f"median {meds[st]:.3f}\nn = {len(v)}", (i, meds[st]),
                    xytext=(26, 0), textcoords="offset points", va="center",
                    fontsize=8.5, fontweight="bold", color=col)
    # the clean subset of the post-cutoff set
    ax.plot([1 - 0.22, 1 + 0.22], [0.793] * 2, color=INK2, lw=1.6,
            ls=(0, (3, 2)), zorder=4)
    ax.annotate("0.793  clean subset (n = 16)\nno non-standard residue dropped",
                (1, 0.793), xytext=(26, -22), textcoords="offset points",
                fontsize=7.5, color=INK2)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([g[1] for g in groups])
    ax.set_xlim(-0.5, 1.9)
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("DockQ  (official DockQ 2.1.3)")
    ax.set_title("Boltz-2 accuracy inside vs after the training window", loc="left")
    tidy(ax)
    capri_bands(ax)
    check("fig2 set49 median (official)", meds["set49"], 0.9295)
    check("fig2 post-cutoff median (official)", meds["postcutoff"], 0.7590)
    fig.text(0.5, -0.17,
             "One model per complex, 81 complexes collected / 78 scored. The two medians are NOT "
             "statistically distinguishable\n(difference +0.032, 95% CI [−0.072, +0.201], cluster-level). "
             "14 of the 30 post-cutoff complexes were scored after losing\npeptide residues to a "
             "standard-amino-acid filter — report 0.759 and 0.793 together.\n"
             "Source: results/benchmark_81_complexes/20_dockq_three_scales.csv",
             ha="center", fontsize=7.5, color=INK2)
    fig.savefig(OUT / "fig2_dockq_by_set.png")
    plt.close(fig)


# ------------------------------------------------------------- figure 3 -----
def fig3_confidence_vs_dockq(d):
    """The central honest result: confidence ranks TARGETS, not MODELS."""
    g3 = d["g3"]
    bet = g3[(g3.metric == "ipTM") & (g3.scale == "official DockQ 2.1.3")]
    bet = bet.dropna(subset=["confidence_value", "dockq"])
    rho_b = float(spearmanr(bet.confidence_value, bet.dockq)[0])

    hyb = d["conf_hyb"]
    within = hyb[hyb.target == "8kdx"]          # 15 models of ONE complex
    rho_w = float(spearmanr(within.iptm, within.dockq)[0])
    rho_other = {t: float(spearmanr(s.iptm, s.dockq)[0])
                 for t, s in hyb.groupby("target") if t != "8kdx"}

    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.5))
    ax = axes[0]
    ax.scatter(bet.confidence_value, bet.dockq, s=26, color=C1, alpha=0.8,
               edgecolor="white", linewidth=0.7, zorder=3)
    ax.set_title("Between complexes: it works", loc="left")
    ax.set_xlabel("ipTM  (Boltz-2 self-reported confidence)")
    ax.set_ylabel("DockQ  (official DockQ 2.1.3)")
    ax.annotate(f"Spearman ρ = {rho_b:.3f}\n95% CI [0.630, 0.855]\nn = {len(bet)} complexes",
                (0.03, 0.97), xycoords="axes fraction", va="top", fontsize=8.5,
                fontweight="bold", color=C1)
    tidy(ax)

    ax = axes[1]
    ax.scatter(within.iptm, within.dockq, s=34, color=C2, alpha=0.85,
               edgecolor="white", linewidth=0.8, zorder=3)
    ax.set_title("Within one complex: it runs backwards", loc="left")
    ax.set_xlabel("ipTM  (15 models of Fyn SH3–tau)")
    ax.set_ylabel("DockQ")
    ax.annotate(f"Spearman ρ = {rho_w:.3f}\nn = {len(within)} models of 8KDX\n"
                "ipTM picked rank 13 / 15  →  DockQ 0.176\n"
                "HADDOCK score picked   →  DockQ 0.692",
                (0.97, 0.97), xycoords="axes fraction", va="top", ha="right",
                fontsize=8.5, fontweight="bold", color=C2)
    best = within.loc[within.dockq.idxmax()]
    picked = within.loc[within.iptm.idxmax()]
    for pt, txt, dy in ((best, "best model", 12), (picked, "ipTM's pick", -16)):
        ax.annotate(txt, (pt.iptm, pt.dockq), xytext=(0, dy),
                    textcoords="offset points", ha="center", fontsize=7.5,
                    color=INK2)
    tidy(ax)
    for a in axes:
        a.set_ylim(0, 1.0)
    fig.suptitle("Confidence tells you which target is solvable, not which model to pick",
                 fontsize=10.5, fontweight="bold", y=1.02)
    fig.text(0.5, -0.22,
             "Left: one model per complex across the 81-complex benchmark. "
             "Right: 15 models (3 seeds × 5 diffusion samples) of a single complex.\n"
             f"The other two hybrid targets give ρ = {rho_other['mdm2p53']:+.3f} (MDM2–p53) and "
             f"{rho_other['36ou']:+.3f} (36OU, but across a DockQ range of only 0.02).\n"
             "Interface pLDDT is slightly better than ipTM between complexes "
             "(ρ 0.798 vs 0.762) but the difference is not distinguishable (95% CI of Δρ includes 0).\n"
             "Source: results/benchmark_81_complexes/graph_data/g3_confidence_vs_dockq.csv · "
             "results/hybrid_three_targets/graph_data/g08_confidence_vs_dockq.csv",
             ha="center", fontsize=7.5, color=INK2)
    check("fig3 between-complex ipTM rho (official)", float(rho_b), 0.762, tol=5e-4)
    fig.savefig(OUT / "fig3_confidence_vs_dockq.png")
    plt.close(fig)


# ------------------------------------------------------------- figure 4 -----
def fig4_method_comparison(d):
    h = d["headline"]
    sel = {"A_haddock3_final": ("A  physics (HADDOCK3)\nbinding site GIVEN", C1),
           "B_boltz2": ("B  AI co-folding (Boltz-2)\nsequence only", C2),
           "C_C2b": ("C  hybrid (Boltz-2 → HADDOCK3)\ninherits B's pose", C3)}
    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    w = 0.26
    xs = np.arange(len(TARGET_ORDER))
    for j, (m, (lab, col)) in enumerate(sel.items()):
        off = (j - 1) * w
        vals, oracle = [], []
        for t in TARGET_ORDER:
            r = h[(h.target == t) & (h.method == m)].iloc[0]
            vals.append(float(r.top_ranked_dockq))
            oracle.append(float(r.best_of_n_dockq_ORACLE))
        ax.bar(xs + off, vals, w * 0.9, color=col, label=lab, zorder=3)
        for x, v, o in zip(xs + off, vals, oracle):
            ax.annotate(f"{v:.3f}", (x, v), xytext=(0, 3), textcoords="offset points",
                        ha="center", fontsize=8, fontweight="bold", color=INK)
            ax.plot([x - w * 0.45, x + w * 0.45], [o, o], color=INK2, lw=1.2,
                    ls=(0, (2, 1.6)), zorder=4)
    ax.plot([], [], color=INK2, lw=1.2, ls=(0, (2, 1.6)),
            label="best-of-N  (ORACLE — needs the answer key)")
    ax.set_xticks(xs)
    ax.set_xticklabels([TARGET_LABEL[t] for t in TARGET_ORDER])
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("DockQ of the model each method picked itself")
    ax.set_title("Three targets, three methods — the number you could actually use", loc="left")
    tidy(ax)
    capri_bands(ax)
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.17), ncol=2)
    fig.text(0.5, -0.33,
             "Solid bar = top-ranked model under each method's OWN score (usable). "
             "Dashed line = best of all its models (oracle, not usable).\n"
             "Method A was given the crystal binding site and still lost; Method B got sequences only. "
             "This is NOT a fair-information comparison —\nthe asymmetry runs against B, so it does not "
             "weaken B's win. Three targets is three cases, not a benchmark.\n"
             "Source: results/hybrid_three_targets/48_headline_comparison.csv",
             ha="center", fontsize=7.5, color=INK2)
    fig.savefig(OUT / "fig4_method_comparison.png")
    plt.close(fig)


# ------------------------------------------------------------- figure 5 -----
def fig5_selector_rank(d):
    s = d["selector"]
    arms = {"B_boltz2": ("ipTM  (Boltz-2 confidence)", C2),
            "C_C1": ("HADDOCK score  (hybrid C1)", C1),
            "C_C2b": ("HADDOCK score  (hybrid C2b)", C3)}
    fig, ax = plt.subplots(figsize=(7.0, 3.8))
    w = 0.26
    xs = np.arange(len(TARGET_ORDER))
    for j, (m, (lab, col)) in enumerate(arms.items()):
        off = (j - 1) * w
        vals = [int(s[(s.target == t) & (s.method == m)].iloc[0].rank_of_best)
                for t in TARGET_ORDER]
        ax.bar(xs + off, vals, w * 0.9, color=col, label=lab, zorder=3)
        for x, v in zip(xs + off, vals):
            ax.annotate(str(v), (x, v), xytext=(0, 3), textcoords="offset points",
                        ha="center", fontsize=8.5, fontweight="bold", color=INK)
    ax.axhline(1, color=INK2, lw=1.0)
    ax.annotate("1 = the score put the best model first (perfect)", (0.01, 1),
                xycoords=("axes fraction", "data"), xytext=(0, 5),
                textcoords="offset points", fontsize=7.5, color=INK2)
    ax.set_xticks(xs)
    ax.set_xticklabels([TARGET_LABEL[t] for t in TARGET_ORDER])
    ax.set_ylim(0, 16)
    ax.set_yticks([1, 5, 10, 15])
    ax.set_ylabel("rank the score gave the truly best model\n(of 15 — lower is better)")
    ax.set_title("What the hybrid is actually for: an independent model selector", loc="left")
    tidy(ax)
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.16), ncol=1)
    fig.text(0.5, -0.36,
             "ipTM put the best model near LAST on 2 of 3 targets (15/15 and 13/15). "
             "The physics score — which never saw the training data —\nput it 1st or 2nd on all three "
             "for arm C1. It is not consistent: C2b failed on 36OU (14/15). n = 3 targets is a trend, not a law.\n"
             "Source: results/hybrid_three_targets/48_selector_quality.csv",
             ha="center", fontsize=7.5, color=INK2)
    for t, m, want in (("8kdx", "B_boltz2", 13), ("8kdx", "C_C2b", 1),
                       ("mdm2p53", "B_boltz2", 15)):
        got = int(s[(s.target == t) & (s.method == m)].iloc[0].rank_of_best)
        check(f"fig5 rank_of_best {t}/{m}", float(got), float(want), tol=0.0)
    fig.savefig(OUT / "fig5_selector_rank.png")
    plt.close(fig)


# ------------------------------------------------------------- figure 6 -----
def fig6_paired_refinement(d):
    p = d["paired"]
    chg = d["paired_change"]
    fig, axes = plt.subplots(2, 3, figsize=(7.6, 5.2), sharex=True, sharey=True)
    for col, t in enumerate(TARGET_ORDER):
        for row, (arm, label, c) in enumerate(
                (("C_C1", "C1  energy minimisation only", C1),
                 ("C_C2b", "C2b  + semi-flexible, prediction-derived restraints", C3))):
            ax = axes[row][col]
            sub = p[(p.target == t) & (p.arm == arm)]
            ax.plot([0, 1], [0, 1], color=GRID, lw=0.9, zorder=1)
            # Same ±0.01 DockQ dead band the report uses
            # (47_compare_methods.py:212-214) — otherwise the counts drawn here
            # would contradict 48_paired_hybrid_change.csv.
            # Recompute delta as after-before instead of reading the rounded
            # `delta` column: one MDM2–p53 C2b model sits EXACTLY on the +0.010
            # boundary, and the report's float path (0.710-0.700 = 0.0100000...09)
            # puts it just outside the band while the rounded column puts it
            # just inside. Recomputing reproduces the published counts 6/6.
            delta = sub.dockq_after - sub.dockq_before
            worse = delta < -DEAD_BAND
            same = delta.abs() <= DEAD_BAND
            better = delta > DEAD_BAND
            ax.scatter(sub.dockq_before[~worse], sub.dockq_after[~worse], s=26,
                       color=c, edgecolor="white", linewidth=0.7, zorder=3,
                       label=f"improved / unchanged (|Δ| ≤ {DEAD_BAND})")
            ax.scatter(sub.dockq_before[worse], sub.dockq_after[worse], s=26,
                       color="none", edgecolor=c, linewidth=1.1, zorder=3,
                       label=f"got worse (Δ < −{DEAD_BAND})")
            n_i, n_w, n_u = int(better.sum()), int(worse.sum()), int(same.sum())
            ax.set_title(f"{t} · {arm.replace('C_', '')}\nΔ median {delta.median():+.3f}"
                         f"   ({n_i}↑ {n_w}↓ {n_u}=)", fontsize=8.5)
            pub = chg[(chg.target == t) & (chg.arm == arm)].iloc[0]
            for nm, got, want in (("improved", n_i, pub.n_improved),
                                  ("worsened", n_w, pub.n_worsened),
                                  ("unchanged", n_u, pub.n_unchanged)):
                check(f"fig6 {t}/{arm} n_{nm}", float(got), float(int(want)), tol=0.0)
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1)
            tidy(ax, ygrid=False)
            ax.grid(True, lw=0.5)
    for ax in axes[1]:
        ax.set_xlabel("DockQ before refinement")
    for row in axes:
        row[0].set_ylabel("DockQ after refinement")
    h, l = axes[0][0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.045), ncol=2)
    fig.suptitle("Refinement does not clean up a good pose — it pulls everything toward the mean",
                 fontsize=10.5, fontweight="bold", y=1.0)
    fig.text(0.5, -0.22,
             "90 paired runs, matched by ABSOLUTE model path (model_0.cif exists in every seed "
             "directory, so the filename is not a key).\n"
             "⚠ MIXED SCALES: `before` is official DockQ 2.1.3 (interface 10 Å), `after` is HADDOCK3's own "
             "caprieval (interface 5 Å). On the 34\nstructures scored both ways the median difference is "
             "+0.001 (95% limits [−0.016, +0.031]) but it is target-dependent: +0.024 on MDM2–p53.\n"
             "Re-scored on ONE scale, the MDM2–p53 C2b sign flips (−0.018 → +0.009) on the n = 5 that "
             "survived on disk. 36OU stays negative.\n"
             "Source: results/hybrid_three_targets/graph_data/g06_paired_before_after.csv",
             ha="center", fontsize=7.5, color=INK2)
    fig.savefig(OUT / "fig6_paired_refinement.png")
    plt.close(fig)


# ------------------------------------------------------------------ main ----
FIGS = [fig1_cofolding_vs_docking, fig2_dockq_by_set, fig3_confidence_vs_dockq,
        fig4_method_comparison, fig5_selector_rank, fig6_paired_refinement]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true",
                    help="corrupt an input and confirm the consistency check fires")
    a = ap.parse_args()

    if a.self_test:
        print("self-test: post-cutoff DockQ shifted by +0.25 in memory; "
              "fig2's check must fail")
        try:
            fig2_dockq_by_set(load(corrupt=True))
        except CheckFailed as e:
            print(f"PASS — check fired: {e}")
            return 0
        print("FAIL — the check did not fire. It is not a check.")
        return 1

    OUT.mkdir(parents=True, exist_ok=True)
    d = load()
    for f in FIGS:
        print(f"{f.__name__}:")
        f(d)
    print(f"\n{len(FIGS)} figures written to {OUT.relative_to(ROOT)}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
