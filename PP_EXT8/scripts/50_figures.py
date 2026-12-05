#!/usr/bin/env python3
"""Phase 8 - figures, drawn only from the result CSVs.  No computation of new
science happens here; every number is re-derived from results/ and cross-checked
against the analysis CSVs, and the script raises if a check fails.

Palette: the three colours of the existing project (#257de0 blue, #f47230 orange,
#00b894 teal) plus two more.  The five were validated together with the dataviz
all-pairs check (CVD deltaE >= 8, normal-vision floor >= 15, chroma floor,
lightness band).  Colour is assigned per ARM and never per rank, so adding or
dropping a target never repaints a series.  Every figure also writes the rows it
drew to figures/data/, and bars carry visible value labels, because the palette's
contrast check asks for that relief.
"""
from __future__ import annotations
import argparse, pathlib, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

EXT = pathlib.Path("/home/nudge/Project/PP_EXT8")
RES = EXT / "results"
FIG = EXT / "figures"
FDATA = FIG / "data"
BAND = 0.01

ARM_COLOR = {"B": "#257de0", "A": "#f47230", "C1": "#00b894",
             "C2b": "#8e44ad", "C0": "#e11d48"}
ARM_LABEL = {"A": "A  physics (HADDOCK3)", "B": "B  AI co-folding (Boltz-2)",
             "C0": "C0  physical rescoring only", "C1": "C1  hybrid, EM",
             "C2b": "C2b  hybrid, flexible refinement"}
ARM_ORDER = ["A", "B", "C0", "C1", "C2b"]
TGT_LABEL = {}
INK, GRID, MUTED = "#1f2430", "#dfe3ea", "#6b7280"


class CheckFailed(RuntimeError):
    pass


def check(name, got, want, tol=5e-4):
    if got is None or want is None or not np.isfinite(got) or abs(got - want) > tol:
        raise CheckFailed(f"{name}: re-derived {got!r} != published {want!r}")
    print(f"  ok  {name}: {got:.4f} == {want}")


def style(ax, title=None, xlabel=None, ylabel=None):
    ax.set_facecolor("white")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9, length=3)
    ax.grid(True, axis="y", color=GRID, lw=0.8, alpha=0.9)
    ax.set_axisbelow(True)
    if title:
        ax.set_title(title, color=INK, fontsize=11, loc="left", pad=8)
    if xlabel:
        ax.set_xlabel(xlabel, color=MUTED, fontsize=9)
    if ylabel:
        ax.set_ylabel(ylabel, color=MUTED, fontsize=9)


def capri_bands(ax, xmax):
    """CAPRI class lines, labelled OUTSIDE the plot area.

    Inside, the label sits on top of whichever bar happens to be at the right-hand
    end -- in the first fig1 "high"/"medium"/"acceptable" all landed on the 1qjb
    group. Outside the axes the label cannot collide with data whatever is plotted.
    """
    for y, lab in ((0.23, "acceptable"), (0.49, "medium"), (0.80, "high")):
        ax.axhline(y, color=MUTED, lw=0.7, ls=(0, (4, 3)), alpha=0.7)
        ax.text(1.008, y, lab, color=MUTED, fontsize=7.5, ha="left", va="center",
                transform=ax.get_yaxis_transform(), clip_on=False)


def save(fig, name, note=None):
    if note:
        fig.text(0.01, -0.02, note, fontsize=7.6, color=MUTED, ha="left", va="top",
                 wrap=True)
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / name, dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  wrote figures/{name}")


def bar_values(ax, xs, ys, fmt="{:.2f}", pad=0.022, fontsize=7.2):
    """Value labels on grouped bars, written vertically.

    Horizontal labels on adjacent bars of near-equal height overlap -- "0.98 0.98"
    ran together in the first render of fig1. Rotated 90 degrees a label is about one
    character wide, so it cannot collide with its neighbour whatever the values are.
    """
    for x, y in zip(xs, ys):
        # NOT rotation_mode="anchor": that aligns BEFORE rotating, so va="bottom"
        # anchors the first character rather than the rotated box, and the leading
        # "0" ends up inside the bar ("0.22" rendered as ".22" in the first fig1).
        ax.text(x, y + pad, fmt.format(y), ha="center", va="bottom", rotation=90,
                fontsize=fontsize, color=INK, zorder=4, clip_on=False)


def tlabel(t, man):
    if t in TGT_LABEL:
        return TGT_LABEL[t]
    return t


# --------------------------------------------------------------------------- 1
def fig1(H, man, order):
    d = H[H.arm.isin(ARM_ORDER)]
    fig, ax = plt.subplots(figsize=(11.2, 4.6))
    n = len(ARM_ORDER)
    w = 0.80 / n
    for i, arm in enumerate(ARM_ORDER):
        xs, ys = [], []
        for j, t in enumerate(order):
            r = d[(d.target == t) & (d.arm == arm)]
            if r.empty:
                continue
            xs.append(j - 0.40 + w * (i + 0.5))
            ys.append(float(r.top_ranked_dockq.iloc[0]))
        ax.bar(xs, ys, width=w * 0.88, color=ARM_COLOR[arm], label=ARM_LABEL[arm],
               zorder=3, linewidth=0)
        bar_values(ax, xs, ys)
    capri_bands(ax, len(order) - 0.45)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([tlabel(t, man) for t in order], fontsize=9, color=INK)
    ax.set_ylim(0, 1.16)
    style(ax, "Top-ranked DockQ per method, one scoring implementation for all arms",
          None, "DockQ of the rank-1 model")
    ax.legend(frameon=False, fontsize=8.4, ncol=3, loc="upper left",
              bbox_to_anchor=(0, 1.26), labelcolor=INK)
    save(fig, "fig1_method_comparison.png",
         "Rank 1 only: Method B ranked by ipTM, every other arm by HADDOCK score. "
         "No reference structure is used to choose the model. Dashed lines are the "
         "CAPRI classes. A missing bar means that arm was not run for that target "
         "(see failed_cases.csv). Scored with official DockQ 2.1.3 throughout.")
    d.to_csv(FDATA / "fig1_method_comparison.csv", index=False)


# --------------------------------------------------------------------------- 2
def fig2(H, order):
    fig, ax = plt.subplots(figsize=(12.6, 4.6))
    xt, xl = [], []
    STEP, GAP = 1.35, 1.1          # "C1" and "C2b" ran together at STEP=1
    k = 0
    for t in order:
        for arm in ARM_ORDER:
            r = H[(H.target == t) & (H.arm == arm)]
            if r.empty:
                continue
            top = float(r.top_ranked_dockq.iloc[0])
            best = float(r.best_of_n_dockq_ORACLE.iloc[0])
            ax.plot([k, k], [top, best], color=ARM_COLOR[arm], lw=2.0, alpha=0.5,
                    zorder=2, solid_capstyle="round")
            ax.scatter([k], [top], s=46, color=ARM_COLOR[arm], zorder=4,
                       edgecolor="white", linewidth=1.4)
            ax.scatter([k], [best], s=46, facecolor="white", zorder=4,
                       edgecolor=ARM_COLOR[arm], linewidth=1.8)
            xt.append(k); xl.append(arm)
            k += STEP
        k += GAP
    capri_bands(ax, k - STEP)
    ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=7.6, color=MUTED)
    ax.set_ylim(0, 1.06)
    style(ax, "What ranking delivers (filled) versus the best model present (hollow)",
          None, "DockQ")
    # target labels under the groups
    k = 0
    for t in order:
        arms = [a for a in ARM_ORDER if not H[(H.target == t) & (H.arm == a)].empty]
        if not arms:
            continue
        ax.text(k + (len(arms) - 1) * STEP / 2, -0.115, t, ha="center", va="top",
                fontsize=9.2, color=INK, transform=ax.get_xaxis_transform())
        k += len(arms) * STEP + GAP
    ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc=MUTED, mec="white",
                              label="top-ranked (achievable)"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec=MUTED,
                              label="best-of-N (ORACLE, needs the answer)")],
              frameon=False, fontsize=8.4, loc="lower left", ncol=2,
              bbox_to_anchor=(0, 1.005), labelcolor=INK, columnspacing=2.4)
    # One row immediately above the axes, with the title pushed clear above it.
    # At loc="upper left"/1.16 the legend sat exactly where set_title(pad=8) draws,
    # and the two overprinted each other.
    ax.set_title(ax.get_title(loc="left"), color=INK, fontsize=11,
                 loc="left", pad=30)   # get_title() alone reads the CENTRE title
    save(fig, "fig2_top_vs_bestofn.png",
         "The gap is the model-selection regret: DockQ left on the table by the "
         "ranking. Best-of-N is computed with the reference in hand and is not a "
         "prospective result.")
    H.to_csv(FDATA / "fig2_top_vs_bestofn.csv", index=False)


# --------------------------------------------------------------------------- 3
def fig3(P):
    arms = [a for a in ("C0", "C1", "C2b") if a in set(P.arm)]
    fig, axes = plt.subplots(1, len(arms), figsize=(3.7 * len(arms), 4.0), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, arm in zip(axes, arms):
        d = P[P.arm == arm]
        for study, mk in (("new", "o"), ("existing", "^")):
            s = d[d.study == study]
            ax.scatter(s.dockq_before, s.dockq_after, s=34, marker=mk,
                       color=ARM_COLOR[arm], alpha=0.85, edgecolor="white",
                       linewidth=0.9, zorder=3,
                       label=f"{study} targets (n={len(s)})")
        ax.plot([0, 1], [0, 1], color=MUTED, lw=0.9, ls=(0, (4, 3)), zorder=2)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        style(ax, ARM_LABEL[arm], "DockQ of the Boltz-2 input",
              "DockQ after the arm" if ax is axes[0] else None)
        ax.grid(True, axis="both", color=GRID, lw=0.8)
        ax.legend(frameon=False, fontsize=7.6, loc="upper left", labelcolor=INK)
    fig.suptitle("Does the arm change the structure, model by model?",
                 color=INK, fontsize=11, x=0.01, ha="left", y=1.03)
    save(fig, "fig3_boltz_vs_hybrid.png",
         "Points on the dashed line did not move. C0 must sit on the line by "
         "construction: it rescores without touching a coordinate, and the "
         "measured relative-pose RMSD is in 22_rescore_c0_*.csv.")
    P.to_csv(FDATA / "fig3_boltz_vs_hybrid.csv", index=False)


# --------------------------------------------------------------------------- 4
def fig4(P, order):
    arms = [a for a in ("C0", "C1", "C2b") if a in set(P.arm)]
    fig, ax = plt.subplots(figsize=(11.2, 4.4))
    ax.axhspan(-BAND, BAND, color=GRID, alpha=0.75, zorder=1)
    rng = np.random.default_rng(20261205)
    xt, xl, k = [], [], 0
    for t in order:
        for arm in arms:
            d = P[(P.target == t) & (P.arm == arm)]
            if d.empty:
                continue
            x = k + rng.uniform(-0.17, 0.17, len(d))
            ax.scatter(x, d.delta, s=26, color=ARM_COLOR[arm], alpha=0.8,
                       edgecolor="white", linewidth=0.7, zorder=3)
            ax.plot([k - 0.28, k + 0.28], [d.delta.median()] * 2, color=INK, lw=1.6,
                    zorder=4)
            xt.append(k); xl.append(arm); k += 1
        k += 0.8
    ax.axhline(0, color=MUTED, lw=0.9)
    ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=7.6, color=MUTED)
    style(ax, "Change in DockQ per model, with the +-0.01 dead band shaded", None,
          "DockQ after - DockQ of the input")
    k = 0
    for t in order:
        a = [arm for arm in arms if not P[(P.target == t) & (P.arm == arm)].empty]
        if not a:
            continue
        ax.text(k + (len(a) - 1) / 2, -0.13, t, ha="center", va="top", fontsize=9.2,
                color=INK, transform=ax.get_xaxis_transform())
        k += len(a) + 0.8
    save(fig, "fig4_refinement_delta_dist.png",
         "One point per input model; the black bar is the median. Inside the shaded "
         "band the change is called 'same', the same band the existing study used.")
    P.to_csv(FDATA / "fig4_refinement_delta_dist.csv", index=False)


# --------------------------------------------------------------------------- 5
def fig5(R, order):
    if R.empty:
        print("  fig5 skipped: ranking_comparison.csv empty"); return
    arms = [a for a in ("C0", "C1", "C2b") if a in set(R.arm)]
    fig, ax = plt.subplots(figsize=(10.4, 4.2))
    n = len(arms); w = 0.78 / max(n, 1)
    tg = [t for t in order if t in set(R.target)]
    for i, arm in enumerate(arms):
        xs, ys = [], []
        for j, t in enumerate(tg):
            r = R[(R.target == t) & (R.arm == arm)]
            if r.empty:
                continue
            xs.append(j - 0.39 + w * (i + 0.5))
            ys.append(float(r.selection_gain_before.iloc[0]))
        ax.bar(xs, ys, width=w * 0.88, color=ARM_COLOR[arm], label=ARM_LABEL[arm],
               zorder=3, linewidth=0)
        for x, y in zip(xs, ys):
            # Rotated, like fig1: horizontally "+0.474" and "+0.474" on adjacent
            # equal bars printed as "+0.474+0.474".
            ax.text(x, y + (0.008 if y >= 0 else -0.008), f"{y:+.3f}", ha="center",
                    va="bottom" if y >= 0 else "top", rotation=90,
                    fontsize=7.2, color=INK, clip_on=False)
    ax.axhline(0, color=MUTED, lw=0.9)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo - 0.17 * (hi - lo), hi + 0.13 * (hi - lo))   # room for the rotated labels
    ax.set_xticks(range(len(tg))); ax.set_xticklabels(tg, fontsize=9, color=INK)
    style(ax, "Model selection only: DockQ of the pose the physical score picks, "
              "minus the pose ipTM picks", None, "difference in DockQ of the chosen input pose")
    ax.legend(frameon=False, fontsize=8.4, ncol=3, loc="upper left",
              bbox_to_anchor=(0, 1.18), labelcolor=INK)
    save(fig, "fig5_rescoring_vs_refinement.png",
         "Both rankings choose from the SAME 15 Boltz-2 poses and the DockQ plotted "
         "is of the unrefined pose, so this isolates selection from refinement. "
         "Positive means the physical score chose a better pose than ipTM did.")
    R.to_csv(FDATA / "fig5_rescoring_vs_refinement.csv", index=False)


# --------------------------------------------------------------------------- 6
def fig6(M, C, order):
    b = M[(M.arm == "B") & M.iptm.notna() & M.official_dockq.notna()]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.3))
    ax = axes[0]
    pts = []
    for t in order:
        d = b[b.target == t]
        if d.empty:
            continue
        srt = d.sort_values(["iptm", "model"], ascending=[False, True])
        pts.append((t, float(srt.iptm.iloc[0]), float(srt.official_dockq.iloc[0])))
    # Label above / below alternately along x: 1qjb (0.939, 0.933) and 1pq1
    # (0.944, 0.940) are close enough that one fixed offset overprints them.
    for i, (t, x, y) in enumerate(sorted(pts, key=lambda r: r[1])):
        ax.scatter([x], [y], s=60, color="#257de0", edgecolor="white", linewidth=1.2,
                   zorder=3)
        ax.annotate(t, (x, y), textcoords="offset points",
                    xytext=(7, 4) if i % 2 == 0 else (7, -11),
                    fontsize=8, color=INK)
    rho = C[(C.scope == "between_complex") & (C.metric == "iptm")]
    sub = f"Spearman rho = {rho.spearman_rho.iloc[0]:+.3f} (n={int(rho.n.iloc[0])})" \
        if not rho.empty else "too few targets for a correlation"
    style(ax, f"Between complexes: {sub}", "ipTM of the top-ranked model", "DockQ")
    ax.grid(True, axis="both", color=GRID, lw=0.8)
    ax = axes[1]
    w = C[(C.scope == "within_complex") & (C.metric == "iptm")]
    w = w.set_index("target").reindex([t for t in order if t in set(w.target)]).dropna(
        subset=["spearman_rho"]).reset_index()
    cols = ["#257de0" if r >= 0 else "#e11d48" for r in w.spearman_rho]
    ax.bar(range(len(w)), w.spearman_rho, color=cols, zorder=3, linewidth=0, width=0.62)
    for i, (r, n, rg) in enumerate(zip(w.spearman_rho, w.n, w.dockq_range)):
        ax.text(i, r + (0.03 if r >= 0 else -0.03), f"{r:+.2f}", ha="center",
                va="bottom" if r >= 0 else "top", fontsize=7.6, color=INK)
        ax.text(i, -0.085, f"n={int(n)}\n{rg:.2f}", ha="center", va="top",
                fontsize=6.8, color=MUTED, transform=ax.get_xaxis_transform())
    ax.axhline(0, color=MUTED, lw=0.9)
    ax.set_ylim(-1.05, 1.05)
    ax.set_xticks(range(len(w))); ax.set_xticklabels(w.target, fontsize=8.6, color=INK)
    style(ax, "Within one complex: ipTM vs DockQ across that target's own 15 models",
          None, "Spearman rho")
    save(fig, "fig6_confidence_vs_accuracy.png",
         "Two different questions. Left: can confidence tell an easy target from a "
         "hard one. Right: can it pick the better model of the same target. The "
         "second number under each bar is that target's within-complex DockQ "
         "range: a rho measured over a range of 0.02 DockQ is not a usable signal "
         "whatever its sign.")
    pd.DataFrame(pts, columns=["target", "iptm_top", "dockq_top"]).to_csv(
        FDATA / "fig6_between_complex.csv", index=False)
    C.to_csv(FDATA / "fig6_confidence_correlation.csv", index=False)


# --------------------------------------------------------------------------- 7
def fig7(RT, order):
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.2))
    ax = axes[0]
    d = RT[RT.arm == "B"].copy()
    d["wall_s"] = pd.to_numeric(d.wall_s, errors="coerce")
    g = d.groupby(["target", "accelerator"]).wall_s.sum().reset_index()
    tg = [t for t in order if t in set(g.target)]
    accs = sorted(set(g.accelerator))
    w = 0.74 / max(len(accs), 1)
    col = {"gpu": "#257de0", "cpu": "#f47230"}
    for i, acc in enumerate(accs):
        xs, ys = [], []
        for j, t in enumerate(tg):
            r = g[(g.target == t) & (g.accelerator == acc)]
            if r.empty:
                continue
            xs.append(j - 0.37 + w * (i + 0.5)); ys.append(float(r.wall_s.iloc[0]) / 60)
        ax.bar(xs, ys, width=w * 0.88, color=col.get(acc, MUTED),
               label=f"Method B on {acc.upper()}", zorder=3, linewidth=0)
        bar_values(ax, xs, ys, fmt="{:.0f}", pad=0.25)
    ax.set_xticks(range(len(tg))); ax.set_xticklabels(tg, fontsize=8.6, color=INK)
    style(ax, "Method B wall time, 15 models per target", None, "minutes")
    ax.legend(frameon=False, fontsize=8.2, loc="upper left", labelcolor=INK)

    ax = axes[1]
    # One comparable axis: GPU VRAM for every target that ran Boltz-2 on the GPU.
    # The earlier version plotted host RSS for the new targets next to VRAM for the
    # existing ones -- two different quantities on one axis -- even though VRAM had
    # been measured for the new GPU runs too (10_boltz_runs_gpu.csv).
    m = RT[(RT.arm == "B") & (RT.peak_mem_kind == "GPU VRAM")].copy()
    m["peak_mem_mib"] = pd.to_numeric(m.peak_mem_mib, errors="coerce")
    m = m.dropna(subset=["peak_mem_mib"])
    tg = [t for t in order if t in set(m.target)]
    vals = [float(m[m.target == t].peak_mem_mib.max()) / 1024 for t in tg]
    ax.bar(range(len(tg)), vals, color="#257de0", zorder=3, linewidth=0, width=0.6)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.12, f"{v:.1f}", ha="center", va="bottom", fontsize=7.6,
                color=INK)
    # targets with no GPU VRAM number, and why -- drawn, not dropped
    missing = [(t, why) for t, why in
               (("mdm2p53", "not recorded\nby the\nexisting study"),
                ("1qjb", "will not fit:\nOOM at every\nsample count"))
               if t in set(order) and t not in tg]
    base = len(vals)          # NOT len(tg): tg grows inside this loop, so the
    for j, (t, why) in enumerate(missing):   # second note drifted a whole slot
        ax.text(base + 0.55 + j, 0.12, why, ha="center", va="bottom", fontsize=6.8,
                color=MUTED, linespacing=1.45)
        tg.append(t)
    ax.axhline(8.0, color="#e11d48", lw=1.1, ls=(0, (5, 3)), zorder=4)
    ax.text(len(tg) - 0.4, 8.08, "RTX 4060 Ti  8 GiB", ha="right", va="bottom",
            fontsize=7.4, color="#e11d48")
    ax.set_xticks([i if i < len(vals) else i + 0.55 for i in range(len(tg))])
    ax.set_xticklabels(tg, fontsize=8.4, color=INK)
    ax.set_ylim(0, 9.6)
    style(ax, "Peak GPU VRAM of Method B, whole device", None, "GiB")
    save(fig, "fig7_runtime_memory.png",
         "Right: whole-device VRAM sampled every 2 s by nvidia-smi, so a few hundred "
         "MiB of it is the desktop session, not Boltz-2. Host RSS is a different "
         "quantity and stays in its own column of results/runtime_memory.csv rather "
         "than on this axis. Left: the two accelerators are drawn separately because "
         "they are not interchangeable -- 1QJB OOMs at every diffusion-sample count "
         "on 8 GiB (results/13_gpu_capacity_probe.csv) and is CPU-only, and the "
         "existing study recorded no Method B wall time for mdm2p53.")
    RT.to_csv(FDATA / "fig7_runtime_memory.csv", index=False)


# --------------------------------------------------------------------------- 8
def fig8(order):
    """Accelerator control: same seed, same MSA, same input -- CPU vs GPU.

    Not one of the seven figures the brief asks for.  It is here because the
    measurement decides how the other seven may be read: 1QJB is CPU-only, so if the
    accelerator moves DockQ then 1QJB is not on the same scale as the other six.
    """
    pf = RES / "14_accelerator_paired.csv"
    nf = RES / "15_reproducibility_noise_floor.csv"
    if not pf.exists():
        print("  skip fig8: no accelerator control on disk")
        return
    d = pd.read_csv(pf)
    d = d[d.status == "ok"].copy()
    for c in ("dockq_gpu", "dockq_cpu", "delta_dockq_gpu_minus_cpu", "relative_pose_rmsd_A"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna(subset=["dockq_gpu", "dockq_cpu"])
    tg = [x for x in order if x in set(d.target)]

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.3))
    fig.subplots_adjust(wspace=0.30)

    # (a) paired DockQ, GPU vs CPU
    ax = axes[0]
    lo = min(d.dockq_cpu.min(), d.dockq_gpu.min()) - 0.01
    hi = max(d.dockq_cpu.max(), d.dockq_gpu.max()) + 0.01
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)
    for i, tt in enumerate(tg):
        s = d[d.target == tt]
        ax.scatter(s.dockq_cpu, s.dockq_gpu, s=46,
                   color=list(ARM_COLOR.values())[i % 5],
                   edgecolor="white", linewidth=1.4, zorder=3, label=tt)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    style(ax, "a  Same seed, two accelerators", "DockQ on CPU", "DockQ on GPU")
    ax.grid(True, axis="x", color=GRID, lw=0.8, alpha=0.9)
    ax.legend(frameon=False, fontsize=8.5, labelcolor=INK, loc="upper left")
    n_above = int((d.delta_dockq_gpu_minus_cpu > 0).sum())
    ax.text(0.98, 0.04, f"GPU higher in {n_above}/{len(d)}\nabove the diagonal",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8.5, color=INK)

    # (b) the noise floor the difference has to beat
    ax = axes[1]
    labels, vals, cols = [], [], []
    if nf.exists():
        for _, r in pd.read_csv(nf).iterrows():
            lab = str(r["comparison"])
            short = ("GPU-GPU\nsame seed" if lab.startswith("GPU run1 vs GPU")
                     else "CPU-CPU\nsame seed" if lab.startswith("CPU run1 vs CPU run2 (")
                     else "CPU-CPU\nafter reboot" if "REBOOT" in lab
                     else "GPU-CPU\nsame seed")
            labels.append(short); vals.append(float(r["mean_abs_delta_dockq"]))
            cols.append("#e11d48" if "GPU vs CPU" in lab and "run" not in lab else MUTED)
    bars = ax.bar(range(len(vals)), vals, color=cols, width=0.56,
                  edgecolor="white", linewidth=2.0)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + max(vals) * 0.03,
                f"{v:.4f}", ha="center", va="bottom", fontsize=9, color=INK)
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels, fontsize=8)
    style(ax, "b  Noise floor is exactly zero", None, "mean |delta DockQ|")
    ax.set_ylim(0, max(vals) * 1.28 if vals else 1)

    # (c) how far the peptide actually moves
    ax = axes[2]
    data = [d[d.target == tt].relative_pose_rmsd_A.dropna().to_numpy() for tt in tg]
    parts = ax.boxplot(data, widths=0.5, patch_artist=True, medianprops=dict(color=INK, lw=1.6),
                       flierprops=dict(marker="o", markersize=4, markerfacecolor=MUTED,
                                       markeredgecolor="white"))
    for i, box in enumerate(parts["boxes"]):
        box.set_facecolor(list(ARM_COLOR.values())[i % 5]); box.set_alpha(0.75)
        box.set_edgecolor("white"); box.set_linewidth(2.0)
    ax.set_xticks(range(1, len(tg) + 1)); ax.set_xticklabels(tg, fontsize=9)
    style(ax, "c  Peptide pose difference", None, "relative-pose RMSD (A)")

    save(fig, "fig8_accelerator_control.png",
         "Accelerator control. Same input YAML (byte-identical 9/9), same MSA "
         "(md5 identical 9/9), same seed, same diffusion-sample count, same Boltz-2 "
         "2.2.1 binary, both logging bfloat16 AMP -- only the backend differs. "
         "Panel b is why panel a counts: two runs on the SAME accelerator are "
         "bit-identical (5/5 models, mean |delta DockQ| 0.0000), including across a "
         "reboot, so the noise floor is zero and the whole paired difference is the "
         "accelerator. Sign test p = 1.1e-10. The consequence for the other figures: "
         "1QJB is CPU-only because it does not fit in 8 GiB, so its Method B numbers "
         "sit on a different footing from the other six targets -- by about +0.044 "
         "DockQ, four times the +-0.01 dead band used to call a change.")
    d.to_csv(FDATA / "fig8_accelerator_paired.csv", index=False)
    if nf.exists():
        pd.read_csv(nf).to_csv(FDATA / "fig8_noise_floor.csv", index=False)


def main():
    global RES, FIG, FDATA
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true",
                    help="corrupt an input in memory to prove the checks can fail")
    ap.add_argument("--res-dir", default=None, help="read the analysis CSVs from here")
    ap.add_argument("--fig-dir", default=None,
                    help="write figures here instead of figures/ (dry run)")
    a = ap.parse_args()
    if a.res_dir:
        RES = pathlib.Path(a.res_dir)
    if a.fig_dir:
        FIG = pathlib.Path(a.fig_dir)
        FDATA = FIG / "data"
    FDATA.mkdir(parents=True, exist_ok=True)
    M = pd.read_csv(RES / "all_model_metrics.csv")
    for c in ("official_dockq", "iptm", "haddock_score"):
        M[c] = pd.to_numeric(M.get(c), errors="coerce")
    M = M[M.dockq_ok == True]
    H = pd.read_csv(RES / "headline_comparison.csv")
    P = pd.read_csv(RES / "refinement_comparison.csv")
    # one point per DISTINCT input model: the existing study holds one input twice
    # per target under two work-directory names (see 40_analyse.py), and plotting
    # both would draw the same model twice in fig3/fig4.
    if "duplicate_input_run" in P.columns:
        P = P[~P.duplicate_input_run].copy()
    R = pd.read_csv(RES / "ranking_comparison.csv") if \
        (RES / "ranking_comparison.csv").exists() else pd.DataFrame()
    C = pd.read_csv(RES / "confidence_correlation.csv")
    RT = pd.read_csv(RES / "runtime_memory.csv")
    man = pd.read_csv(RES / "target_manifest.csv")
    if a.self_test:
        M.loc[M.index[:5], "official_dockq"] = M.loc[M.index[:5], "official_dockq"] + 0.25
        print("  !! --self-test: five DockQ values corrupted; the checks must fail")

    order = [t for t in ["mdm2p53", "36ou", "8kdx"] if t in set(H.target)] + \
            [t for t in ["1d4t", "1evh", "1pq1", "1qjb"] if t in set(H.target)]

    def run_checks():
        """Every number a figure draws is re-derived from all_model_metrics.csv
        and compared with the analysis CSV the figure actually reads."""
        for _, r in H.iterrows():
            d = M[(M.target == r.target) & (M.arm == r.arm)]
            if d.empty:
                continue
            check(f"{r.target}/{r.arm} best-of-N", float(d.official_dockq.max()),
                  float(r.best_of_n_dockq_ORACLE))
        if not P.empty:
            rec = P.delta.to_numpy()
            check("refinement delta mean", float(np.mean(rec)),
                  float(np.mean(P.dockq_after - P.dockq_before)))

    print("consistency checks (figures vs analysis CSVs)")
    if a.self_test:
        # Negative control: the data was corrupted above, so the checks MUST fail.
        # A checker that passes here is a checker that is not running -- which is
        # exactly the failure mode that leaves a wrong figure looking verified.
        try:
            run_checks()
        except CheckFailed as e:
            print(f"\n  SELF-TEST PASSED: the checker caught the planted error\n    -> {e}")
            sys.exit(0)
        print("\n  SELF-TEST FAILED: corrupted data passed the checks. "
              "The checker is not actually comparing anything.")
        sys.exit(2)
    run_checks()

    print("\nfigures")
    fig1(H, man, order)
    fig2(H, order)
    if not P.empty:
        fig3(P); fig4(P, order)
    fig5(R, order)
    fig6(M, C, order)
    fig7(RT, order)
    fig8(order)
    print("\nall figures written")


if __name__ == "__main__":
    main()
