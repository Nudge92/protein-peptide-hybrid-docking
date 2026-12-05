#!/usr/bin/env python
"""Phase 6 - the six named pairwise comparisons, with paired statistics.

Two levels, kept apart on purpose, because they answer different questions:

  SELECTION level  one number per target: the DockQ of the model each arm's own
                   ranking puts first.  This is the prospective result -- no
                   reference structure is used to choose it.  Paired by target,
                   n <= 7.

  STRUCTURE level  one number per input model: what the arm did to that model's
                   coordinates.  Only defined where the two arms act on the SAME
                   Boltz-2 model, so A (which has its own 20 rigid-body models)
                   has no structure-level row.

C0 never moves an atom, so at STRUCTURE level "B vs C0" must come out exactly
zero -- it is carried as a positive control for the pairing code, not as a
finding.  And for the same reason "C0 vs C1" at structure level is arithmetically
the same test as "B vs C1"; it is reported once, flagged, not twice.
"""
from __future__ import annotations
import pathlib, sys
import numpy as np
import pandas as pd
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parent.parent
RES = ROOT / "results"
BAND = 0.01          # same dead band the existing study used

PAIRS = [("A", "B"), ("B", "C0"), ("B", "C1"), ("B", "C2b"),
         ("C0", "C1"), ("C0", "C2b")]


def sign_test(d):
    """Two-sided exact sign test on the non-tied differences."""
    d = np.asarray([x for x in d if abs(x) > 1e-12])
    n = len(d)
    if n == 0:
        return n, 0, float("nan")
    pos = int((d > 0).sum())
    p = float(stats.binomtest(pos, n, 0.5, alternative="two-sided").pvalue)
    return n, pos, p


def wilcoxon(d):
    d = np.asarray([x for x in d if abs(x) > 1e-12])
    if len(d) < 1:
        return float("nan"), float("nan")
    try:
        s, p = stats.wilcoxon(d, alternative="two-sided", zero_method="wilcox")
        return float(s), float(p)
    except ValueError:
        return float("nan"), float("nan")


def bh(ps):
    """Benjamini-Hochberg over one family."""
    ps = np.asarray(ps, dtype=float)
    ok = ~np.isnan(ps)
    out = np.full(len(ps), np.nan)
    v = ps[ok]
    if len(v) == 0:
        return out
    order = np.argsort(v)
    ranked = v[order]
    m = len(v)
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    back = np.empty(m)
    back[order] = np.minimum(adj, 1.0)
    out[ok] = back
    return out


def main():
    H = pd.read_csv(RES / "headline_comparison.csv")
    # refinement_comparison.csv already holds C0, C1 and C2b; rescoring_comparison
    # is a C0-only VIEW of it, so reading both would count every C0 row twice.
    P = pd.read_csv(RES / "refinement_comparison.csv")
    P = P[~P.duplicate_input_run]          # one row per distinct input model

    # ---------------- SELECTION level: paired by target ----------------
    rows = []
    for lo, hi in PAIRS:
        a = H[H.arm == lo].set_index("target").top_ranked_dockq
        b = H[H.arm == hi].set_index("target").top_ranked_dockq
        common = [t for t in H.target.unique() if t in a.index and t in b.index]
        if not common:
            continue
        d = np.array([float(b[t]) - float(a[t]) for t in common])
        n_sign, pos, p_sign = sign_test(d)
        w, p_w = wilcoxon(d)
        rows.append(dict(
            level="selection (top-ranked, one per target)",
            comparison=f"{hi} minus {lo}", n_targets=len(common),
            better=int((d > BAND).sum()), same=int((np.abs(d) <= BAND).sum()),
            worse=int((d < -BAND).sum()),
            mean_delta=round(float(d.mean()), 4),
            median_delta=round(float(np.median(d)), 4),
            min_delta=round(float(d.min()), 4), max_delta=round(float(d.max()), 4),
            n_nonzero=n_sign, n_positive=pos,
            p_sign_test=p_sign, p_wilcoxon=p_w,
            targets=";".join(common), note=""))

    # ---------------- STRUCTURE level: paired by input model ----------------
    for lo, hi in PAIRS:
        if lo == "A" or hi == "A":
            rows.append(dict(
                level="structure (per input model)", comparison=f"{hi} minus {lo}",
                n_targets=0, better=0, same=0, worse=0,
                mean_delta=float("nan"), median_delta=float("nan"),
                min_delta=float("nan"), max_delta=float("nan"),
                n_nonzero=0, n_positive=0,
                p_sign_test=float("nan"), p_wilcoxon=float("nan"), targets="",
                note="NOT DEFINED: Method A builds its own 20 rigid-body models, "
                     "so there is no model to pair with a Boltz-2 model"))
            continue
        # dockq_after of `hi` vs dockq_after of `lo`, on the same input model.
        # For lo == "B" the comparison is against dockq_before, which is that
        # same input model's own DockQ.
        # key on input_path, not input_model: the bare filename "1d4t_model_2.cif"
        # repeats across the three seeds, so keying on it silently collides.
        KEY = ["target", "input_path"]
        A_ = (P[P.arm == lo].set_index(KEY).dockq_after
              if lo != "B" else
              P[P.arm == hi].set_index(KEY).dockq_before)
        B_ = P[P.arm == hi].set_index(KEY).dockq_after
        assert A_.index.is_unique and B_.index.is_unique, (lo, hi, "key collides")
        idx = [i for i in B_.index if i in A_.index]
        if not idx:
            continue
        d = np.array([float(B_[i]) - float(A_[i]) for i in idx])
        n_sign, pos, p_sign = sign_test(d)
        w, p_w = wilcoxon(d)
        note = ""
        if (lo, hi) == ("B", "C0"):
            note = ("POSITIVE CONTROL for the pairing code: C0 rescores without "
                    "moving an atom, so every difference must be exactly 0.000")
        if lo == "C0":
            note = ("arithmetically identical to 'B minus C0'+'" + hi +
                    " minus B' because C0 leaves coordinates untouched; "
                    "reported for completeness, not as a separate finding")
        rows.append(dict(
            level="structure (per input model)", comparison=f"{hi} minus {lo}",
            n_targets=len(set(t for t, _ in idx)),
            better=int((d > BAND).sum()), same=int((np.abs(d) <= BAND).sum()),
            worse=int((d < -BAND).sum()),
            mean_delta=round(float(d.mean()), 4),
            median_delta=round(float(np.median(d)), 4),
            min_delta=round(float(d.min()), 4), max_delta=round(float(d.max()), 4),
            n_nonzero=n_sign, n_positive=pos,
            p_sign_test=p_sign, p_wilcoxon=p_w,
            targets=f"{len(idx)} model pairs", note=note))

    T = pd.DataFrame(rows)
    # BH within each level: the six comparisons are one family
    for lvl in T.level.unique():
        m = T.level == lvl
        T.loc[m, "p_sign_BH"] = bh(T.loc[m, "p_sign_test"].tolist())
        T.loc[m, "p_wilcoxon_BH"] = bh(T.loc[m, "p_wilcoxon"].tolist())
    for c in ("p_sign_test", "p_wilcoxon", "p_sign_BH", "p_wilcoxon_BH"):
        T[c] = T[c].astype(float).round(5)
    T.to_csv(RES / "pairwise_tests.csv", index=False)

    # the floor on what n=7 can even show
    floor = {n: float(stats.binomtest(n, n, 0.5, alternative="two-sided").pvalue)
             for n in (3, 4, 5, 6, 7)}
    pd.DataFrame([dict(n_nonzero_pairs=n, smallest_attainable_two_sided_p=round(p, 5),
                       reaches_0_05=p <= 0.05) for n, p in floor.items()]).to_csv(
        RES / "pairwise_power_floor.csv", index=False)

    print(T[["level", "comparison", "n_targets", "better", "same", "worse",
             "median_delta", "p_sign_test", "p_sign_BH"]].to_string(index=False))
    print("\npower floor (sign test, every pair in the same direction):")
    for n, p in floor.items():
        print(f"  n={n}: smallest two-sided p = {p:.4f}"
              f"{'  -> cannot reach 0.05' if p > 0.05 else ''}")
    print(f"\nwrote {RES/'pairwise_tests.csv'} and {RES/'pairwise_power_floor.csv'}")

    # ---- positive control, scoped by what C0 actually did to the coordinates ----
    # C0 is a pure rescoring only where HADDOCK's topology step leaves the input
    # alone. results/24_c0_coordinate_fidelity.csv measures that per model:
    # topoaa internal RMSD is 0.0000 A for 1D4T/1EVH/1PQ1 and 0.34-0.39 A for
    # 1QJB, whose peptide carries a phosphoserine. So the control is asserted on
    # the three inert targets and 1QJB is reported, not swept into them.
    fid = pd.read_csv(RES / "24_c0_coordinate_fidelity.csv")
    inert = sorted(fid.groupby("target").topoaa_internal_rmsd.max()
                   .loc[lambda x: x < 1e-6].index)
    moved = sorted(set(fid.target) - set(inert))
    c0 = P[P.arm == "C0"].copy()
    c0["d"] = c0.dockq_after - c0.dockq_before
    a = c0[c0.target.isin(inert)]
    assert len(a) and a.d.abs().max() < 1e-9, \
        f"C0 changed DockQ on a target whose topoaa was inert: {a.d.abs().max()}"
    print(f"\npositive control: on {inert} topoaa moves nothing (0.0000 A) and "
          f"C0 minus B is exactly 0 on all {len(a)} model pairs")
    for t in moved:
        b = c0[c0.target == t]
        rm = float(fid[fid.target == t].topoaa_internal_rmsd.max())
        print(f"  {t.upper()} EXCLUDED from that control: topoaa rebuilds the "
              f"structure by up to {rm:.3f} A before scoring, so its C0 delta "
              f"(min {b.d.min():+.3f}, max {b.d.max():+.3f}) is not pure rescoring")


if __name__ == "__main__":
    sys.exit(main())
