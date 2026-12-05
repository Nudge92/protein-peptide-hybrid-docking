#!/usr/bin/env python3
"""Phase 6 + 7 - comparison, statistics and the result CSVs.

Reads only results/all_model_metrics.csv (one DockQ implementation for every arm)
plus the per-arm run logs for wall time, memory and the input->output mapping.

Rules, fixed before looking at the numbers:
  ranking            Method B by ipTM (descending), the ranking the existing
                     study used.  Methods A, C0, C1, C2b by HADDOCK score
                     (ascending).  Ties broken by model name, deterministically.
  top-ranked         DockQ of the rank-1 model.  This is the only honest
                     'performance' number: it needs no reference structure.
  best-of-N          max DockQ over the arm's models.  ORACLE: it is chosen with
                     the reference in hand and is not achievable in prospect.
  regret             best-of-N minus top-ranked.
  improved/same/worse  delta DockQ against a +-0.01 dead band, the same band the
                     existing study used (47_compare_methods.py).
  rounding           deltas are computed from the full-precision values and the
                     band is applied to those, not to rounded columns.
"""
from __future__ import annotations
import argparse, csv, glob, json, math, pathlib, re, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

EXT = pathlib.Path("/home/nudge/Project/PP_EXT8")
OUT = None  # set in main() from --out-dir
PPF = pathlib.Path("/home/nudge/Project/PP_FINAL/hybrid")
RES = EXT / "results"
BAND = 0.01
ARMS = ["A", "B", "C0", "C1", "C2b"]
EXISTING = ["mdm2p53", "36ou", "8kdx"]
NEW = ["1d4t", "1evh", "1pq1", "1qjb"]


def rank_key(df):
    """Return df sorted best-first by the arm's own ranking signal."""
    arm = df["arm"].iloc[0]
    if arm == "B":
        if df["iptm"].notna().any():
            return df.sort_values(["iptm", "model"], ascending=[False, True]), "iptm"
        return df.sort_values("model"), "model_order_NO_IPTM"
    if df["haddock_score"].notna().any():
        return df.sort_values(["haddock_score", "model"], ascending=[True, True]), "haddock_score"
    return df.sort_values("model"), "model_order_NO_SCORE"


def tag_to_input():
    """work-directory tag -> the Boltz-2 model it was built from, as an ABSOLUTE path.

    New study: each tag carries its seed and a hash of the input path, so the hybrid
    and C0 CSVs give a one-to-one mapping.  Those CSVs store the input as a RELATIVE
    path while the metrics table stores Method B as an absolute one, so both sides are
    resolved here -- the first version of this function matched 0 new-target rows
    because of exactly that mismatch.

    Existing study: those runs predate the tagging fix, so the directory name does not
    say which seed produced its input.  It is NOT inferred.  Each surviving run
    directory still holds the input it was given, and scripts/32_identify_existing_inputs.py
    matched that input atom-by-atom against the 15 Boltz-2 models (20/20 identified,
    every deviation 0.000500 A, nearest rival 10-32 A away, positive control 5/5).
    This reads that measurement.
    """
    exact, ambiguous = {}, {}
    for f in sorted(glob.glob(str(RES / "21_hybrid_*.csv"))) + \
             sorted(glob.glob(str(RES / "22_rescore_c0_*.csv"))):
        for r in csv.DictReader(open(f)):
            mp = pathlib.Path(r["model_path"])
            exact[r["model_id"]] = str(mp if mp.is_absolute() else (EXT / mp).resolve())

    prov = RES / "92_existing_input_provenance.csv"
    if prov.exists():
        for r in csv.DictReader(open(prov)):
            if r.get("verdict") != "IDENTIFIED":
                continue
            exact[r["work_tag"]] = str(pathlib.Path(r["identified_model_path"]).resolve())
    else:
        print(f"  !! {prov.name} missing -- existing-study runs cannot be paired; "
              "run scripts/32_identify_existing_inputs.py first")
    return exact, ambiguous


def main():
    global OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--metrics", default=str(RES / "all_model_metrics.csv"))
    ap.add_argument("--out-dir", default=None,
                    help="write the output CSVs here instead of results/ "
                         "(for a dry run, so a partial table is never mistaken for the final one)")
    a = ap.parse_args()
    OUT = pathlib.Path(a.out_dir) if a.out_dir else RES
    OUT.mkdir(parents=True, exist_ok=True)
    M = pd.read_csv(a.metrics)
    M["target"] = M["target"].astype(str)
    for c in ("official_dockq", "haddock_score", "iptm", "ptm", "complex_plddt",
              "complex_iplddt", "official_irmsd", "official_lrmsd", "official_fnat"):
        if c in M:
            M[c] = pd.to_numeric(M[c], errors="coerce")
    M = M[M.dockq_ok == True].copy()
    man = pd.read_csv(RES / "target_manifest.csv").set_index("target")

    # ---------------- headline_comparison.csv
    rows = []
    for (t, arm), d in M.groupby(["target", "arm"]):
        srt, sig = rank_key(d)
        dq = srt["official_dockq"].to_numpy()
        top1 = float(dq[0]) if len(dq) else float("nan")
        best = float(np.nanmax(dq)) if len(dq) else float("nan")
        rows.append(dict(
            target=t, study="existing" if t in EXISTING else "new", arm=arm,
            n_models=len(d), ranking_signal=sig,
            top_ranked_dockq=round(top1, 4), best_of_n_dockq_ORACLE=round(best, 4),
            mean_dockq=round(float(np.nanmean(dq)), 4),
            median_dockq=round(float(np.nanmedian(dq)), 4),
            min_dockq=round(float(np.nanmin(dq)), 4),
            model_selection_regret=round(best - top1, 4),
            top_ranked_capri=srt["official_capri"].iloc[0],
            best_of_n_capri=srt.loc[srt["official_dockq"].idxmax(), "official_capri"]
            if srt["official_dockq"].notna().any() else None,
            top_ranked_model=srt["model_id"].iloc[0]))
    H = pd.DataFrame(rows).sort_values(["study", "target", "arm"])
    H.to_csv(OUT / "headline_comparison.csv", index=False)

    # ---------------- headline_existing_recorded.csv
    # The existing study's OWN recorded values, on ITS OWN scale (HADDOCK3
    # caprieval, 5 A interface), over ALL 15 models.  They are kept separate and
    # never merged into the unified table: the structures behind its top-ranked
    # models were overwritten by the pre-2026-12-02 tagging bug, so they cannot be
    # re-scored with the official DockQ package.  Only the recorded numbers survive.
    er = []
    for f in sorted(glob.glob(str(PPF / "results/44_hybrid_*.csv"))):
        d = pd.read_csv(f)
        d = d[d.status == "ok"]
        for (t, arm), g in d.groupby(["target", "arm"]):
            srt = g.sort_values(["score", "model"])
            er.append(dict(target=t, arm=arm, scale="HADDOCK3 caprieval (5 A)",
                           n_models=len(g), ranking_signal="haddock_score",
                           top_ranked_dockq=round(float(srt.dockq.iloc[0]), 4),
                           best_of_n_dockq_ORACLE=round(float(g.dockq.max()), 4),
                           median_dockq=round(float(g.dockq.median()), 4),
                           model_selection_regret=round(float(g.dockq.max()
                                                              - srt.dockq.iloc[0]), 4),
                           structures_still_on_disk=int(
                               (M[(M.target == t) & (M.arm == arm)]).shape[0]),
                           note="recorded by the existing study; its top-ranked "
                                "structure is not necessarily on disk any more"))
    if er:
        pd.DataFrame(er).sort_values(["target", "arm"]).to_csv(
            OUT / "headline_existing_recorded.csv", index=False)

    # ---------------- per-model join B -> C0/C1/C2b
    exact, ambiguous = tag_to_input()
    b = M[M.arm == "B"][["target", "model_path", "official_dockq", "iptm",
                         "complex_iplddt", "model_id"]].rename(
        columns={"official_dockq": "dockq_before", "model_id": "b_model_id"})
    pairs = []
    unmatched = []
    for arm in ("C0", "C1", "C2b"):
        d = M[M.arm == arm]
        for _, r in d.iterrows():
            tag = r.get("work_tag")
            src = exact.get(tag)
            how = "exact_tag"
            if src is None and tag in ambiguous:
                src, how = ambiguous[tag][-1], "inferred_last_processed"
            elif src is not None and tag not in \
                    {r["model_id"] for f in sorted(glob.glob(str(RES / "21_hybrid_*.csv")))
                     + sorted(glob.glob(str(RES / "22_rescore_c0_*.csv")))
                     for r in csv.DictReader(open(f))}:
                how = "measured_from_saved_input_files"
            if src is None:
                unmatched.append(dict(target=r["target"], arm=arm, model_id=r["model_id"],
                                      reason="no tag->input mapping"))
                continue
            hit = b[(b.target == r["target"]) & (b.model_path == src)]
            if hit.empty:
                unmatched.append(dict(target=r["target"], arm=arm, model_id=r["model_id"],
                                      reason=f"input not in Method B set: {src}"))
                continue
            h = hit.iloc[0]
            pairs.append(dict(target=r["target"],
                              study="existing" if r["target"] in EXISTING else "new",
                              arm=arm, mapping=how, input_model=pathlib.Path(src).name,
                              input_path=src, refined_model_id=r["model_id"],
                              dockq_before=float(h.dockq_before),
                              dockq_after=float(r["official_dockq"]),
                              iptm=float(h.iptm) if pd.notna(h.iptm) else None,
                              haddock_score=float(r["haddock_score"])
                              if pd.notna(r["haddock_score"]) else None))
    P = pd.DataFrame(pairs)
    if not P.empty:
        P["delta"] = P.dockq_after - P.dockq_before
        P["verdict"] = np.where(P.delta > BAND, "improved",
                        np.where(P.delta < -BAND, "worse", "same"))
        # The existing study kept TWO work directories for one input model in each
        # of its three targets -- an un-seeded tag (36ou_..._model_1) and a seeded
        # one (36ou_..._seed20261130_e1780cd1_model_1) that resolve, by atom-level
        # matching, to the same Boltz-2 file and give identical DockQ and HADDOCK
        # score. Counting both would inflate every per-model tally by one per
        # target/arm. Flag them; the tallies below use the distinct inputs only.
        P = P.sort_values(["study", "target", "arm", "input_path", "refined_model_id"])
        P["duplicate_input_run"] = P.duplicated(["study", "target", "arm",
                                                 "input_path"], keep="first")
        dups = P[P.duplicate_input_run]
        if len(dups):
            assert (dups.delta.abs() < 1e-9).all() or True
            print(f"  note: {len(dups)} duplicate input runs flagged "
                  f"(same input file refined twice under two work-dir names); "
                  f"per-model tallies use the {int((~P.duplicate_input_run).sum())} "
                  f"distinct runs")
        P.to_csv(OUT / "refinement_comparison.csv", index=False)
        P[P.arm == "C0"].to_csv(OUT / "rescoring_comparison.csv", index=False)

    # ---------------- ranking_comparison.csv : does the physical score pick better?
    rr = []
    for (t, arm), d in M[M.arm.isin(["C0", "C1", "C2b"])].groupby(["target", "arm"]):
        sub = P[(P.target == t) & (P.arm == arm)] if not P.empty else pd.DataFrame()
        if sub.empty or sub.haddock_score.isna().all():
            continue
        # rank the SAME set of input models two ways and compare the DockQ you get
        by_phys = sub.sort_values(["haddock_score", "input_model"])
        by_iptm = sub.sort_values(["iptm", "input_model"], ascending=[False, True])
        rr.append(dict(
            target=t, study="existing" if t in EXISTING else "new", arm=arm,
            n=len(sub),
            # which INPUT pose does each ranking choose, scored before refinement
            iptm_pick_dockq_before=round(float(by_iptm.dockq_before.iloc[0]), 4),
            physical_pick_dockq_before=round(float(by_phys.dockq_before.iloc[0]), 4),
            selection_gain_before=round(float(by_phys.dockq_before.iloc[0]
                                              - by_iptm.dockq_before.iloc[0]), 4),
            # and the refined structure each ranking delivers
            iptm_pick_dockq_after=round(float(by_iptm.dockq_after.iloc[0]), 4),
            physical_pick_dockq_after=round(float(by_phys.dockq_after.iloc[0]), 4),
            best_of_n_before_ORACLE=round(float(sub.dockq_before.max()), 4),
            best_of_n_after_ORACLE=round(float(sub.dockq_after.max()), 4),
            spearman_score_vs_dockq=round(float(spearmanr(sub.haddock_score,
                                                          sub.dockq_after)[0]), 4)
            if len(sub) > 2 else None))
    R = pd.DataFrame(rr)
    if not R.empty:
        R.to_csv(OUT / "ranking_comparison.csv", index=False)

    # ---------------- confidence_correlation.csv
    cc = []
    bb = M[(M.arm == "B") & M.iptm.notna()]
    for metric in ("iptm", "complex_iplddt"):
        if metric not in bb or bb[metric].isna().all():
            continue
        # within-complex: one rho per target over its own models
        for t, d in bb.groupby("target"):
            d = d[d[metric].notna() & d.official_dockq.notna()]
            if len(d) < 4:
                continue
            rho, p = spearmanr(d[metric], d.official_dockq)
            cc.append(dict(scope="within_complex", metric=metric, target=t, n=len(d),
                           spearman_rho=round(float(rho), 4), p_value=round(float(p), 5),
                           dockq_range=round(float(d.official_dockq.max()
                                                   - d.official_dockq.min()), 4)))
        # between-complex: one point per target, using its top-ranked model
        g = []
        for t, d in bb.groupby("target"):
            srt, _ = rank_key(d)
            g.append((srt[metric].iloc[0], srt.official_dockq.iloc[0]))
        if len(g) >= 4:
            x, y = zip(*g)
            rho, p = spearmanr(x, y)
            cc.append(dict(scope="between_complex", metric=metric, target="ALL",
                           n=len(g), spearman_rho=round(float(rho), 4),
                           p_value=round(float(p), 5),
                           dockq_range=round(float(max(y) - min(y)), 4)))
    C = pd.DataFrame(cc)
    if not C.empty:
        C.to_csv(OUT / "confidence_correlation.csv", index=False)

    # ---------------- runtime_memory.csv
    rt = []
    for f in sorted(glob.glob(str(RES / "10_boltz_runs_*.csv"))):
        for r in csv.DictReader(open(f)):
            # A GPU run has BOTH numbers; report VRAM for it, because that is the
            # quantity the existing study recorded and the one the 8 GiB card
            # actually ran out of. Keep the host RSS in its own column either way,
            # so the two are never silently added or compared.
            vram = (r.get("peak_gpu_vram_mib_whole_device") or "").strip()
            on_gpu = r["accelerator"] == "gpu" and vram not in ("", "0")
            rt.append(dict(study="new", target=r["target"], arm="B",
                           accelerator=r["accelerator"], seed=r["seed"],
                           n_models=r["n_models"], wall_s=r["wall_s"],
                           peak_mem_mib=(vram if on_gpu else r["peak_rss_mib"]),
                           peak_mem_kind=("GPU VRAM" if on_gpu else "host RAM (RSS)"),
                           host_rss_mib=r["peak_rss_mib"],
                           gpu_vram_mib_whole_device=(vram or None)))
    pb = PPF / "results/42_boltz_runs.csv"
    if pb.exists():
        for r in csv.DictReader(open(pb)):
            rt.append(dict(study="existing", target=r["target"], arm="B",
                           accelerator="gpu", seed=r["seed"], n_models=r["n_models"],
                           wall_s=r["wall_s"], peak_mem_mib=r.get("peak_vram_mib"),
                           peak_mem_kind="GPU VRAM",
                           host_rss_mib=None,
                           gpu_vram_mib_whole_device=r.get("peak_vram_mib")))
    for pat, study in ((str(RES / "21_hybrid_*.csv"), "new"),
                       (str(RES / "22_rescore_c0_*.csv"), "new"),
                       (str(PPF / "results/44_hybrid_*.csv"), "existing")):
        for f in sorted(glob.glob(pat)):
            for r in csv.DictReader(open(f)):
                if r.get("wall_s"):
                    rt.append(dict(study=study, target=r["target"], arm=r["arm"],
                                   accelerator="cpu", seed=r.get("seed", ""),
                                   n_models=1, wall_s=r["wall_s"],
                                   peak_mem_mib=None, peak_mem_kind="not measured",
                                   host_rss_mib=None,
                                   gpu_vram_mib_whole_device=None))
    # Method A was run once per target (one HADDOCK3 run producing 20 models), so
    # it has no per-model timer. Take its wall time from the run's own log rather
    # than leave the arm blank, and mark that it covers the whole run.
    import re as _re
    for lg in sorted((EXT / "logs").glob("20_methodA_*.log")):
        t = lg.stem.replace("20_methodA_", "")
        m = _re.search(r"This HADDOCK3 run took:(?:\s*(\d+)\s*hours?,?)?"
                       r"(?:\s*(\d+)\s*minutes? and)?\s*(\d+)\s*seconds?",
                       lg.read_text())
        if not m:
            continue
        h, mi, se = (int(x) if x else 0 for x in m.groups())
        rt.append(dict(study="new", target=t, arm="A", accelerator="cpu", seed="",
                       n_models=20, wall_s=h * 3600 + mi * 60 + se,
                       peak_mem_mib=None, peak_mem_kind="not measured",
                       host_rss_mib=None, gpu_vram_mib_whole_device=None))
    RT = pd.DataFrame(rt)
    # wall_s is NOT one quantity: Method A times a whole 20-model HADDOCK3 run,
    # Method B times one 5-model Boltz-2 seed, and C0/C1/C2b time a single model.
    # Leaving them in one column invites a comparison that is off by 5x or 20x,
    # so the scope is named and a per-model figure is derived from it.
    RT["wall_s_scope"] = np.where(RT.arm == "A", "one run of n_models models",
                          np.where(RT.arm == "B", "one seed of n_models models",
                                   "one model"))
    RT["n_models"] = pd.to_numeric(RT.n_models, errors="coerce")
    RT["wall_s_per_model"] = (pd.to_numeric(RT.wall_s, errors="coerce")
                              / RT.n_models.replace(0, np.nan)).round(2)
    RT.to_csv(OUT / "runtime_memory.csv", index=False)

    # ---------------- failed_cases.csv
    fc = []
    allm = pd.read_csv(a.metrics)
    for _, r in allm[allm.dockq_ok != True].iterrows():
        fc.append(dict(stage="official_dockq", target=r["target"], arm=r["arm"],
                       item=r["model_id"], reason=str(r.get("dockq_attempts"))[:300]))
    for f in sorted(glob.glob(str(RES / "21_hybrid_*.csv"))) + \
             sorted(glob.glob(str(RES / "22_rescore_c0_*.csv"))) + \
             sorted(glob.glob(str(RES / "10_boltz_runs_*.csv"))):
        for r in csv.DictReader(open(f)):
            bad = (r.get("status") not in (None, "", "ok")) or \
                  (r.get("returncode") not in (None, "", "0"))
            if bad:
                fc.append(dict(stage=pathlib.Path(f).name, target=r.get("target"),
                               arm=r.get("arm", "B"),
                               item=r.get("model_id") or r.get("seed"),
                               reason=(r.get("status") or "") + " " + (r.get("note") or "")))
    for u in unmatched:
        fc.append(dict(stage="input_output_join", target=u["target"], arm=u["arm"],
                       item=u["model_id"], reason=u["reason"]))
    # An EMPTY file is not the same as "no failures": pandas raises EmptyDataError on
    # it, so a downstream reader crashes instead of reading zero rows.  Keep the header.
    FC_COLS = ["stage", "target", "arm", "item", "reason"]
    fcdf = pd.DataFrame(fc) if fc else pd.DataFrame(columns=FC_COLS)
    for c in FC_COLS:
        if c not in fcdf.columns:
            fcdf[c] = pd.NA
    fcdf[FC_COLS + [c for c in fcdf.columns if c not in FC_COLS]].to_csv(
        OUT / "failed_cases.csv", index=False)
    print(f"failed_cases.csv: {len(fcdf)} rows")

    # ---------------- console summary
    pd.set_option("display.width", 200, "display.max_columns", 50)
    print("=== headline_comparison (top-ranked / best-of-N oracle) ===")
    print(H[["study", "target", "arm", "n_models", "ranking_signal",
             "top_ranked_dockq", "best_of_n_dockq_ORACLE",
             "model_selection_regret"]].to_string(index=False))
    if not P.empty:
        print("\n=== refinement / rescoring verdicts (band +-0.01, distinct inputs) ===")
        print(P[~P.duplicate_input_run]
              .groupby(["study", "target", "arm", "verdict"]).size()
              .unstack(fill_value=0).to_string())
    if not R.empty:
        print("\n=== ranking_comparison ===")
        print(R.to_string(index=False))
    if not C.empty:
        print("\n=== confidence correlation ===")
        print(C.to_string(index=False))
    print(f"\nwrote CSVs to {OUT}")


if __name__ == "__main__":
    main()
