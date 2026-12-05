#!/usr/bin/env python3
"""Phase 5 audit: how much of the existing 3-target study can be re-scored at all?

Phase 5 says: if the existing predicted structures are preserved, evaluate them
rather than re-running the models.  So the first question is how many ARE preserved.

Two separate things are measured here and never mixed:

  (1) SCALE.  The existing study's hybrid `dockq` column came from HADDOCK3's own
      caprieval (scripts/hybrid/43_hybrid_batch.py reads capri_last()), not from the
      official DockQ package.  For every surviving structure this script computes
      both and reports the gap.

  (2) COVERAGE.  The pre-2026-12-02 work-directory names carried no seed, so three
      seeds' model_0 shared one directory and overwrote each other.  Only 6-7 of 15
      structures per target survive.  This script checks, arm by arm, whether the
      published top-ranked model is among the survivors -- i.e. whether the
      published headline can be re-derived on the unified scale, or only quoted.

Nothing under PP_FINAL / elix is written to.
"""
from __future__ import annotations
import csv, importlib.util, pathlib, re, statistics, sys

EXT = pathlib.Path("/home/nudge/Project/PP_EXT8")
PUB = pathlib.Path("/home/nudge/Project/ppd-github/results/hybrid_three_targets")

spec = importlib.util.spec_from_file_location("u30", EXT / "scripts/30_unified_dockq.py")
U = importlib.util.module_from_spec(spec); sys.modules["u30"] = U; spec.loader.exec_module(U)

TARGETS = ["mdm2p53", "36ou", "8kdx"]
ARMS = ["C1", "C2b"]
EXPECTED = 15


def published():
    """top_ranked / best_of_n / median per (target, arm), on the study's own scale."""
    out = {}
    for r in csv.DictReader(open(PUB / "48_headline_comparison.csv")):
        m = re.fullmatch(r"C_(C1|C2b)", r["method"])
        if m:
            out[(r["target"], m.group(1))] = r
    return out


def main():
    pub = published()
    per_model, per_arm = [], []

    for tgt in TARGETS:
        ref = U.REFS[tgt]
        assert ref.exists(), ref
        for arm in ARMS:
            rows = []
            for tag, p, sc in U.hybrid_models(tgt, arm):
                run = p.parents[1]                      # <tag>/run_<arm>
                _, caps = U.capri_rows(run)
                own = caps[0].get("dockq") if caps else None
                pp = U.ungz(p) if str(p).endswith(".gz") else p
                d = U.dockq(pp, ref)
                rows.append(dict(
                    target=tgt, arm=arm, work_tag=tag,
                    seed_in_tag=(U.seed_of(tag) or "UNKNOWN_untagged_dir"),
                    haddock_score=(float(sc) if sc not in (None, "", "-") else None),
                    caprieval_dockq=(float(own) if own not in (None, "", "-") else None),
                    official_dockq=d.get("DockQ"),
                    official_irmsd=d.get("iRMSD"), official_fnat=d.get("fnat"),
                    dockq_ok=d.get("ok"), path=str(p)))
            for r in rows:
                if r["caprieval_dockq"] is not None and r["official_dockq"] is not None:
                    r["official_minus_caprieval"] = round(
                        r["official_dockq"] - r["caprieval_dockq"], 4)
            per_model += rows

            # the untagged dir and its seeded re-run can be the SAME structure
            import hashlib
            seen = {}
            for r in rows:
                pp = U.ungz(pathlib.Path(r["path"])) if r["path"].endswith(".gz") \
                     else pathlib.Path(r["path"])
                h = hashlib.sha256(pp.read_bytes()).hexdigest()
                r["sha256_12"] = h[:12]
                seen.setdefault(h, []).append(r["work_tag"])
            n_dup = sum(len(v) - 1 for v in seen.values() if len(v) > 1)

            scored = [r for r in rows if r["haddock_score"] is not None
                      and r["official_dockq"] is not None]
            pick = min(scored, key=lambda r: r["haddock_score"]) if scored else None
            p_row = pub.get((tgt, arm), {})
            pub_top = float(p_row["top_ranked_dockq"]) if p_row.get("top_ranked_dockq") else None
            gaps = [abs(r["official_minus_caprieval"]) for r in rows
                    if r.get("official_minus_caprieval") is not None]
            per_arm.append(dict(
                target=tgt, arm=arm,
                models_run_originally=EXPECTED,
                structures_still_on_disk=len(rows),
                unique_structures_by_sha256=len(seen),
                duplicate_structures=n_dup,
                structures_with_a_seed_in_the_name=sum(
                    1 for r in rows if not r["seed_in_tag"].startswith("UNKNOWN")),
                published_top_ranked_dockq_caprieval_scale=pub_top,
                published_best_of_n_dockq=(float(p_row["best_of_n_dockq_ORACLE"])
                                           if p_row.get("best_of_n_dockq_ORACLE") else None),
                published_median_dockq=(float(p_row["median_dockq"])
                                        if p_row.get("median_dockq") else None),
                survivor_score_pick_official_dockq=(pick["official_dockq"] if pick else None),
                survivor_score_pick_tag=(pick["work_tag"] if pick else None),
                delta_survivor_pick_minus_published=(
                    round(pick["official_dockq"] - pub_top, 4)
                    if pick and pub_top is not None else None),
                # TWO SEPARATE QUESTIONS, kept in two columns:
                #  (a) did the published top-ranked STRUCTURE survive?  compare on the
                #      study's OWN scale (caprieval), which is what it published.
                #  (b) is the unified scale the same number?  compare official DockQ.
                survivor_score_pick_caprieval_dockq=(pick["caprieval_dockq"] if pick else None),
                published_top_STRUCTURE_survived=(
                    None if pick is None or pub_top is None
                            or pick["caprieval_dockq"] is None
                    else abs(pick["caprieval_dockq"] - pub_top) <= 0.0005),
                published_top_REPRODUCED_on_official_scale=(
                    None if pick is None or pub_top is None
                    else abs(pick["official_dockq"] - pub_top) <= 0.005),
                n_pairs_with_both_scales=len(gaps),
                mean_abs_scale_gap=round(statistics.fmean(gaps), 4) if gaps else None,
                max_abs_scale_gap=round(max(gaps), 4) if gaps else None,
                scale_gap_over_0p01=sum(1 for g in gaps if g > 0.01),
                median_and_best_of_n_recomputable_on_unified_scale=False,
                why_not=("best-of-N and median need all 15 models; only "
                         f"{len(rows)} structures survive, and "
                         f"{sum(1 for r in rows if r['seed_in_tag'].startswith('UNKNOWN'))} "
                         "of them cannot be attributed to a seed")))

    out1 = EXT / "results/91_existing_rescore_per_model.csv"
    keys = ["target", "arm", "work_tag", "seed_in_tag", "sha256_12", "haddock_score",
            "caprieval_dockq", "official_dockq", "official_minus_caprieval",
            "official_irmsd", "official_fnat", "dockq_ok", "path"]
    with out1.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader(); w.writerows(per_model)
    out2 = EXT / "results/91_existing_rescore_audit.csv"
    with out2.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_arm[0].keys()))
        w.writeheader(); w.writerows(per_arm)

    print(f"{'target':9s} {'arm':4s} {'생존':>6s} {'발표top':>8s} "
          f"{'생존1위 caprieval':>17s} {'생존1위 official':>16s} "
          f"{'구조생존':>8s} {'official로 복원':>14s} {'눈금차 최대':>11s}")
    for r in per_arm:
        print(f"{r['target']:9s} {r['arm']:4s} {r['structures_still_on_disk']:3d}/15 "
              f"{r['published_top_ranked_dockq_caprieval_scale']:>8} "
              f"{str(r['survivor_score_pick_caprieval_dockq']):>17s} "
              f"{str(r['survivor_score_pick_official_dockq']):>16s} "
              f"{str(r['published_top_STRUCTURE_survived']):>8s} "
              f"{str(r['published_top_REPRODUCED_on_official_scale']):>14s} "
              f"{r['max_abs_scale_gap']:>11}")
    print(f"\nwrote {out1} ({len(per_model)} rows)\n      {out2} ({len(per_arm)} rows)")


if __name__ == "__main__":
    main()
