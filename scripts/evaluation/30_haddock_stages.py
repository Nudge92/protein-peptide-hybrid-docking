#!/usr/bin/env python3
"""Track the SAME HADDOCK3 model through rigidbody -> seletop -> flexref -> emref.

Uses the provenance recorded by HADDOCK3 itself (`ori_name` in each module's
io.json), so no model is matched by guesswork.  Reads only the existing run
directories; no docking is re-run.

Writes raw_results/30_haddock_*.csv and logs/30_haddock_stages.log
"""
from __future__ import annotations
import json, pathlib, re, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon

R = pathlib.Path(__file__).resolve().parent.parent
HD = pathlib.Path("/home/nudge/Project/elix/mdm2p53/results/work/dev/p2_peptide/haddock")
CONDS = ["unbound_extended", "bound_from_1ycr"]
STAGE_OF_CAPRI = {"2_caprieval": "1_rigidbody", "5_caprieval": "4_flexref",
                  "7_caprieval": "6_emref"}
LABEL = {"1_rigidbody": "A1 rigid-body", "4_flexref": "A2 semi-flexible refinement",
         "6_emref": "A3 energy minimisation"}
LOG: list[str] = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def read_capri(run: pathlib.Path, stage: str) -> pd.DataFrame:
    f = run / stage / "capri_ss.tsv"
    df = pd.read_csv(f, sep="\t")
    df["model_file"] = df["model"].map(lambda p: pathlib.Path(str(p)).name)
    df["stage"] = STAGE_OF_CAPRI[stage]
    return df


def provenance(run: pathlib.Path, module: str) -> dict[str, str]:
    """{output_file: ori_name} straight from HADDOCK3's own io.json."""
    f = run / module / "io.json"
    if not f.exists():
        return {}
    d = json.loads(f.read_text())
    out = {}
    for x in d.get("output", []):
        if isinstance(x, dict) and x.get("file_name") and x.get("ori_name"):
            out[x["file_name"]] = x["ori_name"]
    return out


def seletop_inputs(run: pathlib.Path) -> list[str]:
    """Which rigidbody models entered flexref (from flexref's own input list)."""
    f = run / "4_flexref/io.json"
    d = json.loads(f.read_text())
    return [x["file_name"] for x in d.get("input", []) if isinstance(x, dict) and x.get("file_name")]


ENERGY = ["score", "vdw", "elec", "desolv", "air", "bsa", "total"]
METRICS = ["dockq", "irmsd", "lrmsd", "fnat", "ilrmsd"]

all_stage_rows, all_track_rows, summary_rows, bias_rows = [], [], [], []

for cond in CONDS:
    run = HD / cond / "run"
    log("=" * 78)
    log(f"CONDITION: {cond}")
    log("=" * 78)

    caps = {STAGE_OF_CAPRI[s]: read_capri(run, s) for s in STAGE_OF_CAPRI}
    for stage, df in caps.items():
        log(f"  {LABEL[stage]:34s} models={len(df)}  "
            f"DockQ median {df.dockq.median():.3f}  best {df.dockq.max():.3f}  "
            f"score best {df.score.min():.3f}")
        d = df.copy()
        d["condition"] = cond
        all_stage_rows.append(d)

    # ---------------- provenance chain ----------------
    flex_prov = provenance(run, "4_flexref")     # flexref_N -> rigidbody_M
    em_prov = provenance(run, "6_emref")         # emref_N   -> flexref_N
    sel = seletop_inputs(run)
    log(f"\n  seletop selected {len(sel)} of {len(caps['1_rigidbody'])} rigid-body models")
    log(f"  provenance pairs: flexref {len(flex_prov)}, emref {len(em_prov)}")

    rb = caps["1_rigidbody"].set_index("model_file")
    fx = caps["4_flexref"].set_index("model_file")
    em = caps["6_emref"].set_index("model_file")

    for em_file, fx_file in em_prov.items():
        rb_file = flex_prov.get(fx_file)
        if rb_file is None or rb_file not in rb.index or fx_file not in fx.index:
            continue
        r, f_, e = rb.loc[rb_file], fx.loc[fx_file], em.loc[em_file]
        rec = dict(condition=cond, rigidbody=rb_file, flexref=fx_file, emref=em_file)
        for m in METRICS + ENERGY:
            if m in rb.columns:
                rec[f"rigid_{m}"] = float(r[m]) if pd.notna(r[m]) else None
                rec[f"flex_{m}"] = float(f_[m]) if pd.notna(f_[m]) else None
                rec[f"em_{m}"] = float(e[m]) if pd.notna(e[m]) else None
        rec["d_dockq_flex"] = rec["flex_dockq"] - rec["rigid_dockq"]
        rec["d_dockq_em"] = rec["em_dockq"] - rec["flex_dockq"]
        rec["d_dockq_total"] = rec["em_dockq"] - rec["rigid_dockq"]
        rec["d_score_flex"] = rec["flex_score"] - rec["rigid_score"]
        rec["d_score_em"] = rec["em_score"] - rec["flex_score"]
        rec["verdict_flex"] = ("improved" if rec["d_dockq_flex"] > 0.01
                               else "worsened" if rec["d_dockq_flex"] < -0.01 else "unchanged")
        rec["verdict_em"] = ("improved" if rec["d_dockq_em"] > 0.01
                             else "worsened" if rec["d_dockq_em"] < -0.01 else "unchanged")
        all_track_rows.append(rec)

    # ---------------- seletop bias ----------------
    rbd = caps["1_rigidbody"]
    selected = rbd[rbd.model_file.isin(sel)]
    notsel = rbd[~rbd.model_file.isin(sel)]
    n_dup_scores = int(rbd.score.duplicated().sum())
    uniq_energy = rbd.drop_duplicates(subset=[c for c in ENERGY if c in rbd.columns])
    bias_rows.append(dict(
        condition=cond,
        n_rigid=len(rbd), n_selected=len(sel),
        n_distinct_score=int(rbd.score.nunique()),
        n_distinct_energy_vector=len(uniq_energy),
        n_duplicate_score_rows=n_dup_scores,
        selected_dockq_median=round(float(selected.dockq.median()), 4),
        notselected_dockq_median=round(float(notsel.dockq.median()), 4),
        selected_dockq_best=round(float(selected.dockq.max()), 4),
        notselected_dockq_best=round(float(notsel.dockq.max()), 4),
        best_rigid_dockq=round(float(rbd.dockq.max()), 4),
        best_rigid_was_selected=bool(rbd.loc[rbd.dockq.idxmax(), "model_file"] in sel),
        n_tied_at_best_dockq=int((rbd.dockq == rbd.dockq.max()).sum()),
        n_selected_from_best_tie=int(selected.dockq.eq(rbd.dockq.max()).sum()),
        n_distinct_dockq_selected=int(selected.dockq.nunique()),
        n_distinct_dockq_all=int(rbd.dockq.nunique())))
    log(f"\n  SELETOP BIAS")
    log(f"    selected   DockQ median {selected.dockq.median():.3f}  best {selected.dockq.max():.3f}")
    log(f"    not sel.   DockQ median {notsel.dockq.median():.3f}  best {notsel.dockq.max():.3f}")
    log(f"    best rigid-body model selected? {bias_rows[-1]['best_rigid_was_selected']}")
    log(f"    200 models -> {bias_rows[-1]['n_distinct_energy_vector']} distinct energy vectors, "
        f"{bias_rows[-1]['n_distinct_dockq_all']} distinct DockQ values")
    log(f"    selected 20 contain {bias_rows[-1]['n_distinct_dockq_selected']} distinct DockQ values")

stage = pd.concat(all_stage_rows, ignore_index=True)
keep = ["condition", "stage", "model_file", "caprieval_rank"] + \
       [c for c in METRICS + ENERGY if c in stage.columns]
stage[keep].to_csv(R / "raw_results/30_haddock_stage_models.csv", index=False)

track = pd.DataFrame(all_track_rows)
track.to_csv(R / "raw_results/30_haddock_tracked_models.csv", index=False)
pd.DataFrame(bias_rows).to_csv(R / "raw_results/30_haddock_seletop_bias.csv", index=False)

log("")
log("=" * 78)
log("PAIRED CHANGE — same model, before vs after each stage")
log("=" * 78)
for cond, g in track.groupby("condition"):
    log(f"\n--- {cond}  (n={len(g)} tracked models)")
    for lab, col in [("rigid -> flexref", "d_dockq_flex"),
                     ("flexref -> emref", "d_dockq_em"),
                     ("rigid -> emref (total)", "d_dockq_total")]:
        v = g[col].dropna()
        imp = int((v > 0.01).sum()); wor = int((v < -0.01).sum()); unch = len(v) - imp - wor
        try:
            p = wilcoxon(v).pvalue if v.abs().sum() > 0 else float("nan")
        except ValueError:
            p = float("nan")
        log(f"  {lab:26s} median {v.median():+.4f}  improved {imp:2d} / worsened {wor:2d} / "
            f"unchanged {unch:2d}  Wilcoxon p={p:.4g}")
        summary_rows.append(dict(condition=cond, transition=lab, n=len(v),
                                 median_delta_dockq=round(float(v.median()), 4),
                                 mean_delta_dockq=round(float(v.mean()), 4),
                                 n_improved=imp, n_worsened=wor, n_unchanged=unch,
                                 wilcoxon_p=None if np.isnan(p) else float(f"{p:.4g}")))
    # does the energy go down while accuracy goes down too?
    for lab, dq, ds in [("flexref", "d_dockq_flex", "d_score_flex"),
                        ("emref", "d_dockq_em", "d_score_em")]:
        sub = g[[dq, ds]].dropna()
        if len(sub) > 3 and sub[ds].nunique() > 2 and sub[dq].nunique() > 2:
            rho = spearmanr(sub[ds], sub[dq]).statistic
            log(f"    {lab}: Spearman(delta score, delta DockQ) = {rho:+.3f}  (n={len(sub)})")
            log(f"      score改善 models: {int((sub[ds] < 0).sum())}/{len(sub)}; "
                f"of those, DockQ improved in {int(((sub[ds] < 0) & (sub[dq] > 0.01)).sum())}")
        else:
            log(f"    {lab}: too few distinct values for a correlation "
                f"(distinct dScore={sub[ds].nunique()}, dDockQ={sub[dq].nunique()})")

pd.DataFrame(summary_rows).to_csv(R / "raw_results/30_haddock_stage_transitions.csv", index=False)

log("")
log("=" * 78)
log("PER-MODEL TABLE (unbound_extended) — the fate of each selected model")
log("=" * 78)
u = track[track.condition == "unbound_extended"].sort_values("rigid_dockq", ascending=False)
cols = ["rigidbody", "rigid_dockq", "flex_dockq", "em_dockq", "d_dockq_flex", "d_dockq_em",
        "rigid_score", "flex_score", "em_score", "verdict_flex", "verdict_em"]
log(u[cols].to_string(index=False))

(R / "logs/30_haddock_stages.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
print("\nwrote raw_results/30_haddock_*.csv and logs/30_haddock_stages.log")


# =============================================================================
# ADDENDUM — the HADDOCK score is NOT the same quantity at every stage.
# The weights change between modules, so "score went from -31.8 to -113.4"
# compares two different functions.  Re-score every structure under ONE weight
# set before making any cross-stage statement.
# Weights read from haddock3 2026.11.0 defaults.yaml and confirmed against the
# run's own params.cfg.
# =============================================================================
WEIGHTS = {
    "1_rigidbody": dict(vdw=0.01, elec=1.0, desolv=1.0, air=0.01, bsa=-0.01),
    "4_flexref":   dict(vdw=1.0,  elec=1.0, desolv=1.0, air=0.1,  bsa=-0.01),
    "6_emref":     dict(vdw=1.0,  elec=0.2, desolv=1.0, air=0.1,  bsa=0.0),
}

log("")
log("=" * 78)
log("ADDENDUM — stage scores are not comparable; re-scoring under common weights")
log("=" * 78)
ss = pd.read_csv(R / "raw_results/30_haddock_stage_models.csv")

# (a) confirm the published score IS sum(w_i * E_i) with that stage's weights
log("\n  (a) verify the score formula per stage")
for st, w in WEIGHTS.items():
    g = ss[ss.stage == st]
    recomputed = sum(g[k] * v for k, v in w.items())
    dmax = float((recomputed - g.score).abs().max())
    log(f"      {st:12s} n={len(g):3d}  max|recomputed - published| = {dmax:.4f}  "
        f"-> {'MATCHES' if dmax < 0.01 else 'DOES NOT MATCH'}")

# (b) same structures, every weight set
log("\n  (b) re-score each stage's structures under ALL three weight sets")
rows = []
for st in WEIGHTS:
    for cond in CONDS:
        g = ss[(ss.stage == st) & (ss.condition == cond)]
        if g.empty:
            continue
        rec = dict(condition=cond, stage=st, n=len(g), published_score_median=round(float(g.score.median()), 3))
        for wn, w in WEIGHTS.items():
            v = sum(g[k] * vv for k, vv in w.items())
            rec[f"score_under_{wn}_median"] = round(float(v.median()), 3)
        rows.append(rec)
rt = pd.DataFrame(rows)
rt.to_csv(R / "raw_results/30_haddock_common_weight_scores.csv", index=False)
log(rt.to_string(index=False))

log("\n  (c) the tracked groups, re-scored under the FLEXREF weight set only")
for cond in CONDS:
    log(f"\n    --- {cond}")
    for st in WEIGHTS:
        g = ss[(ss.stage == st) & (ss.condition == cond)]
        w = WEIGHTS["4_flexref"]
        v = sum(g[k] * vv for k, vv in w.items())
        log(f"      {LABEL[st]:34s} common-weight score: median {v.median():9.3f}  "
            f"best {v.min():9.3f}   (published median {g.score.median():9.3f})")

log("\n  (d) restraint energy (AIR) is what refinement actually drove down")
for cond in CONDS:
    log(f"    --- {cond}")
    for st in WEIGHTS:
        g = ss[(ss.stage == st) & (ss.condition == cond)]
        log(f"      {LABEL[st]:34s} AIR median {g.air.median():9.3f}   "
            f"vdw {g.vdw.median():8.3f}   elec {g.elec.median():9.3f}   "
            f"desolv {g.desolv.median():7.3f}")

(R / "logs/30_haddock_stages.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
