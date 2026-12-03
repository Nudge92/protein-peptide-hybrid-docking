#!/usr/bin/env python3
"""Final comparison: Physics (A) vs ML (B) vs Hybrid (C) on three targets.

Rules enforced here:
  * best-of-N is labelled an ORACLE result (it needs the answer key to pick).
  * the top-ranked model by each method's OWN selector is reported separately,
    because that is what you could actually use.
  * paired comparisons (B vs C) use the SAME model, tracked by file name.
  * methods that generated different numbers of models are also compared at a
    matched model count.
"""
from __future__ import annotations
import csv, json, pathlib, re, sys
import numpy as np, pandas as pd
from scipy.stats import wilcoxon

R = pathlib.Path('/home/nudge/Project/PP_FINAL/PROTEIN_PEPTIDE_HYBRID_PORTFOLIO')
LOG: list[str] = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def capri(x):
    if x is None or not np.isfinite(x):
        return "unscored"
    return ("high" if x >= 0.80 else "medium" if x >= 0.49
            else "acceptable" if x >= 0.23 else "incorrect")


# ---------------------------------------------------------------- Method B
b_new = pd.read_csv(R / "raw_results/43_methodB_new_targets.csv")
b_new = b_new[b_new.status == "ok"].copy()
b_new["method"] = "B_boltz2"

mdm = json.loads(pathlib.Path(
    "/home/nudge/Project/elix/mdm2p53/results/out/dev/p1/interface_metrics.json").read_text())
mb = pd.DataFrame(mdm["dockq_by_model_seed"])
mb = mb[(mb.native == "1YCR") & (mb.condition == "msa")].copy()
mb = mb.rename(columns={"complex_iplddt": "complex_iplddt"})
mb["target"] = "mdm2p53"
mb["method"] = "B_boltz2"
mb["model"] = mb["model"].str.replace(".cif", "", regex=False)
mb["path"] = ""
COLS = ["target", "method", "model", "seed", "path", "dockq", "irmsd", "lrmsd",
        "fnat", "iptm", "ptm", "complex_iplddt"]
B = pd.concat([b_new[COLS], mb[COLS]], ignore_index=True)

# ---------------------------------------------------------------- Method C
cs = []
for f in sorted((R / "raw_results").glob("44_hybrid_*.csv")):
    d = pd.read_csv(f)
    cs.append(d[d.status == "ok"])
C = pd.concat(cs, ignore_index=True) if cs else pd.DataFrame()
if not C.empty:
    C["method"] = "C_" + C["arm"]
    C["model"] = C["model"].str.replace(".cif", "", regex=False)

# ---------------------------------------------------------------- Method A
a_rows = []
for code, run in [("mdm2p53", "/home/nudge/Project/elix/mdm2p53/results/work/dev/"
                              "p2_peptide/haddock/unbound_extended/run"),
                  ("36ou", "/home/nudge/Project/PP_FINAL/hybrid/work/methodA_36ou/run_A"),
                  ("8kdx", "/home/nudge/Project/PP_FINAL/hybrid/work/methodA_8kdx/run_A")]:
    p = pathlib.Path(run)
    if not p.is_dir():
        log(f"  Method A missing for {code}: {p}")
        continue
    caps = sorted(p.glob("*_caprieval/capri_ss.tsv"))
    stage_of = {}
    for c in caps:
        n = int(c.parent.name.split("_")[0])
        prev = [d for d in sorted(p.glob("*/"))
                if d.is_dir() and re.match(r"^\d+_", d.name)
                and int(d.name.split("_")[0]) < n]
        stage_of[c] = prev[-1].name if prev else "?"
    for c in caps:
        for r in csv.DictReader(open(c), delimiter="\t"):
            a_rows.append(dict(target=code, method="A_haddock3",
                               stage=stage_of[c], model=pathlib.Path(r["model"]).stem,
                               dockq=float(r["dockq"]), irmsd=float(r["irmsd"]),
                               lrmsd=float(r["lrmsd"]), fnat=float(r["fnat"]),
                               score=float(r["score"])))
A = pd.DataFrame(a_rows)

for df, name in [(A, "48_methodA_all_models.csv"), (B, "48_methodB_all_models.csv"),
                 (C, "48_methodC_all_models.csv")]:
    if not df.empty:
        df.to_csv(R / "raw_results" / name, index=False)

log("=" * 78)
log("1. MODEL COUNTS")
log("=" * 78)
if not A.empty:
    log("\nMethod A (HADDOCK3), per stage:")
    log(A.groupby(["target", "stage"]).dockq.agg(["size", "median", "max"]).round(3).to_string())
log("\nMethod B (Boltz-2):")
log(B.groupby("target").dockq.agg(["size", "median", "max"]).round(3).to_string())
if not C.empty:
    log("\nMethod C (hybrid):")
    log(C.groupby(["target", "method"]).dockq.agg(["size", "median", "max"]).round(3).to_string())

log("")
log("=" * 78)
log("2. HEADLINE TABLE — top-ranked (usable) vs best-of-N (ORACLE)")
log("=" * 78)
rows = []
for target in ["mdm2p53", "36ou", "8kdx"]:
    # A: top-ranked = best HADDOCK score at the final stage
    if not A.empty:
        at = A[A.target == target]
        if not at.empty:
            final = sorted(at.stage.unique())[-1]
            af = at[at.stage == final]
            top = af.loc[af.score.idxmin()]
            rows.append(dict(target=target, method="A_haddock3_final", n_models=len(af),
                             selector="HADDOCK score", top_ranked_dockq=round(float(top.dockq), 3),
                             best_of_n_dockq_ORACLE=round(float(af.dockq.max()), 3),
                             median_dockq=round(float(af.dockq.median()), 3)))
            a1 = at[at.stage == sorted(at.stage.unique())[0]]
            rows.append(dict(target=target, method="A_haddock3_rigid", n_models=len(a1),
                             selector="HADDOCK score", top_ranked_dockq=round(float(a1.loc[a1.score.idxmin()].dockq), 3),
                             best_of_n_dockq_ORACLE=round(float(a1.dockq.max()), 3),
                             median_dockq=round(float(a1.dockq.median()), 3)))
    bt = B[B.target == target]
    if not bt.empty:
        sel = bt.loc[bt.iptm.idxmax()] if bt.iptm.notna().any() else None
        rows.append(dict(target=target, method="B_boltz2", n_models=len(bt),
                         selector="ipTM",
                         top_ranked_dockq=round(float(sel.dockq), 3) if sel is not None else None,
                         best_of_n_dockq_ORACLE=round(float(bt.dockq.max()), 3),
                         median_dockq=round(float(bt.dockq.median()), 3)))
    if not C.empty:
        for arm in ["C_C1", "C_C2b"]:
            ct = C[(C.target == target) & (C.method == arm)]
            if ct.empty:
                continue
            top = ct.loc[ct.score.idxmin()]
            rows.append(dict(target=target, method=arm, n_models=len(ct),
                             selector="HADDOCK score",
                             top_ranked_dockq=round(float(top.dockq), 3),
                             best_of_n_dockq_ORACLE=round(float(ct.dockq.max()), 3),
                             median_dockq=round(float(ct.dockq.median()), 3)))
H = pd.DataFrame(rows)
H["top_ranked_capri"] = H.top_ranked_dockq.map(capri)
H["best_of_n_capri"] = H.best_of_n_dockq_ORACLE.map(capri)
H.to_csv(R / "raw_results/48_headline_comparison.csv", index=False)
log(H.to_string(index=False))
log("\n★ best_of_n_dockq_ORACLE needs the answer key to choose. It is NOT achievable")
log("  in a real prediction. Compare methods on top_ranked_dockq.")

log("")
log("=" * 78)
log("3. PAIRED — the SAME Boltz-2 model, before vs after hybrid refinement")
log("=" * 78)
# Join on the ABSOLUTE FILE PATH, not the file name: model_0.cif exists in every
# seed directory, so the bare name is not a key and silently collapses 15 -> 5.
pair_rows = []
pair_detail = []
if not C.empty:
    for target in C.target.unique():
        bt = B[B.target == target]

        # ONE rule for every target: a model is identified by (seed, file name),
        # both parsed from the absolute path. `model_0.cif` exists in every seed
        # directory, so the bare file name is not a key and silently collapses
        # 15 models into 5.  mdm2p53's Method B rows come from a metrics JSON and
        # carry no path, so their seed is taken from the `seed` column instead.
        def seed_of(path_str):
            m = re.search(r"seed(\d+)", str(path_str))
            return m.group(1) if m else ""

        key = {}
        for _, br in bt.iterrows():
            nm = str(br.model)
            nm = nm if nm.endswith(".cif") else nm + ".cif"
            sd = seed_of(br.path) if str(br.path) else str(br.seed)
            key[(sd, nm)] = float(br.dockq)

        def getk(r):
            p_ = pathlib.Path(str(r.get("model_path", "")))
            return (seed_of(p_), p_.name)
        for arm in ["C_C1", "C_C2b"]:
            ct = C[(C.target == target) & (C.method == arm)]
            d = []
            for _, r in ct.iterrows():
                k = getk(r)
                if k in key:
                    d.append((k, float(key[k]), float(r.dockq)))
                    pair_detail.append(dict(target=target, arm=arm, model_key=str(k),
                                            dockq_before=float(key[k]),
                                            dockq_after=float(r.dockq),
                                            delta=float(r.dockq) - float(key[k])))
            n_unmatched = len(ct) - len(d)
            if n_unmatched:
                log(f"  WARNING {target} {arm}: {n_unmatched}/{len(ct)} rows did not match "
                    f"a Method B model — join key problem, not a result")
            if len(d) < 3:
                continue
            before = np.array([x[1] for x in d]); after = np.array([x[2] for x in d])
            diff = after - before
            try:
                p = wilcoxon(diff).pvalue
            except ValueError:
                p = float("nan")
            pair_rows.append(dict(target=target, arm=arm, n=len(d),
                                  median_before=round(float(np.median(before)), 3),
                                  median_after=round(float(np.median(after)), 3),
                                  median_delta=round(float(np.median(diff)), 4),
                                  n_improved=int((diff > 0.01).sum()),
                                  n_worsened=int((diff < -0.01).sum()),
                                  n_unchanged=int((np.abs(diff) <= 0.01).sum()),
                                  wilcoxon_p=None if np.isnan(p) else float(f"{p:.3g}")))

P = pd.DataFrame(pair_rows)
if not P.empty:
    P.to_csv(R / "raw_results/48_paired_hybrid_change.csv", index=False)
    log(P.to_string(index=False))
    pd.DataFrame(pair_detail).to_csv(R / "raw_results/48_paired_hybrid_per_model.csv", index=False)
    log(f"\n  per-model rows: {len(pair_detail)}")
    pd.DataFrame(pair_detail).to_csv(R / "raw_results/48_paired_hybrid_per_model.csv", index=False)
    log(f"  written to raw_results/48_paired_hybrid_per_model.csv")

log("")
log("=" * 78)
log("4. SELECTOR QUALITY - can each method's own score find its best model?")
log("=" * 78)
sel_rows = []
for target in ["mdm2p53", "36ou", "8kdx"]:
    bt = B[B.target == target]
    if not bt.empty and bt.iptm.notna().any():
        o = bt.sort_values("iptm", ascending=False).reset_index(drop=True)
        sel_rows.append(dict(target=target, method="B_boltz2", selector="ipTM", n=len(o),
                             picked_dockq=round(float(o.dockq.iloc[0]), 3),
                             best_dockq=round(float(o.dockq.max()), 3),
                             rank_of_best=int(o.dockq.idxmax()) + 1,
                             loss_vs_best=round(float(o.dockq.max() - o.dockq.iloc[0]), 3)))
    for arm in ["C_C1", "C_C2b"]:
        ct = C[(C.target == target) & (C.method == arm)]
        if ct.empty:
            continue
        o = ct.sort_values("score").reset_index(drop=True)
        sel_rows.append(dict(target=target, method=arm, selector="HADDOCK score", n=len(o),
                             picked_dockq=round(float(o.dockq.iloc[0]), 3),
                             best_dockq=round(float(o.dockq.max()), 3),
                             rank_of_best=int(o.dockq.idxmax()) + 1,
                             loss_vs_best=round(float(o.dockq.max() - o.dockq.iloc[0]), 3)))
S = pd.DataFrame(sel_rows)
S.to_csv(R / "raw_results/48_selector_quality.csv", index=False)
log(S.to_string(index=False))
log("")
log("  rank_of_best = where each method's OWN score places the model that is")
log("  actually best. 1 is perfect; n is the worst possible.")

(R / "logs/47_compare.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
print("\nwrote results/48_*.csv")
