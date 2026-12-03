#!/usr/bin/env python3
"""Does 'interface pLDDT beats ipTM' survive the official DockQ scale?

Joins the existing confidence JSON values (peptide_pipeline results/08) to the
re-scored DockQ values.  CPU only; no structure is re-predicted.

Two questions are kept strictly apart:
  (Q1) BETWEEN complexes - can a confidence value rank different targets?
  (Q2) WITHIN one complex - can it pick the best of several models?
Only mdm2p53 P1b has >1 model per complex, so Q2 is answerable there alone.
"""
from __future__ import annotations
import json, pathlib
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

R = pathlib.Path(__file__).resolve().parent.parent
PEP = pathlib.Path("/home/nudge/Project/peptide_pipeline")
MDM2 = pathlib.Path("/home/nudge/Project/elix/mdm2p53")
RNG = np.random.default_rng(20261201)
LOG: list[str] = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def boot_rho(x, y, n=10000):
    x, y = np.asarray(x, float), np.asarray(y, float)
    out = []
    for _ in range(n):
        i = RNG.integers(0, len(x), len(x))
        if len(set(x[i])) < 3 or len(set(y[i])) < 3:
            continue
        out.append(spearmanr(x[i], y[i]).statistic)
    return (round(float(np.percentile(out, 2.5)), 3),
            round(float(np.percentile(out, 97.5)), 3))


def perm_p(x, y, n=10000):
    obs = abs(spearmanr(x, y).statistic)
    y = np.asarray(y, float)
    cnt = sum(abs(spearmanr(x, RNG.permutation(y)).statistic) >= obs for _ in range(n))
    return (cnt + 1) / (n + 1)


METRICS = [("complex_iplddt", "계면 pLDDT"), ("iptm", "ipTM"),
           ("complex_ipde", "계면 PDE"), ("confidence_score", "confidence_score"),
           ("complex_plddt", "complex pLDDT"), ("pair_iptm_01", "사슬 0-1 ipTM"),
           ("complex_pde", "complex PDE"), ("ptm", "pTM")]

log("=" * 78)
log("Q1 — BETWEEN complexes: confidence vs accuracy, on three DockQ scales")
log("=" * 78)

conf = pd.read_csv(PEP / "results/08_confidence_scores.csv")
conf = conf[conf.used == 1].copy()
dq = pd.read_csv(R / "raw_results/20_dockq_three_scales.csv")
j = conf.merge(dq[["pdb_id", "inhouse_dockq", "official_dockq", "capri_pep_dockq"]],
               on="pdb_id", how="left")
log(f"confidence rows used by the repo: {len(conf)}   joined: {len(j)}")

rows = []
for col, scale in [("inhouse_dockq", "in-house"), ("official_dockq", "official"),
                   ("capri_pep_dockq", "capri_peptide")]:
    y = pd.to_numeric(j[col], errors="coerce")
    for m, lab in METRICS:
        x = pd.to_numeric(j[m], errors="coerce")
        ok = x.notna() & y.notna()
        if ok.sum() < 10:
            continue
        xv, yv = x[ok].to_numpy(), y[ok].to_numpy()
        rho = spearmanr(xv, yv).statistic
        lo, hi = boot_rho(xv, yv)
        sign = -1 if rho < 0 else 1
        rows.append(dict(scale=scale, metric=lab, column=m, n=int(ok.sum()),
                         spearman=round(float(rho), 3), ci95_low=lo, ci95_high=hi,
                         perm_p=round(perm_p(xv, yv), 5),
                         auc_dockq_ge_023=round(float(roc_auc_score(
                             (yv >= 0.23).astype(int), sign * xv)), 3)
                         if len(set(yv >= 0.23)) > 1 else None,
                         auc_dockq_ge_080=round(float(roc_auc_score(
                             (yv >= 0.80).astype(int), sign * xv)), 3)
                         if len(set(yv >= 0.80)) > 1 else None))
t = pd.DataFrame(rows)
t.to_csv(R / "raw_results/22_confidence_between_complexes.csv", index=False)
for scale in ["in-house", "official", "capri_peptide"]:
    log(f"\n--- DockQ scale: {scale}")
    log(t[t.scale == scale].drop(columns=["scale", "column"]).to_string(index=False))

log("\n" + "=" * 78)
log("순위 비교 — 계면 pLDDT 가 ipTM 보다 나은가, 눈금마다")
log("=" * 78)
cmp_rows = []
for scale in ["in-house", "official", "capri_peptide"]:
    s = t[t.scale == scale].set_index("metric")
    ip, pl = s.loc["ipTM"], s.loc["계면 pLDDT"]
    # paired bootstrap on the DIFFERENCE of the two correlations
    col = {"in-house": "inhouse_dockq", "official": "official_dockq",
           "capri_peptide": "capri_pep_dockq"}[scale]
    y = pd.to_numeric(j[col], errors="coerce")
    a = pd.to_numeric(j["iptm"], errors="coerce")
    b = pd.to_numeric(j["complex_iplddt"], errors="coerce")
    ok = y.notna() & a.notna() & b.notna()
    yv, av, bv = y[ok].to_numpy(), a[ok].to_numpy(), b[ok].to_numpy()
    diffs = []
    for _ in range(10000):
        i = RNG.integers(0, len(yv), len(yv))
        if len(set(yv[i])) < 3:
            continue
        diffs.append(spearmanr(bv[i], yv[i]).statistic - spearmanr(av[i], yv[i]).statistic)
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    cmp_rows.append(dict(scale=scale, n=int(ok.sum()),
                         rho_iptm=ip.spearman, rho_interface_plddt=pl.spearman,
                         delta_rho=round(float(pl.spearman - ip.spearman), 3),
                         delta_ci95_low=round(float(lo), 3), delta_ci95_high=round(float(hi), 3),
                         auc80_iptm=ip.auc_dockq_ge_080, auc80_iplddt=pl.auc_dockq_ge_080,
                         verdict=("계면 pLDDT 가 유의하게 낫다" if lo > 0
                                  else "구분 안 됨 (CI 가 0 포함)")))
ct = pd.DataFrame(cmp_rows)
ct.to_csv(R / "raw_results/22_iplddt_vs_iptm_paired.csv", index=False)
log(ct.to_string(index=False))

log("\n" + "=" * 78)
log("Q2 — WITHIN one complex: model selection (mdm2p53 P1b, 15 models x 2 conditions)")
log("   official DockQ already in the source JSON (DockQ 2.1.3 was used there)")
log("=" * 78)
m = json.loads((MDM2 / "results/out/dev/p1/interface_metrics.json").read_text())
pm = pd.DataFrame(m["dockq_by_model_seed"])
rows = []
for native in ["1YCR", "4HFZ"]:
    for cond in ["msa", "single_seq", "ALL"]:
        s = pm[(pm.native == native) & ((pm.condition == cond) if cond != "ALL" else True)]
        for metric in ["iptm", "ptm", "complex_iplddt", "interface_iptm_mean"]:
            rho = spearmanr(s[metric], s.dockq).statistic
            lo, hi = boot_rho(s[metric].to_numpy(), s.dockq.to_numpy())
            o = s.sort_values(metric, ascending=False)
            rows.append(dict(native=native, condition=cond, n=len(s), metric=metric,
                             spearman=round(float(rho), 3), ci95_low=lo, ci95_high=hi,
                             ci_excludes_zero=bool(lo > 0 or hi < 0),
                             top1_dockq=round(float(o.dockq.iloc[0]), 3),
                             median_dockq=round(float(s.dockq.median()), 3),
                             best_dockq=round(float(s.dockq.max()), 3),
                             gain_over_median=round(float(o.dockq.iloc[0] - s.dockq.median()), 3),
                             oracle_gap=round(float(s.dockq.max() - o.dockq.iloc[0]), 3)))
w = pd.DataFrame(rows)
w.to_csv(R / "raw_results/22_confidence_within_complex.csv", index=False)
log(w.to_string(index=False))
log("")
g = w[w.metric.isin(["iptm", "complex_iplddt", "ptm", "interface_iptm_mean"])]
same = g[g.condition == "msa"]            # one target, ONE MSA regime
mixed = g[g.condition != "msa"]           # mixes MSA / no-MSA, or is the no-MSA arm
log(f"★ 같은 표적 · 같은 MSA 체제(msa only): CI 가 0 을 제외하는 칸 "
    f"{int(same.ci_excludes_zero.sum())}/{len(same)}  -> 모델 순위를 매기지 못한다")
log(f"★ 체제를 섞거나 단일서열 쪽을 보면: {int(mixed.ci_excludes_zero.sum())}/{len(mixed)} 칸이 0 제외")
exc = g[g.ci_excludes_zero]
log(f"   그 칸은 전부 정답={sorted(set(exc.native))}, 조건={sorted(set(exc.condition))} "
    f"-> ipTM 이 잡는 것은 모델 품질이 아니라 'MSA 가 있었나' 라는 체제 차이다")
log(f"★ 선택 이득 범위 {g.gain_over_median.min():+.3f} ~ {g.gain_over_median.max():+.3f} DockQ")
log(f"★ 오라클 간격 범위 {g.oracle_gap.min():.3f} ~ {g.oracle_gap.max():.3f} DockQ")
log(f"   -> 이득은 오라클 간격의 "
    f"{100*abs(g.gain_over_median).max()/g.oracle_gap.max():.0f}% 미만이다")

(R / "logs/22_confidence_recheck.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
print("\nwrote raw_results/22_*.csv and logs/22_confidence_recheck.log")
