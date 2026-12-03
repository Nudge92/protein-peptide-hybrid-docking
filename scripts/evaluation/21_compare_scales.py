#!/usr/bin/env python3
"""Does the scoring scale change the conclusions?  CPU only, no new structures.

Reads raw_results/20_dockq_three_scales.csv and re-derives every published
benchmark conclusion on all three scales, using peptide_pipeline's OWN filter
and cluster-aggregation code so the only thing that changes is the metric.
"""
from __future__ import annotations
import csv, importlib.util, pathlib, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu, wilcoxon

R = pathlib.Path(__file__).resolve().parent.parent
PEP = pathlib.Path("/home/nudge/Project/peptide_pipeline")
LOG: list[str] = []


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


spec = importlib.util.spec_from_file_location("cmp07", PEP / "scripts/07d_compare.py")
cmp07 = importlib.util.module_from_spec(spec)
sys.argv = ["07d"]
spec.loader.exec_module(cmp07)

d = pd.read_csv(R / "raw_results/20_dockq_three_scales.csv")
SCALES = [("inhouse_dockq", "in-house (CA, 5 A)"),
          ("official_dockq", "official DockQ 2.1.3"),
          ("capri_pep_dockq", "official --capri_peptide")]

log("=" * 78)
log("1. SCORING COVERAGE")
log("=" * 78)
cov = []
for col, lab in SCALES:
    v = pd.to_numeric(d[col], errors="coerce")
    cov.append(dict(scale=lab, column=col, n_scored=int(v.notna().sum()),
                    n_missing=int(v.isna().sum()),
                    missing_ids=" ".join(sorted(d.loc[v.isna(), "pdb_id"]))))
ct = pd.DataFrame(cov)
ct.to_csv(R / "raw_results/21_coverage_by_scale.csv", index=False)
log(ct.to_string(index=False))

log("")
log("=" * 78)
log("2. AGREEMENT BETWEEN SCALES (pairs scored on both)")
log("=" * 78)
rows = []
for a, la in SCALES:
    for b, lb in SCALES:
        if a >= b:
            continue
        x = pd.to_numeric(d[a], errors="coerce")
        y = pd.to_numeric(d[b], errors="coerce")
        m = x.notna() & y.notna()
        diff = (y[m] - x[m])
        rho, p = spearmanr(x[m], y[m])
        rows.append(dict(scale_a=la, scale_b=lb, n=int(m.sum()),
                         spearman=round(float(rho), 4), pearson=round(float(np.corrcoef(x[m], y[m])[0, 1]), 4),
                         median_diff_b_minus_a=round(float(diff.median()), 4),
                         mean_diff=round(float(diff.mean()), 4),
                         sd_diff=round(float(diff.std(ddof=1)), 4),
                         max_abs_diff=round(float(diff.abs().max()), 4),
                         max_abs_diff_id=d.loc[diff.abs().idxmax(), "pdb_id"],
                         loa_lower=round(float(diff.mean() - 1.96 * diff.std(ddof=1)), 4),
                         loa_upper=round(float(diff.mean() + 1.96 * diff.std(ddof=1)), 4)))
at = pd.DataFrame(rows)
at.to_csv(R / "raw_results/21_scale_agreement.csv", index=False)
log(at.to_string(index=False))


def capri(x):
    if not np.isfinite(x):
        return "unscored"
    return ("high" if x >= 0.80 else "medium" if x >= 0.49
            else "acceptable" if x >= 0.23 else "incorrect")


log("")
log("=" * 78)
log("3. CAPRI CLASS CHANGES (the thing that actually matters for a benchmark)")
log("=" * 78)
chg = []
for col, lab in SCALES[1:]:
    x = pd.to_numeric(d["inhouse_dockq"], errors="coerce")
    y = pd.to_numeric(d[col], errors="coerce")
    m = x.notna() & y.notna()
    ca, cb = x[m].map(capri), y[m].map(capri)
    n_chg = int((ca != cb).sum())
    chg.append(dict(scale=lab, n=int(m.sum()), n_class_changed=n_chg,
                    pct_changed=round(100 * n_chg / max(int(m.sum()), 1), 1)))
    for i in x[m].index[(ca != cb).to_numpy()]:
        log(f"    {d.loc[i,'pdb_id']:6s} {d.loc[i,'set']:11s} "
            f"in-house {x[i]:.3f} ({capri(x[i])}) -> {lab} {y[i]:.3f} ({capri(y[i])})")
    log("")
gt = pd.DataFrame(chg)
gt.to_csv(R / "raw_results/21_capri_class_changes.csv", index=False)
log(gt.to_string(index=False))

log("")
log("=" * 78)
log("4. PUBLISHED CONCLUSIONS RE-DERIVED ON EACH SCALE")
log("   (peptide_pipeline filters F1/F2/F3 + receptor-cluster medians, its own code)")
log("=" * 78)


def kept_clusters(scale_col, subset):
    """Apply the repo's own keep()/by_cluster() with DockQ replaced by `scale_col`.

    The peptide-sequence columns MUST be carried through: the repo's
    scored_pep_len() counts standard amino acids in pep_seq_used/pep_seq and only
    falls back to pep_len.  Dropping them silently changes the 3-9 aa length
    window and therefore the cluster count.
    """
    rows = []
    for _, r in d[d.set == subset].iterrows():
        v = pd.to_numeric(pd.Series([r[scale_col]]), errors="coerce").iloc[0]
        src = SRC.get(r.pdb_id, {})
        rows.append({"pdb_id": r.pdb_id, "cluster_id": src.get("cluster_id") or r.pdb_id,
                     "dockq": "" if not np.isfinite(v) else v,
                     "lrmsd": r.get("official_lrmsd") if scale_col != "inhouse_dockq"
                              else r.get("inhouse_lrmsd"),
                     "pep_seq": src.get("pep_seq", ""),
                     "pep_seq_used": src.get("pep_seq_used", ""),
                     "pep_len": r.pep_len,
                     "n_native_contacts": src.get("n_native_contacts", 999)})
    kept, drop = cmp07.keep(rows)
    return cmp07.by_cluster(kept), drop


# the published filter needs cluster_id, peptide sequences and native-contact counts:
# carry the WHOLE source row so nothing the repo's keep() reads is lost.
SRC = {}
for f in ("results/03_merged_scores.csv", "results/07_postcutoff_scores.csv"):
    for r in csv.DictReader(open(PEP / f)):
        SRC[r["pdb_id"]] = r
d["cluster_id"] = d.pdb_id.map(lambda i: SRC.get(i, {}).get("cluster_id"))

concl = []
for col, lab in SCALES:
    c49, _ = kept_clusters(col, "set49")
    cpc, _ = kept_clusters(col, "postcutoff")
    lm = lambda s: [r for r in s if cmp07.LEN_LO <= r["_pep"] <= cmp07.LEN_HI]
    A, B = lm(c49), lm(cpc)
    a49, apc = cmp07.agg(A), cmp07.agg(B)
    mw = mannwhitneyu([r["_dockq"] for r in A], [r["_dockq"] for r in B],
                      alternative="two-sided") if A and B else None
    md, lo, hi = cmp07.boot_diff([r["_dockq"] for r in A], [r["_dockq"] for r in B])
    concl.append(dict(
        scale=lab,
        set49_clusters=a49["n"], set49_median=a49["dockq_med"],
        set49_high=f"{a49['n_high']}/{a49['n']}",
        postcutoff_clusters=apc["n"], postcutoff_median=apc["dockq_med"],
        postcutoff_high=f"{apc['n_high']}/{apc['n']}",
        diff_median=md, ci95_low=lo, ci95_high=hi,
        mwu_p=round(float(mw.pvalue), 4) if mw else None,
        verdict="구분 안 됨" if (lo <= 0 <= hi) else "구분됨"))
cc = pd.DataFrame(concl)
cc.to_csv(R / "raw_results/21_conclusions_by_scale.csv", index=False)
log("\nA. 학습창 안(set49) vs 밖(post-cutoff), 길이 맞춤 3-9 aa, 묶음 단위")
log(cc.to_string(index=False))

log("\nB. 공폴딩 vs 도킹 — 같은 분자 짝지은 검정 (도킹은 in-house 눈금만 존재)")
dock = {}
for f, st in (("results/03b_docking_D2.csv", "set49"),
              ("results/03b_docking_D2_postcutoff.csv", "postcutoff")):
    for r in csv.DictReader(open(PEP / f)):
        try:
            dock[(st, r["pdb_id"])] = float(r["dockq"])
        except (TypeError, ValueError):
            pass
rows = []
for col, lab in SCALES:
    for st in ("set49", "postcutoff"):
        pairs = []
        for _, r in d[d.set == st].iterrows():
            v = pd.to_numeric(pd.Series([r[col]]), errors="coerce").iloc[0]
            k = (st, r.pdb_id)
            if np.isfinite(v) and k in dock:
                pairs.append((v, dock[k]))
        if len(pairs) < 5:
            continue
        a = np.array([p[0] for p in pairs]); b = np.array([p[1] for p in pairs])
        w = wilcoxon(a, b)
        rows.append(dict(scale=lab, set=st, n_paired=len(pairs),
                         cofolding_median=round(float(np.median(a)), 4),
                         docking_median=round(float(np.median(b)), 4),
                         cofolding_wins=int((a > b).sum()),
                         wilcoxon_p=float(f"{w.pvalue:.3g}")))
bt = pd.DataFrame(rows)
bt.to_csv(R / "raw_results/21_cofolding_vs_docking_by_scale.csv", index=False)
log(bt.to_string(index=False))

(R / "logs/21_compare_scales.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
print("\nwrote raw_results/21_*.csv and logs/21_compare_scales.log")
