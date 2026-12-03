#!/usr/bin/env python
"""8단계 — ① 신뢰도 점수가 쓸 수 있는 지표인가 (새 GPU 계산 없음).

PLAN.md 8단계 사전등록을 따른다.

하는 일
  1. runs/ 에 남아 있는 Boltz-2 confidence JSON 128개에서 신뢰도 지표를 되살린다.
     → 3·7단계 CSV 의 iptm 열은 MSA 절단 재실행에 비어 있다(결측 18건).
       JSON 에는 남아 있으므로 GPU 재실행 없이 결측을 메운다.
  2. DockQ 와 짝지어 상관·ROC 를 낸다.
  3. 채점 코드 자체를 양성·음성 대조로 먼저 검사한다.

출력
  results/08_confidence_scores.csv   항목별 신뢰도 + DockQ
  results/08_confidence_analysis.md  판정
  figures/08_iptm_vs_dockq.png       산점도
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
RUNS = ROOT / "runs"

# DockQ 해석 구간 (DockQ 논문)
DOCKQ_ACCEPTABLE = 0.23
DOCKQ_HIGH = 0.80

# 7단계와 같은 걸름 — 양쪽 세트에 동일하게 적용한다
MIN_PEP_LEN = 3
MIN_NATIVE_CONTACTS = 10


# ----------------------------------------------------------------------------
# 0. 채점 코드 대조 — 숫자를 내기 전에 먼저 실패시켜 본다
# ----------------------------------------------------------------------------
def roc_auc(scores: np.ndarray, labels: np.ndarray) -> float:
    """Mann-Whitney U 로 계산한 ROC-AUC. 라벨은 0/1."""
    pos = scores[labels == 1]
    neg = scores[labels == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    u = stats.mannwhitneyu(pos, neg, alternative="greater").statistic
    return float(u / (len(pos) * len(neg)))


def run_controls() -> list[tuple[str, str, bool]]:
    """ROC·상관 코드가 동작하는지 양성·음성 대조로 확인한다."""
    rng = np.random.default_rng(0)
    out = []

    # 양성 A: 완벽한 예측기(라벨 그대로)는 AUC 1.0 이어야 한다
    labels = np.array([0] * 20 + [1] * 20)
    auc = roc_auc(labels.astype(float), labels)
    out.append(("양성 A", f"완벽 예측기 AUC={auc:.3f} (기대 1.000)", abs(auc - 1.0) < 1e-9))

    # 양성 B: 뒤집힌 예측기는 AUC 0.0 이어야 한다 (방향을 잡는지)
    auc = roc_auc(-labels.astype(float), labels)
    out.append(("양성 B", f"뒤집힌 예측기 AUC={auc:.3f} (기대 0.000)", abs(auc) < 1e-9))

    # 음성 C: 무작위 점수는 AUC 0.5 근처여야 한다
    aucs = [roc_auc(rng.normal(size=400), np.array([0] * 200 + [1] * 200)) for _ in range(200)]
    m = float(np.mean(aucs))
    out.append(("음성 C", f"무작위 점수 AUC 평균={m:.3f} (기대 0.500)", abs(m - 0.5) < 0.02))

    # 음성 D: 무작위 쌍의 Spearman 은 0 근처여야 한다
    rhos = [stats.spearmanr(rng.normal(size=60), rng.normal(size=60)).statistic for _ in range(200)]
    m = float(np.mean(rhos))
    out.append(("음성 D", f"무작위 쌍 Spearman 평균={m:+.3f} (기대 0.000)", abs(m) < 0.03))

    return out


# ----------------------------------------------------------------------------
# 1. confidence JSON 수집
# ----------------------------------------------------------------------------
def collect_confidence() -> dict[tuple[str, str], dict]:
    """(set, pdb_id) -> 신뢰도 지표.

    경로 규칙
      runs/s3/o_<pdb>/...                 set49, 표준 프로토콜
      runs/s3c/o_<pdb>/...                set49, MSA 절단 복구
      runs/s7/o_<pdb>/...                 컷오프, 표준
      runs/s7/ot_<pdb>/.../<pdb>_t/...    컷오프, MSA 절단
    """
    stage_to_set = {"s3": "set49", "s3c": "set49", "s7": "postcutoff"}
    found: dict[tuple[str, str], dict] = {}

    for stage, setname in stage_to_set.items():
        base = RUNS / stage
        if not base.is_dir():
            continue
        for jf in sorted(base.rglob("confidence_*_model_0.json")):
            # 파일명: confidence_<name>_model_0.json  (<name> 은 8bzc 또는 8bzc_t)
            name = jf.name[len("confidence_"):-len("_model_0.json")]
            truncated = name.endswith("_t")
            pdb_id = name[:-2] if truncated else name
            protocol = "MSA절단" if (truncated or stage == "s3c") else "표준"

            d = json.loads(jf.read_text())
            pair = d.get("pair_chains_iptm") or {}
            # 사슬 0-1 계면 iptm (단백질-펩타이드 계면)
            pair01 = None
            try:
                pair01 = float(pair["0"]["1"])
            except (KeyError, TypeError, ValueError):
                pair01 = None

            rec = {
                "set": setname,
                "pdb_id": pdb_id,
                "protocol": protocol,
                "stage": stage,
                "iptm": d.get("iptm"),
                "ptm": d.get("ptm"),
                "confidence_score": d.get("confidence_score"),
                "complex_plddt": d.get("complex_plddt"),
                "complex_iplddt": d.get("complex_iplddt"),
                "complex_pde": d.get("complex_pde"),
                "complex_ipde": d.get("complex_ipde"),
                "pair_iptm_01": pair01,
                "json_path": str(jf.relative_to(ROOT)),
            }
            key = (setname, pdb_id)
            # s3c(복구)가 s3(OOM 실패)보다 우선한다 — 실패한 실행의 JSON 은 없지만 방어적으로
            if key in found and found[key]["stage"] == "s3c":
                continue
            found[key] = rec
    return found


# ----------------------------------------------------------------------------
# 2. DockQ 쪽 테이블 읽기
# ----------------------------------------------------------------------------
def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def collect_dockq() -> dict[tuple[str, str], dict]:
    out: dict[tuple[str, str], dict] = {}

    # set49 표준
    for r in csv.DictReader((RESULTS / "03_structure_scores.csv").open()):
        out[("set49", r["pdb_id"])] = {
            "cluster_id": r["cluster_id"],
            "rec_len": _f(r["rec_len"]),
            "pep_len_used": _f(r["pep_len"]),
            "dockq": _f(r["dockq"]),
            "lrmsd": _f(r["lrmsd"]),
            "fnat": _f(r["fnat"]),
            "n_native_contacts": _f(r["n_native_contacts"]),
        }
    # set49 복구분이 DockQ 를 덮어쓴다 (3c 가 정본)
    for r in csv.DictReader((RESULTS / "03c_retry_scores.csv").open()):
        key = ("set49", r["pdb_id"])
        prev = out.get(key, {})
        out[key] = {
            "cluster_id": r["cluster_id"],
            "rec_len": _f(r["rec_len"]),
            "pep_len_used": _f(r["pep_len"]),
            "dockq": _f(r["dockq"]),
            "lrmsd": _f(r["lrmsd"]),
            "fnat": _f(r["fnat"]),
            "n_native_contacts": _f(r["n_native_contacts"]),
        }
        if out[key]["n_native_contacts"] is None:
            out[key]["n_native_contacts"] = prev.get("n_native_contacts")

    # 컷오프 — 'pep_seq_used' 로 실제 채점 길이를 센다(PLAN 규칙)
    for r in csv.DictReader((RESULTS / "07_postcutoff_scores.csv").open()):
        used = (r.get("pep_seq_used") or "").strip()
        out[("postcutoff", r["pdb_id"])] = {
            "cluster_id": r["cluster_id"],
            "rec_len": _f(r["rec_len"]),
            "pep_len_used": float(len(used)) if used else _f(r["pep_len"]),
            "dockq": _f(r["dockq"]),
            "lrmsd": _f(r["lrmsd"]),
            "fnat": _f(r["fnat"]),
            "n_native_contacts": _f(r["n_native_contacts"]),
        }
    return out


# ----------------------------------------------------------------------------
# 3. 분석
# ----------------------------------------------------------------------------
METRICS = [
    ("iptm", "ipTM"),
    ("pair_iptm_01", "pair ipTM (0-1)"),
    ("ptm", "pTM"),
    ("confidence_score", "confidence_score"),
    ("complex_plddt", "complex pLDDT"),
    ("complex_iplddt", "interface pLDDT"),
    ("complex_pde", "complex PDE"),
    ("complex_ipde", "interface PDE"),
]
# PDE 는 '오차 예측'이라 방향이 반대다 — 낮을수록 좋다
LOWER_IS_BETTER = {"complex_pde", "complex_ipde"}


def boot_ci(x: np.ndarray, y: np.ndarray, n: int = 5000, seed: int = 0):
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        idx = rng.integers(0, len(x), len(x))
        if len(np.unique(y[idx])) < 2 or len(np.unique(x[idx])) < 2:
            continue
        vals.append(stats.spearmanr(x[idx], y[idx]).statistic)
    if not vals:
        return float("nan"), float("nan")
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def perm_p(x: np.ndarray, y: np.ndarray, n: int = 10000, seed: int = 0) -> float:
    """순열검정 — n 이 작을 때 1회 섞기로 판정하지 않는다(PLAN 규칙)."""
    rng = np.random.default_rng(seed)
    obs = abs(stats.spearmanr(x, y).statistic)
    cnt = sum(abs(stats.spearmanr(x, rng.permutation(y)).statistic) >= obs for _ in range(n))
    return (cnt + 1) / (n + 1)


def main() -> int:
    FIGURES.mkdir(exist_ok=True)

    # --- 대조 먼저 ---
    controls = run_controls()
    print("=== 0. 채점 코드 대조 ===")
    for name, msg, ok in controls:
        print(f"  {'통과' if ok else '실패'}  {name}: {msg}")
    if not all(ok for _, _, ok in controls):
        print("대조 실패 — 숫자를 내지 않는다", file=sys.stderr)
        return 1

    conf = collect_confidence()
    dockq = collect_dockq()
    print(f"\n=== 1. 수집 ===\n  confidence JSON {len(conf)}건 · DockQ 표 {len(dockq)}건")

    # --- 합치기 ---
    rows = []
    for key, c in sorted(conf.items()):
        d = dockq.get(key, {})
        rows.append({**c, **d})

    # 걸름 (7단계와 동일)
    def keep(r) -> tuple[bool, str]:
        if r.get("dockq") is None:
            return False, "DockQ 없음"
        pl = r.get("pep_len_used")
        if pl is None or pl < MIN_PEP_LEN:
            return False, f"펩타이드 <{MIN_PEP_LEN}잔기"
        nc = r.get("n_native_contacts")
        if nc is None or nc < MIN_NATIVE_CONTACTS:
            return False, f"결정구조 접촉 <{MIN_NATIVE_CONTACTS}"
        if r.get("iptm") is None:
            return False, "iptm 없음"
        return True, ""

    for r in rows:
        ok, why = keep(r)
        r["used"] = 1 if ok else 0
        r["excluded_reason"] = why

    used = [r for r in rows if r["used"]]
    dropped = [r for r in rows if not r["used"]]
    print(f"  걸름 후 {len(used)}건 사용 · {len(dropped)}건 제외")
    from collections import Counter
    for why, n in Counter(r["excluded_reason"] for r in dropped).most_common():
        print(f"    - {why}: {n}건")

    # CSV 저장
    cols = ["set", "pdb_id", "cluster_id", "protocol", "stage", "rec_len", "pep_len_used",
            "dockq", "lrmsd", "fnat", "n_native_contacts",
            "iptm", "pair_iptm_01", "ptm", "confidence_score",
            "complex_plddt", "complex_iplddt", "complex_pde", "complex_ipde",
            "used", "excluded_reason", "json_path"]
    with (RESULTS / "08_confidence_scores.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["set"], r["pdb_id"])):
            w.writerow(r)

    # --- 결측 회복 효과 ---
    recovered = [r for r in used if r["protocol"] == "MSA절단"]
    print(f"\n=== 2. 결측 회복 ===\n  CSV 의 iptm 열이 비어 있던 MSA절단 실행 중 {len(recovered)}건을 JSON 에서 되살렸다")

    # --- 지표별 상관 ---
    print("\n=== 3. 신뢰도 지표 vs DockQ ===")
    dq = np.array([r["dockq"] for r in used], dtype=float)
    metric_rows = []
    for key, label in METRICS:
        vals = [r.get(key) for r in used]
        mask = np.array([v is not None for v in vals])
        if mask.sum() < 10:
            continue
        x = np.array([v for v in vals if v is not None], dtype=float)
        y = dq[mask]
        sign = -1.0 if key in LOWER_IS_BETTER else 1.0
        rho = stats.spearmanr(x, y).statistic
        lo, hi = boot_ci(x, y)
        p = perm_p(x, y)
        auc_acc = roc_auc(sign * x, (y >= DOCKQ_ACCEPTABLE).astype(int))
        auc_high = roc_auc(sign * x, (y >= DOCKQ_HIGH).astype(int))
        metric_rows.append({
            "key": key, "label": label, "n": int(mask.sum()), "rho": float(rho),
            "lo": lo, "hi": hi, "p": p, "auc_acc": auc_acc, "auc_high": auc_high,
        })
        print(f"  {label:18s} n={mask.sum():3d}  rho={rho:+.3f} [{lo:+.3f},{hi:+.3f}] "
              f"p={p:.4f}  AUC(>=0.23)={auc_acc:.3f}  AUC(>=0.80)={auc_high:.3f}")

    # --- 세트별 ---
    print("\n=== 4. 세트별 ipTM vs DockQ ===")
    per_set = {}
    for setname in ("set49", "postcutoff"):
        sub = [r for r in used if r["set"] == setname]
        if len(sub) < 5:
            continue
        x = np.array([r["iptm"] for r in sub], dtype=float)
        y = np.array([r["dockq"] for r in sub], dtype=float)
        rho = stats.spearmanr(x, y).statistic
        lo, hi = boot_ci(x, y)
        p = perm_p(x, y)
        per_set[setname] = {"n": len(sub), "rho": float(rho), "lo": lo, "hi": hi, "p": p,
                            "auc_acc": roc_auc(x, (y >= DOCKQ_ACCEPTABLE).astype(int)),
                            "auc_high": roc_auc(x, (y >= DOCKQ_HIGH).astype(int))}
        print(f"  {setname:11s} n={len(sub):3d}  rho={rho:+.3f} [{lo:+.3f},{hi:+.3f}] p={p:.4f}")

    # --- 묶음 단위 민감도 (PLAN: 항목 단위는 한 수용체를 여러 번 센다) ---
    print("\n=== 5. 수용체 묶음 단위 민감도 ===")
    from collections import defaultdict
    by_cluster = defaultdict(list)
    for r in used:
        by_cluster[(r["set"], r["cluster_id"])].append(r)
    cx, cy = [], []
    for _, grp in by_cluster.items():
        cx.append(float(np.median([g["iptm"] for g in grp])))
        cy.append(float(np.median([g["dockq"] for g in grp])))
    cx, cy = np.array(cx), np.array(cy)
    c_rho = stats.spearmanr(cx, cy).statistic
    c_lo, c_hi = boot_ci(cx, cy)
    c_p = perm_p(cx, cy)
    print(f"  묶음 {len(cx)}개  rho={c_rho:+.3f} [{c_lo:+.3f},{c_hi:+.3f}] p={c_p:.4f}")

    # --- 분포 압축 진단 ---
    # 상관(순위)이 좋아도 값이 한쪽에 몰려 있으면 '절대 임계값' 게이트로는 못 쓴다.
    print("\n=== 6. 분포 압축 — 순위는 되는데 임계값이 되는가 ===")
    spread = {}
    for key, label in (("iptm", "ipTM"), ("complex_iplddt", "interface pLDDT")):
        v = np.array([r[key] for r in used], dtype=float)
        q = np.percentile(v, [0, 5, 25, 50, 75, 100])
        spread[key] = {"min": float(q[0]), "p5": float(q[1]), "q1": float(q[2]),
                       "median": float(q[3]), "q3": float(q[4]), "max": float(q[5]),
                       "frac_above_0.8": float((v >= 0.8).mean()),
                       "iqr": float(q[4] - q[2])}
        print(f"  {label:16s} 최소 {q[0]:.3f} · 5%ile {q[1]:.3f} · 사분위 {q[2]:.3f}~{q[4]:.3f} "
              f"· 최대 {q[5]:.3f} · 0.8 이상 {(v>=0.8).mean()*100:.1f}%")

    # --- 게이트 임계값 후보 ---
    print("\n=== 7. 게이트 임계값 후보 (두 지표 비교) ===")
    y = dq
    base_acc = float((y >= DOCKQ_ACCEPTABLE).mean())
    base_high = float((y >= DOCKQ_HIGH).mean())
    gate_rows = []
    for key, label in (("iptm", "ipTM"), ("complex_iplddt", "interface pLDDT")):
        x = np.array([r[key] for r in used], dtype=float)
        print(f"  -- {label} --")
        for thr in (0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95):
            passed = x >= thr
            if passed.sum() == 0:
                continue
            prec_acc = float((y[passed] >= DOCKQ_ACCEPTABLE).mean())
            prec_high = float((y[passed] >= DOCKQ_HIGH).mean())
            rec_high = float((passed & (y >= DOCKQ_HIGH)).sum() / max((y >= DOCKQ_HIGH).sum(), 1))
            gate_rows.append({"metric": key, "label": label, "thr": thr,
                              "n_pass": int(passed.sum()), "frac_pass": float(passed.mean()),
                              "prec_acc": prec_acc, "prec_high": prec_high, "rec_high": rec_high,
                              "lift_acc": prec_acc - base_acc, "lift_high": prec_high - base_high})
            print(f"    >={thr:.2f}: 통과 {passed.sum():3d}/{len(x)} "
                  f"({passed.mean()*100:5.1f}%)  DockQ>=0.23 비율 {prec_acc:.3f} "
                  f"(기준선 대비 {prec_acc-base_acc:+.3f}) · >=0.80 비율 {prec_high:.3f} "
                  f"({prec_high-base_high:+.3f}) · 고품질 회수 {rec_high:.3f}")
    print(f"  (게이트 없음 기준선: DockQ>=0.23 {base_acc:.3f} · >=0.80 {base_high:.3f})")

    # --- 8. 임계값을 평가한 데이터에서 고르면 안 된다 — set49 에서 고르고 컷오프에서 검증 ---
    # 위 7번 표는 73건 전부를 보고 임계값을 고른 것이다. 그 숫자는 낙관적이다.
    print("\n=== 8. 임계값 외부 검증 (set49 에서 고르고 컷오프 이후에서 시험) ===")
    heldout = []
    tr = [r for r in used if r["set"] == "set49"]
    te = [r for r in used if r["set"] == "postcutoff"]
    for key, label in (("iptm", "ipTM"), ("complex_iplddt", "interface pLDDT")):
        xtr = np.array([r[key] for r in tr], dtype=float)
        ytr = np.array([r["dockq"] for r in tr], dtype=float)
        xte = np.array([r[key] for r in te], dtype=float)
        yte = np.array([r["dockq"] for r in te], dtype=float)
        # 고르는 규칙을 먼저 정한다: 통과분의 DockQ>=0.23 비율(precision)을 최대화하되
        # 고품질 회수 >=0.75 를 지키는 가장 낮은 임계값. 시험셋을 보지 않고 정한다.
        best = None
        for thr in np.arange(0.50, 0.991, 0.005):
            p = xtr >= thr
            if p.sum() < 5:
                continue
            rec = (p & (ytr >= DOCKQ_HIGH)).sum() / max((ytr >= DOCKQ_HIGH).sum(), 1)
            if rec < 0.75:
                continue
            prec = float((ytr[p] >= DOCKQ_ACCEPTABLE).mean())
            if best is None or prec > best[1] + 1e-12:
                best = (float(thr), prec, float(rec))
        if best is None:
            continue
        thr, tr_prec, tr_rec = best
        p = xte >= thr
        te_prec = float((yte[p] >= DOCKQ_ACCEPTABLE).mean()) if p.sum() else float("nan")
        te_high = float((yte[p] >= DOCKQ_HIGH).mean()) if p.sum() else float("nan")
        te_rec = float((p & (yte >= DOCKQ_HIGH)).sum() / max((yte >= DOCKQ_HIGH).sum(), 1))
        te_base = float((yte >= DOCKQ_ACCEPTABLE).mean())
        heldout.append({"metric": key, "label": label, "thr": thr,
                        "train_prec_acc": tr_prec, "train_rec_high": tr_rec,
                        "test_n_pass": int(p.sum()), "test_n": len(xte),
                        "test_prec_acc": te_prec, "test_prec_high": te_high,
                        "test_rec_high": te_rec, "test_baseline_acc": te_base})
        print(f"  {label:16s} set49 에서 고른 임계값 {thr:.3f} "
              f"(set49 precision {tr_prec:.3f}, 회수 {tr_rec:.3f})")
        print(f"  {'':16s}   → 컷오프 이후: 통과 {p.sum()}/{len(xte)} · "
              f"precision {te_prec:.3f} (기준선 {te_base:.3f}) · "
              f">=0.80 비율 {te_high:.3f} · 고품질 회수 {te_rec:.3f}")

    # --- 그림 ---
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    ax = axes[0]
    styles = {"set49": ("tab:blue", "o", "set49 (inside training window)"),
              "postcutoff": ("tab:red", "^", "post-cutoff")}
    for setname, (col, mk, lab) in styles.items():
        sub = [r for r in used if r["set"] == setname]
        if not sub:
            continue
        ax.scatter([r["iptm"] for r in sub], [r["dockq"] for r in sub],
                   c=col, marker=mk, s=44, alpha=0.75, edgecolors="k", linewidths=0.4,
                   label=f"{lab}  n={len(sub)}")
    ax.axhline(DOCKQ_ACCEPTABLE, ls="--", c="gray", lw=1)
    ax.axhline(DOCKQ_HIGH, ls=":", c="gray", lw=1)
    ax.text(0.015, DOCKQ_ACCEPTABLE + 0.012, "DockQ 0.23 (acceptable)", fontsize=7.5, color="gray")
    ax.text(0.015, DOCKQ_HIGH + 0.012, "DockQ 0.80 (high)", fontsize=7.5, color="gray")
    ax.set_xlabel("ipTM (Boltz-2 self-reported)")
    ax.set_ylabel("DockQ (vs crystal)")
    ax.set_xlim(0, 1.0)
    ax.set_ylim(-0.03, 1.03)
    pooled = next((m for m in metric_rows if m["key"] == "iptm"), None)
    if pooled:
        ax.set_title(f"ipTM vs DockQ — Spearman {pooled['rho']:+.2f} "
                     f"[{pooled['lo']:+.2f}, {pooled['hi']:+.2f}], n={pooled['n']}", fontsize=10)
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(alpha=0.25)

    ax = axes[1]
    ok = [m for m in metric_rows]
    labels = [m["label"] for m in ok]
    rhos = [m["rho"] * (-1 if m["key"] in LOWER_IS_BETTER else 1) for m in ok]
    los = [abs(m["rho"] - m["lo"]) for m in ok]
    his = [abs(m["hi"] - m["rho"]) for m in ok]
    ypos = np.arange(len(ok))
    ax.barh(ypos, rhos, xerr=[los, his], color="tab:green", alpha=0.7,
            error_kw=dict(lw=1, capsize=3))
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.axvline(0, c="k", lw=1)
    ax.set_xlabel("Spearman vs DockQ (sign-corrected, 95% bootstrap CI)")
    ax.set_title("Which self-reported confidence tracks DockQ best?", fontsize=10)
    ax.grid(axis="x", alpha=0.25)
    ax.invert_yaxis()

    fig.tight_layout()
    out = FIGURES / "08_iptm_vs_dockq.png"
    fig.savefig(out, dpi=160)
    print(f"\n그림 저장: {out.relative_to(ROOT)}")

    # --- 요약 JSON (보고서 작성용) ---
    summary = {
        "controls": [{"name": n, "msg": m, "pass": ok} for n, m, ok in controls],
        "n_json": len(conf), "n_used": len(used), "n_dropped": len(dropped),
        "dropped_reasons": dict(Counter(r["excluded_reason"] for r in dropped)),
        "n_recovered_from_json": len(recovered),
        "metrics": metric_rows,
        "per_set": per_set,
        "cluster_level": {"n": len(cx), "rho": float(c_rho), "lo": c_lo, "hi": c_hi, "p": c_p},
        "spread": spread,
        "gate": gate_rows,
        "heldout_threshold": heldout,
        "baseline": {"frac_acceptable": base_acc, "frac_high": base_high},
    }
    (RESULTS / "08_confidence_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"요약 저장: results/08_confidence_summary.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
