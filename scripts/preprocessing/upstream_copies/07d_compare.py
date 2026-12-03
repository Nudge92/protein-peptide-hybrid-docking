"""7d단계 — set49(학습창 안) vs 컷오프 이후 세트를 비교한다.

묻는 것
-------
Boltz-2 가 set49 에서 낸 DockQ 는 **실력인가 암기인가.**

판정 규칙 (돌리기 전에 선언 — PLAN.md 7절)
--------------------------------------------
- Boltz-2 만 떨어지고 도킹이 평평하면  → 암기 쪽 증거
- 둘 다 떨어지면                        → 세트가 더 어려운 것
- 둘 다 평평하면                        → 세대차 없음

양쪽에 똑같이 적용하는 걸름 (결과를 보고 고른 값이 아니다)
----------------------------------------------------------
F1. **실제로 채점된** 펩타이드 ≥3잔기
F2. DockQ 가 유한한 수   — 예측/도킹이 산출을 못 낸 항목 제외
F3. 결정구조 접촉 ≥10개  — 두 사슬이 사실상 안 닿는 항목 제외.
    접촉 수 분포에 깨끗한 틈이 있다(set49 3→20, 컷오프 0→16)이라 이 둘만 걸린다.

★ 왜 '묶음 단위'인가
---------------------
set49 는 항목 49개지만 수용체는 24종뿐이다 — 한 묶음에 9개가 들어있는 것도 있다.
항목 단위로 평균을 내면 그 수용체 하나가 9표를 갖는다. 그래서 **묶음마다 중앙값을 내고
묶음을 표본 1개로 센다.** 컷오프 세트는 7b단계에서 묶음당 1개씩 뽑았으므로 그대로다.
항목 단위 수치도 같이 적어 차이를 숨기지 않는다.

★ 펩타이드 길이는 '실제 채점된 서열'로 센다
--------------------------------------------
RCSB 엔티티 길이는 비표준 잔기(X)를 포함한다. 9pg4 는 엔티티 4잔기지만 모델에 넣은 것은
`YF` 2잔기다. 엔티티 길이로 구간을 나누면 3잔기 펩타이드가 6잔기 칸에 들어간다.

★ 길이 맞추기 — 이게 핵심 교란이다
-----------------------------------
set49 는 PDBbind 의 '친화도가 측정된' 복합체라 펩타이드가 3~9잔기뿐이다.
컷오프 세트는 길이를 3~20으로 **고르게 뽑도록 설계했다**(7b단계).
그래서 두 세트를 그냥 비교하면 '학습 컷오프'와 '펩타이드 길이'가 섞인다.
대표 비교는 **양쪽 모두 3~9잔기**로 제한한다. 전체 구간은 참고로만 적는다.

★ 도킹 베이스라인의 절단(censoring)
------------------------------------
도킹 1건 제한 1800초에 16·17·20·20·20잔기 5건이 걸려 탈락했다. set49(3~9잔기)는
0건이다. 즉 전체 구간의 도킹 평균은 **긴 항목이 빠진 평균**이다. 길이를 맞추면 이 구멍이
닫힌다. 제한시간 10800초 재실행 결과가 results/ 에 있으면 자동으로 합친다.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MIN_CONTACTS = 10
LEN_LO, LEN_HI = 3, 9
STD = set("ACDEFGHIKLMNPQRSTVWY")
RNG = np.random.default_rng(20261127)


def num(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def scored_pep_len(r):
    """모델/도킹에 실제로 들어간 펩타이드 길이."""
    for k in ("pep_seq_used", "pep_seq"):
        s = (r.get(k) or "").strip()
        if s:
            n = sum(1 for c in s.upper() if c in STD)
            if n:
                return n
    v = num(r.get("pep_len"))
    return int(v) if v else None


def load(path):
    if not os.path.exists(path):
        return []
    return list(csv.DictReader(open(path)))


def keep(rows):
    """F1·F2·F3 을 적용하고 탈락 내역을 돌려준다."""
    kept, drop = [], {"짧은펩타이드": [], "산출없음": [], "접촉부족": []}
    for r in rows:
        n = scored_pep_len(r)
        if n is None or n < LEN_LO:
            drop["짧은펩타이드"].append(f"{r['pdb_id']}({n})")
            continue
        dq = num(r.get("dockq"))
        if dq is None:
            drop["산출없음"].append(r["pdb_id"])
            continue
        nc = num(r.get("n_native_contacts"))
        if nc is None or nc < MIN_CONTACTS:
            drop["접촉부족"].append(f"{r['pdb_id']}({int(nc) if nc is not None else '?'})")
            continue
        r["_dockq"], r["_lrmsd"], r["_pep"] = dq, num(r.get("lrmsd")), n
        kept.append(r)
    return kept, drop


def by_cluster(rows):
    """묶음마다 중앙값 1개 → 표본 1개. 묶음 id 로 정렬해 재현 가능하게."""
    g = defaultdict(list)
    for r in rows:
        g[r.get("cluster_id") or r["pdb_id"]].append(r)
    out = []
    for cid in sorted(g):
        v = g[cid]
        lr = [x["_lrmsd"] for x in v if x["_lrmsd"] is not None]
        out.append(dict(cluster_id=cid, n_members=len(v),
                        _dockq=float(np.median([x["_dockq"] for x in v])),
                        _lrmsd=float(np.median(lr)) if lr else None,
                        _pep=int(np.median([x["_pep"] for x in v])),
                        members=[x["pdb_id"] for x in v]))
    return out


def agg(rows):
    if not rows:
        return dict(n=0)
    dq = np.array([r["_dockq"] for r in rows])
    lr = np.array([r["_lrmsd"] for r in rows if r["_lrmsd"] is not None])
    return dict(n=len(rows),
                dockq_med=round(float(np.median(dq)), 3),
                dockq_q1=round(float(np.percentile(dq, 25)), 3),
                dockq_q3=round(float(np.percentile(dq, 75)), 3),
                lrmsd_med=round(float(np.median(lr)), 2) if len(lr) else None,
                n_acceptable=int((dq >= 0.23).sum()),
                n_high=int((dq >= 0.80).sum()))


def boot_diff(a, b, n=10000):
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = [np.median(RNG.choice(a, len(a), True)) - np.median(RNG.choice(b, len(b), True))
         for _ in range(n)]
    return (round(float(np.median(a) - np.median(b)), 3),
            round(float(np.percentile(d, 2.5)), 3),
            round(float(np.percentile(d, 97.5)), 3))


def row(rows, name):
    a = agg(rows)
    if not a["n"]:
        return f"| {name} | 0 | — | — | — | — |"
    return (f"| {name} | {a['n']} | **{a['dockq_med']:.3f}** "
            f"({a['dockq_q1']:.3f}~{a['dockq_q3']:.3f}) | {a['lrmsd_med']:.2f} | "
            f"{a['n_acceptable']}/{a['n']} | {a['n_high']}/{a['n']} |")


HEAD = ("| 세트 · 방법 | n | DockQ 중앙 (사분위) | LRMSD 중앙 Å | ≥0.23 | ≥0.80 |\n"
        "|---|---|---|---|---|---|")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(R, "results/07_postcutoff_benchmark.md"))
    ap.add_argument("--json", default=os.path.join(R, "results/07_compare.json"))
    a = ap.parse_args()

    raw = {
        "set49_boltz": load(os.path.join(R, "results/03_merged_scores.csv")),
        "pc_boltz": load(os.path.join(R, "results/07_postcutoff_scores.csv")),
        "set49_dock": load(os.path.join(R, "results/03b_docking_D2.csv")),
        "pc_dock": load(os.path.join(R, "results/03b_docking_D2_postcutoff.csv")),
        "set49_dockD1": load(os.path.join(R, "results/03b_docking_D1.csv")),
    }

    # 제한시간 늘린 재실행이 있으면 합친다 (탐색 설정 동일, 벽시계 한계만 다름)
    long_merged = []
    for f in sorted(os.listdir(os.path.join(R, "results"))):
        if f.startswith("03b_docking_D2_long_") and f.endswith(".csv"):
            for r in load(os.path.join(R, "results", f)):
                if num(r.get("dockq")) is None:
                    continue
                for i, x in enumerate(raw["pc_dock"]):
                    if x["pdb_id"] == r["pdb_id"]:
                        r["note"] = "제한시간 10800초 재실행"
                        raw["pc_dock"][i] = r
                        long_merged.append(r["pdb_id"])
                        break

    # 묶음 id 를 도킹 표에 맞춰 넣는다 (set49 도킹 표엔 이미 있다)
    cl49 = {r["pdb_id"]: r["cluster_id"] for r in raw["set49_boltz"]}
    for k in ("set49_dock", "set49_dockD1"):
        for r in raw[k]:
            r["cluster_id"] = cl49.get(r["pdb_id"], r["pdb_id"])

    # set49 해상도
    res49 = {r["pdb_id"]: r.get("resolution_A") for r in
             csv.DictReader(open(os.path.join(R, "data/set49/candidates.tsv")), delimiter="\t")}
    for k in ("set49_boltz", "set49_dock", "set49_dockD1"):
        for r in raw[k]:
            r["resolution"] = res49.get(r["pdb_id"])

    ent, drops, clu = {}, {}, {}
    for k, rows in raw.items():
        ent[k], drops[k] = keep(rows)
        clu[k] = by_cluster(ent[k])

    def lm(d, k):   # 길이 맞춤 3~9잔기
        return [r for r in d[k] if LEN_LO <= r["_pep"] <= LEN_HI]

    out = {"min_contacts": MIN_CONTACTS, "len_window": [LEN_LO, LEN_HI],
           "long_merged": long_merged, "drops": drops}

    # ---------- 대표 검정: 묶음 단위 · 길이 맞춤 ----------
    tests = {}
    for nm, ka, kb in [("Boltz-2", "set49_boltz", "pc_boltz"),
                       ("도킹 D2", "set49_dock", "pc_dock")]:
        A, B = lm(clu, ka), lm(clu, kb)
        if not A or not B:
            continue
        x = [r["_dockq"] for r in A]
        y = [r["_dockq"] for r in B]
        u = mannwhitneyu(x, y, alternative="two-sided")
        md, lo, hi = boot_diff(x, y)
        tests[nm] = dict(n_set49=len(x), n_pc=len(y),
                         med_set49=round(float(np.median(x)), 3),
                         med_pc=round(float(np.median(y)), 3),
                         diff=md, ci95=[lo, hi], mwu_p=round(float(u.pvalue), 4),
                         구분됨=bool(lo > 0 or hi < 0))
    out["tests_cluster_length_matched"] = tests

    # ---------- 같은 분자에서 Boltz-2 대 도킹 (짝지은 검정) ----------
    paired = {}
    for nm, kb, kd in [("set49", "set49_boltz", "set49_dock"),
                       ("컷오프 이후", "pc_boltz", "pc_dock")]:
        bb = {r["pdb_id"]: r["_dockq"] for r in ent[kb]}
        dd = {r["pdb_id"]: r["_dockq"] for r in ent[kd]}
        common = sorted(set(bb) & set(dd))
        if len(common) < 6:
            continue
        xb = [bb[c] for c in common]
        xd = [dd[c] for c in common]
        w = wilcoxon(xb, xd)
        paired[nm] = dict(n=len(common),
                          boltz_med=round(float(np.median(xb)), 3),
                          dock_med=round(float(np.median(xd)), 3),
                          n_boltz_wins=int(sum(1 for i in range(len(common)) if xb[i] > xd[i])),
                          wilcoxon_p=float(f"{w.pvalue:.3g}"))
    out["paired_same_molecules"] = paired

    # ---------- 교란 ----------
    conf = {}
    for k in ("set49_boltz", "pc_boltz"):
        rs = [(num(r.get("resolution")), r["_dockq"]) for r in ent[k]
              if num(r.get("resolution")) is not None]
        if len(rs) >= 6:
            s = spearmanr([x[0] for x in rs], [x[1] for x in rs])
            conf[k] = dict(n=len(rs), spearman=round(float(s.statistic), 3),
                           p=round(float(s.pvalue), 4),
                           res_med=round(float(np.median([x[0] for x in rs])), 2))
    out["confound_resolution"] = conf

    conf2 = {}
    for k in ("set49_boltz", "pc_boltz", "pc_dock"):
        rs = [(r["_pep"], r["_dockq"]) for r in ent[k]]
        if len(rs) >= 6:
            s = spearmanr([x[0] for x in rs], [x[1] for x in rs])
            conf2[k] = dict(n=len(rs), spearman=round(float(s.statistic), 3),
                            p=round(float(s.pvalue), 4),
                            pep_min=min(x[0] for x in rs), pep_max=max(x[0] for x in rs))
    out["confound_peplen"] = conf2

    # 길이 구간별 (양쪽 같은 눈금)
    BUCK = [(3, 6), (7, 9), (10, 13), (14, 20)]
    buckets = {}
    for nm, kb, kd in [("set49", "set49_boltz", "set49_dock"),
                       ("pc", "pc_boltz", "pc_dock")]:
        rows = []
        for lo, hi in BUCK:
            b = [r["_dockq"] for r in ent[kb] if lo <= r["_pep"] <= hi]
            d = [r["_dockq"] for r in ent[kd] if lo <= r["_pep"] <= hi]
            rows.append(dict(lo=lo, hi=hi, n_boltz=len(b), n_dock=len(d),
                             boltz=round(float(np.median(b)), 3) if b else None,
                             dock=round(float(np.median(d)), 3) if d else None))
        buckets[nm] = rows
    out["length_buckets"] = buckets

    # 난이도가 두 방법 사이에 공유되는가 (같은 분자에서 상관)
    shared = {}
    for nm, kb, kd in [("set49", "set49_boltz", "set49_dock"),
                       ("컷오프 이후", "pc_boltz", "pc_dock")]:
        b = {r["pdb_id"]: r["_dockq"] for r in ent[kb]}
        d = {r["pdb_id"]: r["_dockq"] for r in ent[kd]}
        c = sorted(set(b) & set(d))
        if len(c) >= 6:
            s = spearmanr([b[k] for k in c], [d[k] for k in c])
            shared[nm] = dict(n=len(c), spearman=round(float(s.statistic), 3),
                              p=float(f"{s.pvalue:.3g}"),
                              유의=bool(s.pvalue < 0.05))
    out["shared_difficulty"] = shared

    conf3 = {}
    for k in ("set49_boltz", "pc_boltz"):
        v = [num(r.get("rec_len")) for r in ent[k] if num(r.get("rec_len"))]
        if v:
            conf3[k] = dict(n=len(v), med=int(np.median(v)),
                            lo=int(min(v)), hi=int(max(v)))
    out["confound_reclen"] = conf3

    # ---------- 보고서 ----------
    L = ["# 07 — 학습 컷오프 이후 세트 비교 (2026-11-27)", "",
         "묻는 것: set49 의 높은 DockQ 는 **실력인가 암기인가.**", "",
         f"걸름(양쪽 동일): 채점된 펩타이드 ≥{LEN_LO}잔기 · DockQ 유한 · "
         f"결정구조 접촉 ≥{MIN_CONTACTS}개", "",
         "## ★ 대표 비교 — 묶음 단위 · 펩타이드 3~9잔기", "",
         "set49 는 항목 49개지만 수용체 24종이다(한 묶음에 9개까지). 묶음마다 중앙값 1개를",
         "표본으로 센다. 그리고 set49 는 3~9잔기뿐, 컷오프 세트는 설계상 3~20잔기이므로",
         "길이를 맞춘다 — 안 맞추면 '컷오프'와 '길이'가 섞인다.", "", HEAD,
         row(lm(clu, "set49_boltz"), "set49 · Boltz-2 (학습창 안)"),
         row(lm(clu, "pc_boltz"), "컷오프 이후 · Boltz-2"),
         row(lm(clu, "set49_dock"), "set49 · 도킹 D2"),
         row(lm(clu, "pc_dock"), "컷오프 이후 · 도킹 D2"), ""]
    if tests:
        L += ["| 방법 | set49 | 컷오프 이후 | 차 | 부트스트랩 95% | MWU p | 구분됨 |",
              "|---|---|---|---|---|---|---|"]
        for nm, t in tests.items():
            L.append(f"| {nm} | {t['med_set49']:.3f} (n={t['n_set49']}) | "
                     f"{t['med_pc']:.3f} (n={t['n_pc']}) | {t['diff']:+.3f} | "
                     f"{t['ci95'][0]:+.3f}~{t['ci95'][1]:+.3f} | {t['mwu_p']:.3f} | "
                     f"{'**예**' if t['구분됨'] else '아니오'} |")
        L.append("")
    # ---------- 판정 ----------
    tb, td = tests.get("Boltz-2"), tests.get("도킹 D2")
    if tb and td:
        L += ["### 판정 — 선언한 규칙에 따라", ""]
        if tb["구분됨"] and not td["구분됨"]:
            L += ["Boltz-2 만 구분되게 떨어지고 도킹은 평평하다 → **암기 쪽 증거**."]
        elif tb["구분됨"] and td["구분됨"]:
            L += ["둘 다 구분되게 떨어졌다 → **컷오프 세트가 더 어려운 것**이다."]
        else:
            L += [f"어느 쪽도 구분되지 않는다 (Boltz-2 {tb['diff']:+.3f}, "
                  f"도킹 {td['diff']:+.3f}; 두 구간 모두 0 포함)."
                  " → **학습창 안/밖에서 성능 차이가 확인되지 않았다.**",
                  "길이를 맞추기 전의 하락(아래 '전체 길이 구간')은 컷오프가 아니라",
                  "**펩타이드 길이**로 설명된다."]
        halfwidth = (tb["ci95"][1] - tb["ci95"][0]) / 2
        L += ["",
              f"★ **검정력 한계를 함께 읽어야 한다.** n={tb['n_set49']} 대 {tb['n_pc']} 에서",
              f"Boltz-2 차의 95% 구간은 {tb['ci95'][0]:+.3f}~{tb['ci95'][1]:+.3f} — 폭이 "
              f"{halfwidth*2:.3f} DockQ 다.",
              f"즉 이 실험은 **{tb['ci95'][1]:.2f} DockQ 만큼 큰 누수도 놓칠 수 있다.**",
              "'구분되지 않는다'는 '차이가 없다'가 아니다. 상한을 말한 것이지 0 을 보인 게 아니다.",
              ""]
    L += ["## 같은 분자에서 Boltz-2 대 도킹 (짝지은 검정, 항목 단위)", "",
          "| 세트 | n(공통) | Boltz-2 중앙 | 도킹 D2 중앙 | Boltz-2 승 | Wilcoxon p |",
          "|---|---|---|---|---|---|"]
    for nm, p in paired.items():
        L.append(f"| {nm} | {p['n']} | **{p['boltz_med']:.3f}** | {p['dock_med']:.3f} | "
                 f"{p['n_boltz_wins']}/{p['n']} | {p['wilcoxon_p']:.3g} |")
    L += ["", "## 펩타이드 길이별 — 전체 구간 하락의 정체", "",
          "컷오프 세트 전체 중앙값이 낮은 이유는 **긴 펩타이드**다. 같은 눈금에서",
          "도킹(학습 컷오프 없음)도 같은 방향으로 떨어진다 — 길이는 진짜 난이도 축이다.", "",
          "| 길이 | set49 Boltz-2 | set49 도킹 | 컷오프 Boltz-2 | 컷오프 도킹 |",
          "|---|---|---|---|---|"]
    for i, (lo, hi) in enumerate(BUCK):
        s, q = buckets["set49"][i], buckets["pc"][i]
        def c(v, n):
            return f"{v:.3f} (n={n})" if v is not None else "—"
        L.append(f"| {lo}~{hi}잔기 | {c(s['boltz'], s['n_boltz'])} | {c(s['dock'], s['n_dock'])} "
                 f"| {c(q['boltz'], q['n_boltz'])} | {c(q['dock'], q['n_dock'])} |")
    L += ["", "난이도가 두 방법 사이에 공유되는가 (같은 분자에서 DockQ 상관):", ""]
    for nm, s in shared.items():
        L.append(f"- {nm}: Spearman {s['spearman']:+.3f} (p={s['p']:.3g}, n={s['n']}) — "
                 f"{'유의' if s['유의'] else '**유의하지 않다**'}")
    L += ["",
          "즉 '묶음 평균은 같이 떨어지지만 **같은 분자에서 같이 틀리지는 않는다**'.",
          "그래서 '어려운 분자는 두 방법 모두에게 어렵다'고는 말할 수 없다 — 하락의 공유는",
          "구간 평균 수준에서만 확인된다.", "",
          "## 참고 — 전체 길이 구간 (세트끼리 비교용 아님)", "",
          "컷오프 세트에만 10잔기 초과 항목이 있다. set49 에 대응 항목이 없으므로",
          "이 줄끼리 우열을 말하지 않는다.", "", HEAD,
          row(clu["set49_boltz"], "set49 · Boltz-2 (묶음)"),
          row(clu["pc_boltz"], "컷오프 이후 · Boltz-2 (묶음)"),
          row(clu["set49_dock"], "set49 · 도킹 D2 (묶음)"),
          row(clu["pc_dock"], "컷오프 이후 · 도킹 D2 (묶음)"),
          row(clu["set49_dockD1"], "set49 · 도킹 D1 (상한·참고)"), "",
          "항목 단위(묶음 가중 없음)도 적어 둔다 — set49 가 중복 수용체 때문에 올라간다.",
          "", HEAD,
          row(ent["set49_boltz"], "set49 · Boltz-2 (항목)"),
          row(ent["pc_boltz"], "컷오프 이후 · Boltz-2 (항목)"), "",
          "## 탈락 내역", "",
          "| 표 | 짧은 펩타이드 | 산출 없음 | 접촉 <10 |", "|---|---|---|---|"]
    for k, d in drops.items():
        def fmt(v):
            return f"{len(v)}" + (f" = {', '.join(v)}" if v and len(v) <= 6 else "")
        L.append(f"| {k} | {fmt(d['짧은펩타이드'])} | {fmt(d['산출없음'])} | "
                 f"{fmt(d['접촉부족'])} |")
    L += ["", "## 교란 점검", "", "| 교란 | set49 | 컷오프 이후 |", "|---|---|---|"]
    c1, c2 = conf.get("set49_boltz", {}), conf.get("pc_boltz", {})
    e1, e2 = conf2.get("set49_boltz", {}), conf2.get("pc_boltz", {})
    f1, f2 = conf3.get("set49_boltz", {}), conf3.get("pc_boltz", {})
    L += [f"| 해상도 중앙 Å | {c1.get('res_med','—')} | {c2.get('res_med','—')} |",
          f"| 해상도 ↔ DockQ Spearman | {c1.get('spearman','—')} (p={c1.get('p','—')}) | "
          f"{c2.get('spearman','—')} (p={c2.get('p','—')}) |",
          f"| 채점된 펩타이드 길이 | {e1.get('pep_min','—')}~{e1.get('pep_max','—')}잔기 | "
          f"{e2.get('pep_min','—')}~{e2.get('pep_max','—')}잔기 |",
          f"| 펩길이 ↔ DockQ Spearman | {e1.get('spearman','—')} (p={e1.get('p','—')}) | "
          f"{e2.get('spearman','—')} (p={e2.get('p','—')}) |",
          f"| 수용체 길이 중앙 (범위) | {f1.get('med','—')} ({f1.get('lo','—')}~{f1.get('hi','—')}) | "
          f"{f2.get('med','—')} ({f2.get('lo','—')}~{f2.get('hi','—')}) |", ""]
    pd_ = conf2.get("pc_dock", {})
    L += [f"도킹도 같은 방향인가: 컷오프 세트에서 펩길이 ↔ 도킹 DockQ Spearman "
          f"{pd_.get('spearman','—')} (p={pd_.get('p','—')}, n={pd_.get('n','—')})", "",
          f"제한시간 10800초 재실행으로 되살린 도킹 항목: {len(long_merged)}건"
          + (f" ({', '.join(long_merged)})" if long_merged else ""), ""]
    open(a.out, "w").write("\n".join(L) + "\n")
    json.dump(out, open(a.json, "w"), ensure_ascii=False, indent=1)
    print("\n".join(L))
    print(f"\n기록: {a.out}\n      {a.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
