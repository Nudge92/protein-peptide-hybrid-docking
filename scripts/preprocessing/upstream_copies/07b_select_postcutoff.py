"""7b단계 — 컷오프 이후 후보 689개에서 평가 부분집합을 고른다.

왜 고르는가
-----------
689개를 다 돌리면 하루가 넘는다. 그리고 set49 에서 배운 것 —
**수용체가 중복되면 평균이 한 수용체 쪽으로 쏠린다**(49개가 실은 24종이었다).
그래서 수용체로 먼저 묶고 **묶음마다 1개씩만** 고른다. 그러면 묶음 수 = 표본 수가 된다.

고르는 규칙 (돌리기 전에 선언)
------------------------------
1. 수용체 서열 5-mer Jaccard ≥ 0.6 이면 같은 묶음으로 본다(빠른 중복 제거).
2. 묶음마다 대표 1개 — **해상도가 가장 좋은 것**. 점수를 보고 고르지 않는다.
3. 펩타이드 길이 구간(3~6 / 7~10 / 11~15 / 16~20)에서 고르게 뽑는다.
4. 목표 n=32. 길이 구간당 8개.

주의: set49 와 같은 모집단이 아니다. set49 는 친화도가 측정된 복합체만 모인 집합이고
이 세트는 그 조건이 없다. 난이도 차이가 섞일 수 있으므로 도킹 베이스라인을 같이 돌린다.
"""
from __future__ import annotations

import argparse
import csv
import os
from collections import defaultdict

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUCKETS = [(3, 6), (7, 10), (11, 15), (16, 20)]


def kmers(s, k=5):
    return {s[i:i + k] for i in range(max(0, len(s) - k + 1))}


def cluster(seqs, thresh=0.6):
    """그리디 묶기 -> 각 항목의 묶음 번호"""
    reps, assign = [], []
    for s in seqs:
        ks = kmers(s)
        found = None
        for ci, (rk, _) in enumerate(reps):
            inter = len(ks & rk)
            if inter == 0:
                continue
            if inter / len(ks | rk) >= thresh:
                found = ci
                break
        if found is None:
            reps.append((ks, s))
            found = len(reps) - 1
        assign.append(found)
    return assign


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=os.path.join(R, "data/postcutoff/candidates.tsv"))
    ap.add_argument("--out", default=os.path.join(R, "data/postcutoff/set_eval.tsv"))
    ap.add_argument("--per-bucket", type=int, default=8)
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.src), delimiter="\t"))
    for r in rows:
        r["rec_len"] = int(r["rec_len"]); r["pep_len"] = int(r["pep_len"])
        r["resolution"] = float(r["resolution"]) if r["resolution"] else 99.0
    print(f"후보 {len(rows)}개")

    cl = cluster([r["rec_seq"] for r in rows])
    for r, c in zip(rows, cl):
        r["cluster_id"] = f"p{c:03d}"
    byc = defaultdict(list)
    for r in rows:
        byc[r["cluster_id"]].append(r)
    print(f"수용체 묶음 {len(byc)}개 (5-mer Jaccard ≥0.6)")
    big = sorted(byc.items(), key=lambda x: -len(x[1]))[:5]
    for cid, v in big:
        print(f"   {cid}: {len(v)}개  예: {[x['pdb_id'] for x in v[:4]]}  "
              f"{v[0]['rec_desc'][:40]}")

    # 묶음 대표 = 해상도 최고
    reps = [min(v, key=lambda x: x["resolution"]) for v in byc.values()]
    print(f"\n묶음 대표 {len(reps)}개")

    picked, used = [], set()
    for lo, hi in BUCKETS:
        pool = sorted([r for r in reps if lo <= r["pep_len"] <= hi
                       and r["cluster_id"] not in used],
                      key=lambda x: x["resolution"])
        take = pool[:a.per_bucket]
        for r in take:
            used.add(r["cluster_id"])
        picked += take
        print(f"  펩타이드 {lo}~{hi}잔기: 묶음 대표 {len(pool)}개 중 {len(take)}개 선택")

    picked.sort(key=lambda x: x["pdb_id"])
    cols = ["pdb_id", "cluster_id", "release_date", "resolution", "rec_chain", "pep_chain",
            "rec_len", "pep_len", "pep_seq", "rec_desc", "pep_desc", "rec_seq"]
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore", delimiter="\t")
        w.writeheader()
        w.writerows(picked)

    import collections
    print(f"\n최종 {len(picked)}개 · 묶음 {len(set(p['cluster_id'] for p in picked))}개")
    print("펩타이드 길이:", dict(sorted(collections.Counter(p["pep_len"] for p in picked).items())))
    print("수용체 길이: 중앙 "
          f"{sorted(p['rec_len'] for p in picked)[len(picked)//2]} "
          f"· 최대 {max(p['rec_len'] for p in picked)}")
    print("해상도: 최고 %.2f · 최저 %.2f" % (min(p["resolution"] for p in picked),
                                            max(p["resolution"] for p in picked)))
    print("공개연도:", dict(sorted(collections.Counter(p["release_date"][:4] for p in picked).items())))
    print(f"기록: {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
