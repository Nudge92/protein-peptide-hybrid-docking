"""7a단계 — Boltz-2 학습 컷오프(2023-06-01) 이후 단백질-펩타이드 복합체 세트를 만든다.

왜 필요한가
-----------
set49 는 전부 1991~2019 공개 구조로, Boltz-2 학습셋 안이다. 거기서 나온
DockQ 0.906 은 실력인지 암기인지 가를 수 없다. 이 세트가 그것을 가른다.

세트 조건 (set49 와 같게 맞춘다)
--------------------------------
- 공개일 > 2023-06-01
- X-ray, 해상도 ≤ 2.5 Å
- 단백질 폴리머 엔티티 정확히 2개
- 수용체 사슬 길이 50~250 잔기
- 펩타이드 사슬 길이 3~20 잔기
- 친화도 라벨은 없다 → ①축만 채점한다 (PDBbind 는 2020년까지라 쓸 수 없다)

set49 와 다른 점을 적어둔다
---------------------------
set49 는 **친화도가 측정된** 복합체만 모인 집합(PDBbind)이다.
이 세트는 그 조건이 없다. 따라서 두 집합은 같은 모집단이 아니고,
점수 차이에는 '난이도 차이'가 섞일 수 있다. 그래서 도킹 베이스라인을 같이 돌려
기준점으로 쓴다(도킹은 학습 컷오프가 없다).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import time
import urllib.request

GQL = "https://data.rcsb.org/graphql"
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

QUERY = """
query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    rcsb_accession_info { initial_release_date }
    rcsb_entry_info { resolution_combined }
    polymer_entities {
      entity_poly { rcsb_sample_sequence_length pdbx_seq_one_letter_code_can
                    rcsb_entity_polymer_type }
      rcsb_polymer_entity { pdbx_description }
      rcsb_polymer_entity_container_identifiers { auth_asym_ids }
    }
  }
}
"""


def fetch(ids):
    body = json.dumps({"query": QUERY, "variables": {"ids": ids}}).encode()
    req = urllib.request.Request(GQL, data=body,
                                 headers={"Content-Type": "application/json",
                                          "User-Agent": "structure-benchmark-script/1.0"})
    with urllib.request.urlopen(req, timeout=120) as f:
        return json.loads(f.read().decode())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", required=True, help="후보 PDB ID 목록 파일 (한 줄에 하나)")
    ap.add_argument("--out", default=os.path.join(R, "data/postcutoff"))
    ap.add_argument("--rec-min", type=int, default=50)
    ap.add_argument("--rec-max", type=int, default=250)
    ap.add_argument("--pep-min", type=int, default=3)
    ap.add_argument("--pep-max", type=int, default=20)
    ap.add_argument("--batch", type=int, default=100)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    ids = [l.strip() for l in open(a.ids) if l.strip()]
    print(f"후보 {len(ids)}개 · {a.batch}개씩 조회", flush=True)

    hits, n_err = [], 0
    for i in range(0, len(ids), a.batch):
        chunk = ids[i:i + a.batch]
        try:
            d = fetch(chunk)
        except Exception as e:  # noqa: BLE001
            n_err += 1
            print(f"  {i}: 조회 실패 {type(e).__name__}: {e}", flush=True)
            continue
        for e in (d.get("data", {}).get("entries") or []):
            pes = e.get("polymer_entities") or []
            if len(pes) != 2:
                continue
            info = []
            for pe in pes:
                ep = pe.get("entity_poly") or {}
                if (ep.get("rcsb_entity_polymer_type") or "") != "Protein":
                    info = []
                    break
                ids_ = ((pe.get("rcsb_polymer_entity_container_identifiers") or {})
                        .get("auth_asym_ids") or [])
                info.append(dict(
                    length=ep.get("rcsb_sample_sequence_length") or 0,
                    seq=(ep.get("pdbx_seq_one_letter_code_can") or "").replace("\n", ""),
                    chain=ids_[0] if ids_ else "",
                    desc=((pe.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "")))
            if len(info) != 2:
                continue
            info.sort(key=lambda x: x["length"])
            pep, rec = info[0], info[1]
            if not (a.pep_min <= pep["length"] <= a.pep_max):
                continue
            if not (a.rec_min <= rec["length"] <= a.rec_max):
                continue
            if not pep["chain"] or not rec["chain"]:
                continue
            res = (e.get("rcsb_entry_info") or {}).get("resolution_combined") or []
            hits.append(dict(
                pdb_id=e["rcsb_id"].lower(),
                release_date=(e.get("rcsb_accession_info") or {}).get("initial_release_date", "")[:10],
                resolution=res[0] if res else "",
                rec_chain=rec["chain"], pep_chain=pep["chain"],
                rec_len=rec["length"], pep_len=pep["length"],
                rec_seq=rec["seq"], pep_seq=pep["seq"],
                rec_desc=rec["desc"][:90], pep_desc=pep["desc"][:90]))
        print(f"  {i+len(chunk)}/{len(ids)} 조회 · 누적 적합 {len(hits)}", flush=True)
        time.sleep(0.2)

    hits.sort(key=lambda x: x["pdb_id"])
    out = os.path.join(a.out, "candidates.tsv")
    cols = ["pdb_id", "release_date", "resolution", "rec_chain", "pep_chain",
            "rec_len", "pep_len", "pep_seq", "rec_desc", "pep_desc", "rec_seq"]
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore", delimiter="\t")
        w.writeheader()
        w.writerows(hits)

    print(f"\n조건 통과 {len(hits)}개 (조회 실패 배치 {n_err}개)")
    if hits:
        import collections
        print("펩타이드 길이 분포:",
              dict(sorted(collections.Counter(h["pep_len"] for h in hits).items())))
        print("공개 연도 분포:",
              dict(sorted(collections.Counter(h["release_date"][:4] for h in hits).items())))
        print("수용체 길이: 중앙 "
              f"{sorted(h['rec_len'] for h in hits)[len(hits)//2]}")
    print(f"기록: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
