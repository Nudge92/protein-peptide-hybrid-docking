"""7c단계 — 컷오프 이후 세트에 Boltz-2 를 돌리고 채점한다.

프로토콜은 **3단계와 똑같이** 맞춘다 (서버 MSA 기본값, `--no_kernels`,
diffusion_samples 1). 그래야 set49 의 `A_msa1024` 부분집합과 직접 비교된다.
OOM 이 나면 3c 와 같은 방식(MSA 파일 512행 절단)으로 되살리고 **라벨을 따로 단다**.

채점 코드는 손대지 않는다 — 2단계 대조 4/4 를 통과한 `src/scoring.py` 그대로다.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import time

import numpy as np

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(R, "src"))
import scoring  # noqa: E402

MIN_PEP = 3


def truncate(src, dst, n):
    with open(src, errors="replace") as f, open(dst, "w") as g:
        for i, line in enumerate(f):
            if i > n:
                break
            g.write(line)
    return dst


def download_cif(code, path):
    import urllib.request
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return True
    req = urllib.request.Request(
        f"https://files.rcsb.org/download/{code.upper()}.cif",
        headers={"User-Agent": "structure-benchmark-script/1.0"})
    try:
        data = urllib.request.urlopen(req, timeout=60).read()
    except Exception:  # noqa: BLE001
        return False
    open(path, "wb").write(data)
    return True


def find_cif(out_dir):
    """출력 폴더에서 예측 구조를 찾는다.

    ★ 경로를 이름으로 조립하면 안 된다. Boltz 는 **입력 YAML 파일명**으로 출력 폴더와
    파일명을 정한다. 절단 재시도에서 YAML 을 `8bzc_t.yaml` 로 썼더니 결과가
    `boltz_results_8bzc_t/.../8bzc_t_model_0.cif` 로 나왔고, `8bzc_model_0.cif` 를
    찾던 내 코드는 **성공한 예측 6건을 실패로 기록했다**(로그에는 failed examples: 0).
    '파일이 있는지 본다'는 규칙은 옳았지만 경로 조립이 틀렸다. 그래서 glob 으로 찾는다.
    """
    import glob
    hits = sorted(glob.glob(os.path.join(out_dir, "**", "*_model_0.cif"), recursive=True))
    return hits[0] if hits else None


def run_boltz(yaml_path, out_dir, code, extra=()):
    cmd = ["conda", "run", "-n", "boltz2", "boltz", "predict", yaml_path,
           "--out_dir", out_dir, "--diffusion_samples", "1",
           "--accelerator", "gpu", "--devices", "1", "--no_kernels", *extra]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return find_cif(out_dir), (p.stdout + p.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default=os.path.join(R, "data/postcutoff/set_eval.tsv"))
    ap.add_argument("--work", default=os.path.join(R, "runs", "s7"))
    ap.add_argument("--struct-dir", default=os.path.join(R, "data/postcutoff/structures"))
    ap.add_argument("--msa-rows", type=int, default=512, help="OOM 복구 시 절단 행수")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(a.struct_dir, exist_ok=True)

    rows = list(csv.DictReader(open(a.set), delimiter="\t"))
    if a.limit:
        rows = rows[:a.limit]
    print(f"대상 {len(rows)}개 (컷오프 이후) · 프로토콜은 3단계와 동일", flush=True)

    out_rows = []
    for i, r in enumerate(rows, 1):
        code, pep = r["pdb_id"], r["pep_seq"]
        rec = dict(pdb_id=code, cluster_id=r["cluster_id"], release_date=r["release_date"],
                   resolution=r["resolution"], rec_len=r["rec_len"], pep_len=r["pep_len"],
                   pep_seq=pep, rec_desc=r["rec_desc"],
                   scorable=int(len(pep.replace("X", "")) >= MIN_PEP))

        ref = os.path.join(a.struct_dir, f"{code}.cif")
        if not download_cif(code, ref):
            rec.update(predicted=0, protocol="실패", note="결정구조 내려받기 실패")
            out_rows.append(rec)
            print(f"  [{i:2}/{len(rows)}] {code} 구조 다운로드 실패", flush=True)
            continue

        # Boltz 는 X(비표준)를 처리하지 못하는 경우가 있어 표준 잔기만 넘긴다
        pep_clean = "".join(c for c in pep if c in "ACDEFGHIKLMNPQRSTVWY")
        rec["pep_seq_used"] = pep_clean
        if len(pep_clean) < MIN_PEP:
            rec.update(predicted=0, protocol="건너뜀",
                       note=f"표준 잔기 {len(pep_clean)}개 — 채점 불가")
            out_rows.append(rec)
            print(f"  [{i:2}/{len(rows)}] {code} 건너뜀 ({len(pep_clean)}잔기)", flush=True)
            continue

        y = os.path.join(a.work, f"{code}.yaml")
        with open(y, "w") as f:
            f.write("version: 1\nsequences:\n")
            f.write(f"  - protein:\n      id: A\n      sequence: {r['rec_seq']}\n")
            f.write(f"  - protein:\n      id: B\n      sequence: {pep_clean}\n")
        out = os.path.join(a.work, f"o_{code}")
        hit = find_cif(out)
        t0 = time.time()
        protocol = "A_msa1024"
        if hit is None:
            # 앞선 실행의 절단 복구 결과가 남아 있으면 그것을 쓴다
            prev_t = find_cif(os.path.join(a.work, f"ot_{code}"))
            if prev_t:
                hit, protocol = prev_t, f"B_msa{a.msa_rows}절단"
        if hit is None:
            hit, log = run_boltz(y, out, code, extra=("--use_msa_server",))
            open(os.path.join(a.work, f"log_{code}.txt"), "w").write(log)
            if hit is None and "ran out of memory" in log:
                # 3c 와 같은 복구: 받아둔 MSA 를 잘라 다시
                msa = os.path.join(out, f"boltz_results_{code}", "msa", f"{code}_0.csv")
                if os.path.exists(msa):
                    mt = truncate(msa, os.path.join(a.work, f"{code}_0t.csv"), a.msa_rows)
                    y2 = os.path.join(a.work, f"{code}_t.yaml")
                    with open(y2, "w") as f:
                        f.write("version: 1\nsequences:\n")
                        f.write(f"  - protein:\n      id: A\n      sequence: {r['rec_seq']}\n"
                                f"      msa: {mt}\n")
                        f.write(f"  - protein:\n      id: B\n      sequence: {pep_clean}\n"
                                f"      msa: empty\n")
                    out2 = os.path.join(a.work, f"ot_{code}")
                    hit, log2 = run_boltz(y2, out2, code)
                    open(os.path.join(a.work, f"log_{code}_trunc.txt"), "w").write(log2)
                    protocol = f"B_msa{a.msa_rows}절단"
        dt = time.time() - t0

        if hit is None:
            rec.update(predicted=0, protocol="실패", wall_s=round(dt, 1), note="OOM 또는 예측 실패")
            print(f"  [{i:2}/{len(rows)}] {code} 예측 실패", flush=True)
        else:
            rec.update(predicted=1, protocol=protocol, wall_s=round(dt, 1), note="")
            try:
                s = scoring.score_pair(ref, hit, r["rec_chain"], r["pep_chain"])
                rec.update({k: (round(v, 4) if isinstance(v, float) else v)
                            for k, v in s.items()})
                print(f"  [{i:2}/{len(rows)}] {code} LRMSD {s['lrmsd']:7.3f}  "
                      f"DockQ {s['dockq']:.3f}  pep {rec['pep_len']}잔기  "
                      f"{protocol}  {dt:.0f}s", flush=True)
            except Exception as e:  # noqa: BLE001
                rec["note"] = f"채점실패 {type(e).__name__}: {e}"
                print(f"  [{i:2}/{len(rows)}] {code} 채점실패 — {e}", flush=True)
            cj = os.path.join(os.path.dirname(hit), f"confidence_{code}_model_0.json")
            if os.path.exists(cj):
                c = json.load(open(cj))
                rec["iptm"] = round(c.get("iptm", float("nan")), 4)
                rec["plddt"] = round(c.get("complex_plddt", float("nan")), 4)
        out_rows.append(rec)

    cols = ["pdb_id", "cluster_id", "release_date", "resolution", "rec_len", "pep_len",
            "pep_seq", "pep_seq_used", "rec_desc", "scorable", "predicted", "protocol",
            "rec_superpose_rmsd", "lrmsd", "irmsd", "fnat", "dockq", "iptm", "plddt",
            "n_pep_matched", "n_native_contacts", "n_pred_contacts", "wall_s", "note"]
    out_csv = os.path.join(R, "results", "07_postcutoff_scores.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for x in out_rows:
            w.writerow(x)

    good = [x for x in out_rows if x.get("dockq") not in ("", None) and x["scorable"]]
    nfail = sum(1 for x in out_rows if x.get("predicted") == 0)
    print(f"\n=== 7단계 집계 ===")
    print(f"대상 {len(out_rows)} · 예측 실패/건너뜀 {nfail} · 채점 {len(good)}")
    if good:
        dq = np.array([x["dockq"] for x in good], float)
        lr = np.array([x["lrmsd"] for x in good], float)
        print(f"★ 묶음 1개=항목 1개 (n={len(good)})")
        print(f"  DockQ 중앙 {np.median(dq):.3f} (사분위 {np.percentile(dq,25):.3f}~{np.percentile(dq,75):.3f})")
        print(f"  LRMSD 중앙 {np.median(lr):.3f} Å")
        print(f"  DockQ ≥0.80 {int((dq>=0.80).sum())}/{len(dq)} · LRMSD ≤2Å {int((lr<=2).sum())}/{len(lr)}")
        from collections import Counter
        print("  프로토콜:", dict(Counter(x["protocol"] for x in good)))
    print(f"\n기록: {out_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
