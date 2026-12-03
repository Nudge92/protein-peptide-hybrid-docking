#!/usr/bin/env python3
"""Boltz-2 prediction for the three targets, matched to the MDM2-p53 protocol.

3 seeds x 5 diffusion samples = 15 models per target, same as the existing
MDM2-p53 run, so Method B is on equal footing across the three targets.

Measures peak VRAM and wall time per run and records them.  Refuses to
overwrite an existing output CSV.
"""
from __future__ import annotations
import argparse, csv, json, os, pathlib, subprocess, time, threading
import sys

BOLTZ = "/home/nudge/miniforge3/envs/boltz2/bin/boltz"
SEEDS = [20261128, 20261129, 20261130]
SAMPLES = 5


def peak_vram_watch(stop, out):
    """Poll nvidia-smi for the max memory used by any python process."""
    best = 0
    while not stop.is_set():
        try:
            r = subprocess.run(
                ["nvidia-smi", "--query-compute-apps=used_memory",
                 "--format=csv,noheader,nounits"],
                capture_output=True, text=True, timeout=5)
            vals = [int(x) for x in r.stdout.split() if x.strip().isdigit()]
            if vals:
                best = max(best, max(vals))
        except Exception:
            pass
        stop.wait(1.0)
    out["peak_mib"] = best


def run_one(target, rec_seq, pep_seq, seed, workdir):
    wd = pathlib.Path(workdir) / f"{target}_seed{seed}"
    wd.mkdir(parents=True, exist_ok=True)
    y = wd / f"{target}.yaml"
    y.write_text("version: 1\nsequences:\n"
                 f"  - protein:\n      id: A\n      sequence: {rec_seq}\n"
                 f"  - protein:\n      id: B\n      sequence: {pep_seq}\n")
    out = wd / "out"
    cmd = [BOLTZ, "predict", str(y), "--out_dir", str(out), "--use_msa_server",
           "--diffusion_samples", str(SAMPLES), "--seed", str(seed),
           "--output_format", "mmcif", "--no_kernels"]
    stop = threading.Event()
    vr = {}
    t = threading.Thread(target=peak_vram_watch, args=(stop, vr), daemon=True)
    t.start()
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    dt = round(time.time() - t0, 1)
    stop.set()
    t.join(timeout=5)
    (wd / "boltz.log").write_text((p.stdout or "") + "\n---STDERR---\n" + (p.stderr or ""))
    cifs = sorted(out.rglob(f"{target}_model_*.cif"))
    return dict(target=target, seed=seed, n_models=len(cifs), wall_s=dt,
                peak_vram_mib=vr.get("peak_mib"), returncode=p.returncode,
                oom=("out of memory" in (p.stdout + p.stderr).lower()),
                out_dir=str(out), models=" ".join(c.name for c in cifs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True, help="TSV: target,rec_seq,pep_seq")
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if os.path.exists(a.out) and not a.force:
        sys.exit(f"REFUSING to overwrite {a.out}")

    rows = list(csv.DictReader(open(a.targets), delimiter="\t"))
    recs = []
    for r in rows:
        for seed in SEEDS:
            print(f"--- {r['target']} seed {seed}", flush=True)
            rec = run_one(r["target"], r["rec_seq"], r["pep_seq"], seed, a.work)
            print(f"    models {rec['n_models']}  {rec['wall_s']}s  "
                  f"peak VRAM {rec['peak_vram_mib']} MiB  rc={rec['returncode']}"
                  f"{'  OOM' if rec['oom'] else ''}", flush=True)
            recs.append(rec)
    pathlib.Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(recs[0].keys()))
        w.writeheader()
        w.writerows(recs)
    tot = sum(r["wall_s"] for r in recs)
    pk = max((r["peak_vram_mib"] or 0) for r in recs)
    print(f"\ntotal wall {tot:.0f}s  max peak VRAM {pk} MiB  models "
          f"{sum(r['n_models'] for r in recs)}")


if __name__ == "__main__":
    main()
