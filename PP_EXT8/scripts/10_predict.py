#!/usr/bin/env python3
"""Method B - Boltz-2 co-folding for the extension targets.

Protocol copied from the existing 3-target study (scripts/ai/42_predict_targets.py):
  3 seeds x 5 diffusion samples = 15 models per target
  same seeds, same recycling/sampling defaults, --use_msa_server, mmcif output

The accelerator is an explicit argument and is recorded in every row, because this
project ran predictions on both:

  * 2026-12-04/05, GPU unusable (kernel module 580.178.04 vs driver 580.196.07,
    CUDA error 804) -> all four new targets predicted with `--accelerator cpu`.
  * 2026-12-05 after a reboot the GPU came back (both 580.196.07) -> the four new
    targets were re-predicted with `--accelerator gpu`, matching the existing
    3-target study's hardware.  The CPU predictions are kept in work/boltz_cpu so
    the two accelerators can be compared on identical (target, seed) pairs.

Modified residues are declared, never deleted:
  pep_mods "5:SEP" -> modifications: [{position: 5, ccd: SEP}]

OOM TRAP: on this 8 GiB card boltz can run out of VRAM and still exit 0, so
returncode alone is not a success test.  Success is `n_models == SAMPLES`; the
row carries `complete` so a short run can never be read as a finished one.
"""
from __future__ import annotations
import argparse, csv, hashlib, os, pathlib, subprocess, sys, threading, time

BOLTZ = "/home/nudge/miniforge3/envs/boltz2/bin/boltz"
SEEDS = [20261128, 20261129, 20261130]
SAMPLES = 5


def peak_rss_watch(pid, stop, out):
    """Sample the RSS of the process tree (KiB) and the GPU's used VRAM (MiB)."""
    best, best_vram = 0, 0
    while not stop.is_set():
        try:
            pids = subprocess.run(["ps", "-o", "rss=", "--ppid", str(pid), "-p", str(pid)],
                                  capture_output=True, text=True, timeout=5).stdout
            best = max(best, sum(int(x) for x in pids.split() if x.isdigit()))
        except Exception:
            pass
        try:
            q = subprocess.run(["nvidia-smi", "--query-gpu=memory.used",
                                "--format=csv,noheader,nounits"],
                               capture_output=True, text=True, timeout=5).stdout.strip()
            # NOTE: this is whole-GPU used VRAM, not this process's own.  The desktop
            # also holds a few hundred MiB, so it is an upper bound, not an
            # attribution.  Recorded as such in runtime_memory.csv.
            if q:
                best_vram = max(best_vram, int(q.splitlines()[0]))
        except Exception:
            pass
        stop.wait(2.0)
    out["peak_rss_kib"] = best
    out["peak_vram_mib"] = best_vram


def md5(p):
    h = hashlib.md5()
    h.update(pathlib.Path(p).read_bytes())
    return h.hexdigest()


def write_yaml(path, rec_seq, pep_seq, pep_mods):
    lines = ["version: 1", "sequences:",
             "  - protein:", "      id: A", f"      sequence: {rec_seq}",
             "  - protein:", "      id: B", f"      sequence: {pep_seq}"]
    if pep_mods:
        lines.append("      modifications:")
        for m in pep_mods.split(";"):
            pos, ccd = m.split(":")
            lines += [f"        - position: {int(pos)}", f"          ccd: {ccd}"]
    pathlib.Path(path).write_text("\n".join(lines) + "\n")


def run_one(row, seed, workdir, accel, samples=SAMPLES):
    tgt = row["target"]
    wd = pathlib.Path(workdir) / f"{tgt}_seed{seed}"
    wd.mkdir(parents=True, exist_ok=True)
    y = wd / f"{tgt}.yaml"
    write_yaml(y, row["rec_seq"], row["pep_seq"], row.get("pep_mods", ""))
    out = wd / "out"
    cmd = [BOLTZ, "predict", str(y), "--out_dir", str(out), "--use_msa_server",
           "--diffusion_samples", str(samples), "--seed", str(seed),
           "--output_format", "mmcif", "--no_kernels",
           "--accelerator", accel, "--num_workers", "0"]
    t0 = time.time()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    stop, vr = threading.Event(), {}
    th = threading.Thread(target=peak_rss_watch, args=(p.pid, stop, vr), daemon=True)
    th.start()
    log = p.communicate()[0] or ""
    dt = round(time.time() - t0, 1)
    stop.set(); th.join(timeout=6)
    (wd / "boltz.log").write_text(log)
    cifs = sorted(out.rglob(f"{tgt}_model_*.cif"))
    msas = sorted((out / f"boltz_results_{tgt}" / "msa").glob(f"{tgt}_?.csv"))
    low = log.lower()
    return dict(target=tgt, pdb_id=row["pdb_id"], seed=seed, accelerator=accel,
                diffusion_samples=samples, n_models=len(cifs),
                complete=(len(cifs) == samples), wall_s=dt,
                peak_rss_mib=round((vr.get("peak_rss_kib") or 0) / 1024, 1),
                peak_gpu_vram_mib_whole_device=vr.get("peak_vram_mib") or 0,
                returncode=p.returncode,
                oom=("out of memory" in low or "killed" in low or "cuda" in low and "error" in low),
                msa_md5=" ".join(f"{m.name}={md5(m)}" for m in msas),
                out_dir=str(out), models=" ".join(c.name for c in cifs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--accelerator", required=True, choices=["cpu", "gpu"],
                    help="recorded in every row; no default, so it is never implicit")
    ap.add_argument("--only", nargs="*", help="run only these targets")
    ap.add_argument("--seeds", nargs="*", type=int, default=SEEDS,
                    help="override the seed list (probing only; the study uses all three)")
    ap.add_argument("--samples", type=int, default=SAMPLES,
                    help="diffusion samples per run; the study uses 5")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if os.path.exists(a.out) and not a.force:
        sys.exit(f"REFUSING to overwrite {a.out}")
    rows = [r for r in csv.DictReader(open(a.targets), delimiter="\t")
            if not a.only or r["target"] in a.only]
    if not rows:
        sys.exit("no targets selected")
    recs = []
    for r in rows:
        for seed in a.seeds:
            print(f"--- {r['target']} seed {seed}  ({r['rec_len']}+{r['pep_len']} aa) "
                  f"[{a.accelerator}]", flush=True)
            rec = run_one(r, seed, a.work, a.accelerator, a.samples)
            print(f"    models {rec['n_models']}/{a.samples}  {rec['wall_s']}s  "
                  f"peak RSS {rec['peak_rss_mib']} MiB  "
                  f"peak VRAM(device) {rec['peak_gpu_vram_mib_whole_device']} MiB  "
                  f"rc={rec['returncode']}"
                  f"{'  INCOMPLETE' if not rec['complete'] else ''}"
                  f"{'  OOM-SUSPECT' if rec['oom'] else ''}", flush=True)
            recs.append(rec)
            # write after EVERY run: a later OOM must not lose the finished rows
            pathlib.Path(a.out).parent.mkdir(parents=True, exist_ok=True)
            with open(a.out, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(recs[0].keys()))
                w.writeheader(); w.writerows(recs)
    bad = [f"{r['target']}/{r['seed']} ({r['n_models']}/{a.samples})" for r in recs if not r["complete"]]
    print(f"\n{len(recs)} runs, {sum(r['complete'] for r in recs)} complete -> {a.out}")
    if bad:
        print("INCOMPLETE RUNS (do not treat as finished):", "; ".join(bad))
        sys.exit(2)


if __name__ == "__main__":
    main()
