#!/usr/bin/env python3
"""Method B - Boltz-2 co-folding for the extension targets.

Protocol copied from the existing 3-target study (scripts/ai/42_predict_targets.py):
  3 seeds x 5 diffusion samples = 15 models per target
  same seeds, same recycling/sampling defaults, --use_msa_server, mmcif output

ONE DEVIATION, forced and recorded: `--accelerator cpu`.
The GPU on this machine is unusable right now -- the loaded NVIDIA kernel module
(580.178.04) and the installed userspace driver (580.196.07) disagree, so CUDA
returns error 804 and nvidia-smi refuses to start.  Fixing it needs root and a
reboot.  Nothing else about the prediction settings is changed.

Modified residues are declared, never deleted:
  pep_mods "5:SEP" -> modifications: [{position: 5, ccd: SEP}]
"""
from __future__ import annotations
import argparse, csv, hashlib, os, pathlib, subprocess, sys, threading, time

BOLTZ = "/home/nudge/miniforge3/envs/boltz2/bin/boltz"
SEEDS = [20261128, 20261129, 20261130]
SAMPLES = 5


def peak_rss_watch(pid, stop, out):
    """Sample the RSS of the process tree (KiB) until stop is set."""
    best = 0
    while not stop.is_set():
        tot = 0
        try:
            pids = subprocess.run(["ps", "-o", "rss=", "--ppid", str(pid), "-p", str(pid)],
                                  capture_output=True, text=True, timeout=5).stdout
            tot = sum(int(x) for x in pids.split() if x.isdigit())
        except Exception:
            pass
        best = max(best, tot)
        stop.wait(2.0)
    out["peak_rss_kib"] = best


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


def run_one(row, seed, workdir):
    tgt = row["target"]
    wd = pathlib.Path(workdir) / f"{tgt}_seed{seed}"
    wd.mkdir(parents=True, exist_ok=True)
    y = wd / f"{tgt}.yaml"
    write_yaml(y, row["rec_seq"], row["pep_seq"], row.get("pep_mods", ""))
    out = wd / "out"
    cmd = [BOLTZ, "predict", str(y), "--out_dir", str(out), "--use_msa_server",
           "--diffusion_samples", str(SAMPLES), "--seed", str(seed),
           "--output_format", "mmcif", "--no_kernels",
           "--accelerator", "cpu", "--num_workers", "0"]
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
    return dict(target=tgt, pdb_id=row["pdb_id"], seed=seed, accelerator="cpu",
                diffusion_samples=SAMPLES, n_models=len(cifs), wall_s=dt,
                peak_rss_mib=round((vr.get("peak_rss_kib") or 0) / 1024, 1),
                returncode=p.returncode,
                oom=("out of memory" in log.lower() or "killed" in log.lower()),
                msa_md5=" ".join(f"{m.name}={md5(m)}" for m in msas),
                out_dir=str(out), models=" ".join(c.name for c in cifs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", nargs="*", help="run only these targets")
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
        for seed in SEEDS:
            print(f"--- {r['target']} seed {seed}  ({r['rec_len']}+{r['pep_len']} aa)", flush=True)
            rec = run_one(r, seed, a.work)
            print(f"    models {rec['n_models']}  {rec['wall_s']}s  "
                  f"peak RSS {rec['peak_rss_mib']} MiB  rc={rec['returncode']}"
                  f"{'  OOM' if rec['oom'] else ''}", flush=True)
            recs.append(rec)
            # write after EVERY run: a later OOM must not lose the finished rows
            pathlib.Path(a.out).parent.mkdir(parents=True, exist_ok=True)
            with open(a.out, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(recs[0].keys()))
                w.writeheader(); w.writerows(recs)
    print(f"\ntotal wall {sum(r['wall_s'] for r in recs):.0f}s  "
          f"max peak RSS {max(r['peak_rss_mib'] for r in recs)} MiB  "
          f"models {sum(r['n_models'] for r in recs)} -> {a.out}")


if __name__ == "__main__":
    main()
