#!/usr/bin/env python3
"""Accelerator control: does running Boltz-2 on CPU instead of GPU change the answer?

This is not a planned experiment that happened to work out -- it is forced.  The
GPU was unusable on 2026-12-04/05 (kernel module 580.178.04 vs driver 580.196.07,
CUDA error 804), so all four new targets were first predicted with
`--accelerator cpu`.  After a reboot fixed the driver, three of them were
re-predicted on GPU (1QJB does not fit in 8 GiB -- see
results/13_gpu_capacity_probe.csv).  That leaves a PAIRED set:

  3 targets x 3 seeds x 5 diffusion samples = 45 models, predicted twice,
  identical input YAML, identical seed, identical sampling, different accelerator.

The question this answers is not "are the coordinates bit-identical" -- they
cannot be, different kernels reduce in a different order -- but "does the
accelerator change the number the study reports", i.e. DockQ and, above all,
WHICH model ipTM ranking picks.

Nothing is predicted here.  Only structures already on disk are read.
"""
from __future__ import annotations
import argparse, csv, importlib.util, pathlib, re, statistics, sys

import numpy as np

EXT = pathlib.Path("/home/nudge/Project/PP_EXT8")
PAIRED = ["1d4t", "1evh", "1pq1"]
SEEDS = ["seed20261128", "seed20261129", "seed20261130"]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


U = load("u30", EXT / "scripts/30_unified_dockq.py")
C = load("c07", EXT / "scripts/07_check_coords_unchanged.py")


def model_path(root, target, seed, idx):
    hits = list((root / f"{target}_{seed}").rglob(f"{target}_model_{idx}.cif"))
    return hits[0] if hits else None


def pose_rmsd(a, b):
    """Relative-pose RMSD: superpose on chain A, then measure chain B.

    This is the quantity DockQ depends on.  A whole-structure RMSD would hide a
    pose difference behind a receptor that is fine, and a raw per-atom distance
    would report the arbitrary placement of the box.
    """
    ha, hb = C.heavy(a), C.heavy(b)
    keys = sorted(set(ha) & set(hb))
    rec = [k for k in keys if k[0] == "A"]
    pep = [k for k in keys if k[0] == "B"]
    if len(rec) < 4 or not pep:
        return None, None, len(keys)
    P = np.array([ha[k] for k in rec]); Q = np.array([hb[k] for k in rec])
    rec_rmsd, apply = C.kabsch(P, Q)
    Pp = np.array([ha[k] for k in pep]); Qp = np.array([hb[k] for k in pep])
    pep_rmsd = float(np.sqrt(((apply(Pp) - Qp) ** 2).sum(1).mean()))
    return round(rec_rmsd, 4), round(pep_rmsd, 4), len(keys)


def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    if len(xs) < 3:
        return None
    rx, ry = rank(xs), rank(ys)
    mx, my = statistics.fmean(rx), statistics.fmean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    return round(num / den, 4) if den else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu-root", default=str(EXT / "work/boltz"))
    ap.add_argument("--cpu-root", default=str(EXT / "work/boltz_cpu"))
    ap.add_argument("--out", default=str(EXT / "results/14_accelerator_paired.csv"))
    ap.add_argument("--summary-out", default=str(EXT / "results/14_accelerator_summary.csv"))
    a = ap.parse_args()
    gpu_root, cpu_root = pathlib.Path(a.gpu_root), pathlib.Path(a.cpu_root)

    rows = []
    for target in PAIRED:
        ref = U.REFS[target]
        assert ref.exists(), ref
        for seed in SEEDS:
            for idx in range(5):
                g = model_path(gpu_root, target, seed, idx)
                c = model_path(cpu_root, target, seed, idx)
                if g is None or c is None:
                    rows.append(dict(target=target, seed=seed, model_index=idx,
                                     status="MISSING",
                                     gpu_path=str(g) if g else "", cpu_path=str(c) if c else ""))
                    continue
                dg, dc = U.dockq(g, ref), U.dockq(c, ref)
                cg, cc = U.confidence_of(g), U.confidence_of(c)
                rr, pr, natoms = pose_rmsd(g, c)
                rows.append(dict(
                    target=target, seed=seed, model_index=idx, status="ok",
                    dockq_gpu=dg.get("DockQ"), dockq_cpu=dc.get("DockQ"),
                    delta_dockq_gpu_minus_cpu=(None if dg.get("DockQ") is None or dc.get("DockQ") is None
                                               else round(dg["DockQ"] - dc["DockQ"], 4)),
                    iptm_gpu=cg.get("iptm"), iptm_cpu=cc.get("iptm"),
                    irmsd_gpu=dg.get("iRMSD"), irmsd_cpu=dc.get("iRMSD"),
                    fnat_gpu=dg.get("fnat"), fnat_cpu=dc.get("fnat"),
                    receptor_internal_rmsd_A=rr, relative_pose_rmsd_A=pr,
                    shared_heavy_atoms=natoms,
                    dockq_ok_gpu=dg.get("ok"), dockq_ok_cpu=dc.get("ok"),
                    gpu_path=str(g), cpu_path=str(c), reference=str(ref)))
                print(f"{target} {seed} m{idx}  DockQ gpu {dg.get('DockQ')} / cpu {dc.get('DockQ')}"
                      f"  pose RMSD {pr} A", flush=True)

    pathlib.Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    keys = sorted({k for r in rows for k in r})
    head = ["target", "seed", "model_index", "status", "dockq_gpu", "dockq_cpu",
            "delta_dockq_gpu_minus_cpu", "iptm_gpu", "iptm_cpu",
            "relative_pose_rmsd_A", "receptor_internal_rmsd_A"]
    order = head + [k for k in keys if k not in head]
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=order); w.writeheader(); w.writerows(rows)

    # ---------- per-target summary ----------
    summ = []
    for target in PAIRED:
        rs = [r for r in rows if r["target"] == target and r.get("status") == "ok"
              and r.get("dockq_gpu") is not None and r.get("dockq_cpu") is not None]
        if not rs:
            continue
        d = [abs(r["delta_dockq_gpu_minus_cpu"]) for r in rs]
        # the quantity the study reports: the ipTM-ranked pick, on each accelerator
        def pick(side):
            best = max(rs, key=lambda r: (r[f"iptm_{side}"] if r[f"iptm_{side}"] is not None else -1,
                                          -r["model_index"]))
            return best
        pg, pc = pick("gpu"), pick("cpu")
        same_model = (pg["seed"], pg["model_index"]) == (pc["seed"], pc["model_index"])
        summ.append(dict(
            target=target, n_paired_models=len(rs),
            mean_abs_delta_dockq=round(statistics.fmean(d), 4),
            median_abs_delta_dockq=round(statistics.median(d), 4),
            max_abs_delta_dockq=round(max(d), 4),
            spearman_dockq_gpu_vs_cpu=spearman([r["dockq_gpu"] for r in rs],
                                               [r["dockq_cpu"] for r in rs]),
            mean_relative_pose_rmsd_A=round(statistics.fmean(
                [r["relative_pose_rmsd_A"] for r in rs if r["relative_pose_rmsd_A"] is not None]), 4),
            max_relative_pose_rmsd_A=round(max(
                [r["relative_pose_rmsd_A"] for r in rs if r["relative_pose_rmsd_A"] is not None]), 4),
            top_pick_gpu=f"{pg['seed']}|m{pg['model_index']}",
            top_pick_cpu=f"{pc['seed']}|m{pc['model_index']}",
            top_pick_same_model=same_model,
            dockq_of_gpu_pick_scored_on_gpu=pg["dockq_gpu"],
            dockq_of_cpu_pick_scored_on_cpu=pc["dockq_cpu"],
            delta_reported_topranked_dockq=round(pg["dockq_gpu"] - pc["dockq_cpu"], 4)))
    with open(a.summary_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summ[0].keys())); w.writeheader(); w.writerows(summ)

    print(f"\nwrote {a.out} ({len(rows)} rows) and {a.summary_out} ({len(summ)} rows)")
    for s in summ:
        print(f"  {s['target']}: mean|dDockQ| {s['mean_abs_delta_dockq']}  "
              f"max {s['max_abs_delta_dockq']}  pose RMSD mean {s['mean_relative_pose_rmsd_A']} A  "
              f"top pick same: {s['top_pick_same_model']}  "
              f"reported top-ranked dDockQ {s['delta_reported_topranked_dockq']}")


if __name__ == "__main__":
    main()
