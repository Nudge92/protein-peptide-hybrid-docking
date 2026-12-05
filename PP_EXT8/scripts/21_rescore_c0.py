#!/usr/bin/env python3
"""Method C0 - PHYSICAL RESCORING of the Boltz-2 models, coordinates untouched.

Why this arm exists: C1 and C2b change the structure AND re-rank it, so an
improvement in model selection cannot be attributed to one or the other.  C0
re-ranks with the same physical energy function while leaving every coordinate
where Boltz-2 put it.

Workflow:  complex.pdb (both chains, coordinate-asserted) -> topoaa
           -> emscoring nemsteps=0 -> caprieval

Two things had to be settled before this arm could be claimed:
  1. HADDOCK3's scoring modules score each `molecules` entry as ONE structure, so
     the split receptor/peptide form used by C1/C2b is scored as two monomers.
     The input here is therefore a single complex PDB.
  2. The stock CNS 1.3 r9 build aborts in emscoring with
     '%PARRDR error ... exceeded MAXCP (PARAM) parameter'.  MAXCP is a
     compile-time bound.  This arm runs against a locally rebuilt CNS with
     MAXCP/MAXCB/MAXCI = 30000; that build reproduces the existing study's
     recorded C1 numbers exactly (see docs).

Every run records the measured coordinate change, so 'coordinates unchanged' is
a measurement in the output CSV and not a claim in a comment.
"""
from __future__ import annotations
import argparse, csv, glob, hashlib, json, os, pathlib, re, shutil, subprocess, sys, time

HERE = pathlib.Path(__file__).resolve().parent
HADDOCK = str(HERE / "haddock3_run_bigcp.sh")
PY_STRUCT = "/home/nudge/miniforge3/envs/mdm2p53-core/bin/python"
SEED_RE = re.compile(r"seed\d+")

CFG = """run_dir = "run_C0"
mode = "local"
ncores = 4
clean = false
molecules = ["complex.pdb"]
[topoaa]
autohis = true
[emscoring]
nemsteps = 0
[caprieval]
reference_fname = "reference.pdb"
"""


def seed_of(p):
    hits = [m.group(0) for part in pathlib.Path(p).resolve().parts
            for m in [SEED_RE.search(part)] if m]
    return hits[-1] if hits else ""


def tag_of(target, p):
    mp = pathlib.Path(p).resolve()
    return (f"{target}_{seed_of(mp) or 'noseed'}_"
            f"{hashlib.sha256(str(mp).encode()).hexdigest()[:8]}_{mp.stem}")


def capri_last(run_dir):
    caps = sorted(run_dir.glob("*_caprieval/capri_ss.tsv"))
    if not caps:
        return None
    rows = list(csv.DictReader(open(caps[-1]), delimiter="\t"))
    return rows[0] if rows else None


def emscore(run_dir):
    tsv = sorted(run_dir.glob("*_emscoring/emscoring.tsv"))
    if not tsv:
        return None, None
    rows = list(csv.DictReader(open(tsv[-1]), delimiter="\t"))
    if not rows:
        return None, None
    s = rows[0].get("score")
    return (float(s) if s not in (None, "", "None") else None), rows[0].get("structure")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--models", nargs="+", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if os.path.exists(a.out) and not a.force:
        sys.exit(f"REFUSING to overwrite {a.out}")

    tags = [tag_of(a.target, m) for m in a.models]
    if len(set(tags)) != len(tags):
        sys.exit("FAIL: two input models share a work-directory tag")

    rows = []
    for i, (m, tag) in enumerate(zip(a.models, tags), 1):
        mp = pathlib.Path(m)
        wd = pathlib.Path(a.work) / tag
        if wd.exists():
            if not a.force:
                sys.exit(f"REFUSING to delete existing work dir {wd}")
            shutil.rmtree(wd)
        wd.mkdir(parents=True)
        rec = dict(target=a.target, model=mp.name, model_id=tag, seed=seed_of(mp),
                   model_path=str(mp), arm="C0")
        r = subprocess.run([PY_STRUCT, "-I", str(HERE / "06_cif_to_complex_pdb.py"),
                            "--cif", str(mp), "--out", str(wd / "complex.pdb")],
                           capture_output=True, text=True)
        if r.returncode != 0:
            rec.update(status="convert_failed", note=(r.stdout + r.stderr)[-200:])
            rows.append(rec); print(f"  [{i}/{len(a.models)}] {mp.name}: CONVERT FAILED", flush=True)
            continue
        shutil.copyfile(a.reference, wd / "reference.pdb")
        (wd / "C0.cfg").write_text(CFG)
        t0 = time.time()
        p = subprocess.run([HADDOCK, str(wd.resolve()), "C0.cfg"],
                           capture_output=True, text=True)
        rec["wall_s"] = round(time.time() - t0, 1)
        rec["returncode"] = p.returncode
        rd = wd / "run_C0"
        cap = capri_last(rd) if rd.is_dir() else None
        sc, struct = emscore(rd) if rd.is_dir() else (None, None)
        rec["haddock_score"] = sc
        if cap:
            for k in ("dockq", "irmsd", "lrmsd", "fnat", "ilrmsd", "score"):
                rec[k] = float(cap[k]) if cap.get(k) not in (None, "", "-") else None
            rec["status"] = "ok"
        else:
            rec["status"] = "no_caprieval"
            rec["note"] = (p.stdout[-150:] + p.stderr[-150:]).replace("\n", " ")
        # measured coordinate change
        outs = sorted(rd.glob("*_emscoring/emscoring_*.pdb")) if rd.is_dir() else []
        if outs:
            jf = wd / "coord_check.json"
            subprocess.run([PY_STRUCT, "-I", str(HERE / "07_check_coords_unchanged.py"),
                            "--inputs", str(wd / "complex.pdb"),
                            "--output", str(outs[0]), "--json", str(jf)],
                           capture_output=True, text=True)
            if jf.exists():
                d = json.loads(jf.read_text())
                for k in ("raw_max", "internal_rmsd_all", "relative_pose_rmsd",
                          "verdict_internal", "verdict_relative_pose"):
                    rec[k] = d.get(k)
        rows.append(rec)
        print(f"  [{i}/{len(a.models)}] {mp.name}: {rec['status']} "
              f"score {rec.get('haddock_score')} dockq {rec.get('dockq')} "
              f"pose_rmsd {rec.get('relative_pose_rmsd')} {rec['wall_s']}s", flush=True)
        cols = ["target", "model", "model_id", "seed", "model_path", "arm", "status",
                "haddock_score", "dockq", "irmsd", "lrmsd", "fnat", "ilrmsd", "score",
                "raw_max", "internal_rmsd_all", "relative_pose_rmsd",
                "verdict_internal", "verdict_relative_pose", "wall_s", "returncode", "note"]
        pathlib.Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        with open(a.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
            w.writeheader(); w.writerows(rows)
    ok = sum(1 for r in rows if r.get("status") == "ok")
    print(f"\n{ok}/{len(rows)} rescored -> {a.out}")


if __name__ == "__main__":
    main()
