#!/usr/bin/env python3
"""Method C — apply hybrid refinement to every Boltz-2 model of a target.

Arms
  C1   topoaa -> emref                     (energy minimisation only, no restraints)
  C2a  topoaa -> flexref -> emref          (NO restraints; documented control)
  C2b  topoaa -> flexref -> emref          (AIR restraints DERIVED FROM THE PREDICTION)

The reference complex is passed to caprieval for SCORING ONLY.  No restraint and
no input coordinate is taken from it.

Each model is converted with scripts/40 (coordinate preservation asserted) and,
for C2b, restraints are built with scripts/41 from that same prediction.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, os, pathlib, re, shutil, subprocess, sys, time

HERE = pathlib.Path(__file__).resolve().parent
HADDOCK = "/home/nudge/Project/elix/mdm2p53/scripts/haddock/haddock3_run.sh"
PY_STRUCT = "/home/nudge/miniforge3/envs/mdm2p53-core/bin/python"

CFG = {
 "C1": """run_dir = "run_C1"
mode = "local"
ncores = 4
molecules = ["receptor.pdb", "peptide.pdb"]
[topoaa]
autohis = true
[emref]
nemsteps = 200
[caprieval]
reference_fname = "reference.pdb"
""",
 "C2a": """run_dir = "run_C2a"
mode = "local"
ncores = 4
molecules = ["receptor.pdb", "peptide.pdb"]
[topoaa]
autohis = true
[flexref]
[emref]
nemsteps = 200
[caprieval]
reference_fname = "reference.pdb"
""",
 "C2b": """run_dir = "run_C2b"
mode = "local"
ncores = 4
molecules = ["receptor.pdb", "peptide.pdb"]
[topoaa]
autohis = true
[flexref]
ambig_fname = "ambig_from_prediction.tbl"
randremoval = false
[emref]
ambig_fname = "ambig_from_prediction.tbl"
randremoval = false
nemsteps = 200
[caprieval]
reference_fname = "reference.pdb"
"""}


SEED_RE = re.compile(r"seed\d+")


def seed_of(model_path) -> str:
    """The `seed<digits>` path component of a predicted model, or "" if absent."""
    hits = [m.group(0) for p in pathlib.Path(model_path).resolve().parts
            for m in [SEED_RE.search(p)] if m]
    return hits[-1] if hits else ""


def model_tag(target: str, model_path) -> str:
    """Work-directory name for ONE predicted model.  Must be unique per input file.

    BUG FIXED 2026-12-02 (Phase 1, C1).  The tag used to be

        f"{target}_{mp.parent.parent.parent.name}_{mp.stem}"

    and `parent^3` is `boltz_results_<target>` for EVERY seed directory, so the
    15 models of a target (3 seeds x 5 models) collapsed into only 5 tags.  The
    `shutil.rmtree(wd)` in main() then deleted the previous seed's work directory,
    so only the LAST seed survived on disk even though the output CSV recorded all
    15 runs.  Anything that later looked the structures up by directory name
    (scripts/50) silently picked the surviving seed instead of the labelled one.

    The tag now also carries the `seed<digits>` component and an 8-hex digest of
    the RESOLVED ABSOLUTE PATH, so two different input files can never share a
    tag.  The model stem is kept LAST so downstream `*<stem>` globs still work.
    """
    mp = pathlib.Path(model_path).resolve()
    sd = seed_of(mp) or "noseed"
    digest = hashlib.sha256(str(mp).encode("utf-8")).hexdigest()[:8]
    return f"{target}_{mp.parent.parent.parent.name}_{sd}_{digest}_{mp.stem}"


def assert_tags_unique(target: str, model_paths) -> list[str]:
    """Build every tag first and REFUSE to start if two inputs collide.

    This runs before the first rmtree, so a tagging regression stops the batch
    instead of overwriting results that are already on disk.
    """
    tags = [model_tag(target, m) for m in model_paths]
    dup = {}
    for m, t in zip(model_paths, tags):
        dup.setdefault(t, []).append(str(m))
    dup = {t: ps for t, ps in dup.items() if len(ps) > 1}
    if dup:
        msg = [f"FAIL: {len(dup)} work-directory tag(s) are shared by more than one "
               f"input model; running would overwrite results."]
        for t, ps in sorted(dup.items()):
            msg.append(f"  tag {t}")
            msg.extend(f"    {p}" for p in ps)
        raise SystemExit("\n".join(msg))
    return tags


def capri_last(run_dir: pathlib.Path):
    caps = sorted(run_dir.glob("*_caprieval/capri_ss.tsv"))
    if not caps:
        return None
    rows = list(csv.DictReader(open(caps[-1]), delimiter="\t"))
    return rows[0] if rows else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--models", nargs="+", required=True, help="predicted complex cif/pdb files")
    ap.add_argument("--reference", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--arms", nargs="+", default=["C1", "C2b"])
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if os.path.exists(a.out) and not a.force:
        sys.exit(f"REFUSING to overwrite {a.out}")

    # Build every work-directory tag up front: a collision must stop the batch
    # BEFORE the first rmtree, not silently overwrite the previous seed.
    tags = assert_tags_unique(a.target, a.models)

    rows = []
    for i, (m, tag) in enumerate(zip(a.models, tags), 1):
        mp = pathlib.Path(m)
        wd = pathlib.Path(a.work) / tag
        if wd.exists():
            if not a.force:
                sys.exit(f"REFUSING to delete the existing work dir {wd} "
                         f"(pass --force if you really mean to redo it)")
            shutil.rmtree(wd)
        wd.mkdir(parents=True)
        # --- H1/H2 convert + verify
        r = subprocess.run([PY_STRUCT, "-I", str(HERE / "40_boltz_to_haddock.py"),
                            "--cif", str(mp), "--out", str(wd)],
                           capture_output=True, text=True)
        conv_ok = r.returncode == 0
        maxshift = None
        for line in r.stdout.splitlines():
            if "max displacement" in line:
                try:
                    maxshift = float(line.split(":")[1].split("A")[0])
                except Exception:
                    pass
        if not conv_ok:
            rows.append(dict(target=a.target, model=mp.name, model_id=tag, seed=seed_of(mp),
                             model_path=str(mp), arm="-", status="convert_failed",
                             note=r.stdout[-200:] + r.stderr[-200:]))
            print(f"  [{i}/{len(a.models)}] {mp.name}: CONVERT FAILED", flush=True)
            continue
        shutil.copyfile(a.reference, wd / "reference.pdb")
        # --- restraints from the PREDICTION only
        r2 = subprocess.run([PY_STRUCT, "-I", str(HERE / "41_make_air_from_prediction.py"),
                             "--pred", str(mp), "--out", str(wd / "ambig_from_prediction.tbl")],
                            capture_output=True, text=True)
        air_ok = r2.returncode == 0

        for arm in a.arms:
            if arm == "C2b" and not air_ok:
                rows.append(dict(target=a.target, model=mp.name, model_id=tag, seed=seed_of(mp),
                                 model_path=str(mp), arm=arm,
                                 status="air_failed", note=r2.stderr[-200:]))
                continue
            cfg = wd / f"{arm}.cfg"
            cfg.write_text(CFG[arm])
            t0 = time.time()
            p = subprocess.run([HADDOCK, str(wd.resolve()), cfg.name],
                               capture_output=True, text=True)
            dt = round(time.time() - t0, 1)
            rd = wd / f"run_{arm}"
            cap = capri_last(rd) if rd.is_dir() else None
            rec = dict(target=a.target, model=mp.name, model_id=tag, seed=seed_of(mp),
                       model_path=str(mp), arm=arm, wall_s=dt,
                       returncode=p.returncode,
                       convert_max_shift_A=maxshift,
                       status="ok" if cap else "no_caprieval")
            if cap:
                for k in ("dockq", "irmsd", "lrmsd", "fnat", "ilrmsd", "score"):
                    rec[k] = float(cap[k]) if cap.get(k) not in (None, "", "-") else None
            else:
                rec["note"] = (p.stdout[-200:] + p.stderr[-200:]).replace("\n", " ")
            rows.append(rec)
            print(f"  [{i}/{len(a.models)}] {mp.name} {arm}: "
                  f"{'DockQ %.3f' % rec['dockq'] if cap else rec['status']}  {dt}s", flush=True)

    cols = ["target", "model", "model_id", "seed", "model_path", "arm", "status", "dockq", "irmsd", "lrmsd", "fnat",
            "ilrmsd", "score", "wall_s", "returncode", "convert_max_shift_A", "note"]
    pathlib.Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    ok = sum(1 for r in rows if r.get("status") == "ok")
    print(f"\n{ok}/{len(rows)} runs produced a score -> {a.out}")


if __name__ == "__main__":
    main()
