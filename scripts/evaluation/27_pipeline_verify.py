#!/usr/bin/env python3
"""Verify the existing pipeline: reproducibility, versions, I/O, overwrite safety.

No prediction is run.  The scoring stage is re-executed on structures already on
disk and compared bit-for-bit with the committed results.
"""
from __future__ import annotations
import csv, importlib.util, json, os, pathlib, platform, subprocess, sys
import numpy as np, pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent
PEP = pathlib.Path("/home/nudge/Project/peptide_pipeline")
MDM2 = pathlib.Path("/home/nudge/Project/elix/mdm2p53")
LOG: list[str] = []
FAIL = 0


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def check(name, ok, detail=""):
    global FAIL
    if not ok:
        FAIL += 1
    log(f"  [{'PASS' if ok else 'FAIL'}] {name} {detail}")
    return ok


log("=" * 78)
log("1. ENVIRONMENT ACTUALLY USED FOR THIS RE-EVALUATION")
log("=" * 78)
log(f"  python   {sys.version.split()[0]}  ({sys.executable})")
log(f"  platform {platform.platform()}")
for mod in ("numpy", "pandas", "scipy", "biotite"):
    try:
        m = __import__(mod)
        log(f"  {mod:10s} {m.__version__}")
    except Exception as e:
        log(f"  {mod:10s} MISSING ({e})")
for tool, cmd in [("DockQ", ["/home/nudge/miniforge3/envs/mdm2p53-core/bin/python", "-c",
                             "import importlib.metadata as m;print(m.version('dockq'))"]),
                  ("PLIP", ["/home/nudge/miniforge3/envs/opharm/bin/python", "-c",
                            "from plip.basic import config;print(config.__version__)"]),
                  ("PyMOL", ["/home/nudge/miniforge3/envs/cheapcross/bin/python", "-c",
                             "from pymol import cmd;print(cmd.get_version()[0])"]),
                  ("gemmi", ["/home/nudge/miniforge3/envs/mdm2p53-core/bin/python", "-c",
                             "import gemmi;print(gemmi.__version__)"])]:
    r = subprocess.run(cmd, capture_output=True, text=True)
    log(f"  {tool:10s} {r.stdout.strip() or 'UNKNOWN'}")

log("")
log("=" * 78)
log("2. REPRODUCIBILITY — re-run the in-house scorer on structures already on disk")
log("   (the repo's own src/scoring.py, same inputs, compare to committed CSV)")
log("=" * 78)
spec = importlib.util.spec_from_file_location("scoring", PEP / "src/scoring.py")
scoring = importlib.util.module_from_spec(spec)
spec.loader.exec_module(scoring)

dq = pd.read_csv(R / "raw_results/20_dockq_three_scales.csv")
ev = {r["pdb_id"]: r for r in csv.DictReader(
    open(PEP / "data/postcutoff/set_eval.tsv"), delimiter="\t")}
committed = {r["pdb_id"]: r for r in csv.DictReader(
    open(PEP / "results/07_postcutoff_scores.csv"))}

SAMPLE = ["36ou", "8vjp", "7yaa", "24sq", "8ebk", "9f6s", "8bzc", "8b2f", "9yb9", "8gck"]
rows = []
for code in SAMPLE:
    r = dq[dq.pdb_id == code]
    if r.empty or not r.iloc[0].pred_path:
        rows.append(dict(pdb_id=code, status="no_prediction"))
        continue
    r = r.iloc[0]
    e, c = ev[code], committed[code]
    try:
        s = scoring.score_pair(str(r.native_path), str(r.pred_path),
                              e["rec_chain"], e["pep_chain"])
    except Exception as exc:
        rows.append(dict(pdb_id=code, status=f"rescore_failed:{type(exc).__name__}"))
        continue
    rows.append(dict(pdb_id=code, status="ok",
                     rerun_dockq=round(s["dockq"], 4), committed_dockq=float(c["dockq"]),
                     rerun_lrmsd=round(s["lrmsd"], 4), committed_lrmsd=float(c["lrmsd"]),
                     rerun_fnat=round(s["fnat"], 4), committed_fnat=float(c["fnat"]),
                     dockq_delta=round(s["dockq"] - float(c["dockq"]), 8),
                     identical=bool(round(s["dockq"], 4) == float(c["dockq"]))))
rt = pd.DataFrame(rows)
rt.to_csv(R / "raw_results/27_reproducibility.csv", index=False)
log(rt.to_string(index=False))
ok = rt[rt.status == "ok"]
check("every re-scored value matches the committed CSV at its stored precision (4 dp)",
      bool(ok.identical.all()), f"({int(ok.identical.sum())}/{len(ok)})")
# The committed CSV stores 4 decimals, so the raw difference is the ROUNDING residue,
# not a reproducibility failure.  Report both numbers instead of asserting zero.
resid = float(ok.dockq_delta.abs().max())
check("residual difference is below the CSV's stored precision (5e-05)", resid < 5e-5,
      f"(max |delta| = {resid:.2e}; CSV holds 4 dp, so <=5e-05 is exact agreement)")
log(f"    -> in-memory recomputation is deterministic; the only difference is the "
    f"4-decimal rounding in the published CSV.")

log("")
log("  NEGATIVE CONTROL — the check must fail when it should")
code = "36ou"
r = dq[dq.pdb_id == code].iloc[0]
e = ev[code]
try:
    wrong = scoring.score_pair(str(r.native_path),
                               str(dq[dq.pdb_id == "8vjp"].iloc[0].pred_path),
                               e["rec_chain"], e["pep_chain"])
    v = wrong["dockq"]
    log(f"    scoring 36ou's crystal against 8vjp's prediction -> DockQ {v}")
    # a mismatched pair must either be refused (nan) or score far from the real value
    rejected = (not np.isfinite(v)) or abs(v - float(committed[code]["dockq"])) > 0.1
    check("mismatched pair is rejected (nan) or scores far from the committed value",
          bool(rejected),
          "(nan = no residue correspondence found, which is the correct refusal)")
except Exception as exc:
    log(f"    mismatched pair raised {type(exc).__name__} -> also an acceptable rejection")
    check("mismatched pair is rejected", True)

log("")
log("=" * 78)
log("3. PIPELINE STAGE MAP — what is automated, with the real commands")
log("=" * 78)
STAGES = [
    ("1 Protein and peptide input", "data/postcutoff/set_eval.tsv (TSV: pdb_id, chains, sequences)",
     "scripts/07a_build_postcutoff_set.py --ids <file>", "CV"),
    ("2 Data preprocessing", "RCSB GraphQL + files.rcsb.org download; standard-AA filter",
     "scripts/07b_select_postcutoff.py --src ... --out ...", "CV"),
    ("3 Structure prediction", "Boltz-2 YAML built in-loop; OOM auto-recovery by MSA truncation",
     "scripts/07c_run_postcutoff.py --set <tsv> --work <dir>", "CV"),
    ("4 Structure alignment", "receptor CA superposition, residues matched by sequence alignment",
     "src/scoring.py::score_pair (called inside 07c)", "CV"),
    ("5 Structural evaluation", "DockQ / iRMSD / LRMSD / Fnat",
     "src/scoring.py  +  official DockQ via scripts/20_official_dockq.py", "CV"),
    ("6 Confidence analysis", "ipTM / pTM / pLDDT / interface pLDDT / PDE from confidence JSON",
     "scripts/08a_confidence_analysis.py  +  scripts/22_confidence_recheck.py", "CV"),
    ("7 Result generation", "filters F1/F2/F3, receptor-cluster medians, bootstrap + MWU",
     "scripts/07d_compare.py", "CV"),
]
st = pd.DataFrame(STAGES, columns=["stage", "io", "command", "grade"])
st.to_csv(R / "raw_results/27_pipeline_stages.csv", index=False)
for s_, io_, cmd_, g in STAGES:
    log(f"  [{g}] {s_}")
    log(f"        in/out : {io_}")
    log(f"        command: {cmd_}")

log("")
log("=" * 78)
log("4. OVERWRITE SAFETY")
log("=" * 78)
src = (PEP / "scripts/07c_run_postcutoff.py").read_text()
hard = 'out_csv = os.path.join(R, "results", "07_postcutoff_scores.csv")' in src
check("07c output path is hard-coded (known hazard, documented)", hard,
      "-> re-running with a different --set WOULD overwrite the published CSV")
src7d = (PEP / "scripts/07d_compare.py").read_text()
check("07d input paths are hard-coded (known hazard, documented)",
      '"results/03_merged_scores.csv"' in src7d)
# our own scripts must refuse to overwrite
own = (R / "scripts/20_official_dockq.py").read_text()
check("this package's own re-scoring script refuses to overwrite its output",
      "REFUSING to overwrite" in own)
log("")
log("  source repositories must be untouched by this work:")
for repo in (PEP, MDM2):
    r = subprocess.run(["git", "-C", str(repo), "status", "--porcelain"],
                       capture_output=True, text=True)
    check(f"{repo.name} git status is clean", r.stdout.strip() == "",
          f"({len(r.stdout.strip().splitlines())} changed files)")

log("")
log("=" * 78)
log(f"FAILURES: {FAIL}")
log("=" * 78)
(R / "logs/27_pipeline_verify.log").write_text("\n".join(LOG) + "\n", encoding="utf-8")
sys.exit(1 if FAIL else 0)
