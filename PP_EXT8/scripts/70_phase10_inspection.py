#!/usr/bin/env python
"""Phase 10 - final inspection, run as checks rather than read as prose.

Nine items from the spec. Each prints PASS/FAIL and the evidence; the script exits
non-zero if anything fails, so "I looked at it and it seemed fine" cannot happen.

The headline check is the important one: the same seven-row table is written by hand
into three documents, and a hand-typed table is exactly where a number drifts away
from the CSV it came from.
"""
from __future__ import annotations
import csv, hashlib, pathlib, re, subprocess, sys
import pandas as pd

EXT = pathlib.Path(__file__).resolve().parent.parent
RES, DOCS, FIG = EXT / "results", EXT / "docs", EXT / "figures"
# Never published. work/ is 100+ GiB of HADDOCK scratch; external/ is a third-party
# CNS 1.3 source tree, which is distributed only through its own registration and is
# not ours to redistribute (see item 6).
NOT_SHIPPED = ("work/", "external/", "logs/")
fails: list[str] = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    if not ok:
        fails.append(f"{name}: {detail}")
    return ok


# --------------------------------------------------------------- 1. numbers
ALIAS = {"MDM2–p53": "mdm2p53", "MDM2-p53": "mdm2p53", "36OU": "36ou",
         "8KDX": "8kdx", "1D4T": "1d4t", "1EVH": "1evh", "1PQ1": "1pq1",
         "1QJB": "1qjb"}
ARMS = ["A", "B", "C0", "C1", "C2b"]


def cells(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def num(c):
    c = c.replace("*", "").strip()
    if c in ("—", "-", "", "미실행", "not run", "not_run"):
        return None
    m = re.fullmatch(r"-?\d+\.\d+", c)
    return float(m.group()) if m else "SKIP"


def headline_rows(path):
    """Yield (target, {arm: value}) for table rows that carry all five arms."""
    for line in path.read_text().splitlines():
        if not line.startswith("|"):
            continue
        cs = cells(line)
        hit = [a for a in ALIAS if a in cs]
        if not hit:
            continue
        i = cs.index(hit[0])
        vals = [num(c) for c in cs[i + 1:i + 1 + 5]]
        if len(vals) != 5 or any(v == "SKIP" for v in vals):
            continue
        yield path.name, ALIAS[hit[0]], dict(zip(ARMS, vals))


print("1. numeric consistency: hand-written headline tables vs all_model_metrics.csv")
H = pd.read_csv(RES / "headline_comparison.csv")
truth = {(r.target, r.arm): round(float(r.top_ranked_dockq), 3)
         for r in H.itertuples()}
n_rows = n_cells = 0
for doc in sorted(DOCS.glob("*.md")):
    for fname, t, got in headline_rows(doc):
        n_rows += 1
        for arm, v in got.items():
            want = truth.get((t, arm))
            n_cells += 1
            if v is None and want is None:
                continue
            if v is None or want is None or abs(v - want) > 5e-4:
                check(f"{fname} {t}/{arm}", False, f"doc {v} vs CSV {want}")
check(f"headline cells match the CSV", not fails,
      f"{n_cells} cells across {n_rows} rows in the docs")

# 1b. the two C1-B medians are DIFFERENT quantities, and prose once confused them:
#     the median over the five targets where Boltz-2 already worked is NOT the median
#     over all seven (the two rescues drag the latter up).  Both are re-derived here and
#     every sentence that names a scope must quote that scope's own number.  The regexes
#     pin the exact wording on purpose: rephrase the claim and this check fails, which is
#     the point - the number has to be re-checked when the sentence changes.
T = H.pivot(index="target", columns="arm", values="top_ranked_dockq")
dCB = (T["C1"] - T["B"]).dropna()
MED = {"five":  round(float(dCB[T["B"] >= 0.83].median()), 3),
       "seven": round(float(dCB.median()), 3)}
SITES = [
    ("README.md",                      "five",  r"median over those five targets \u2212([0-9]+\.[0-9]+)"),
    ("README.md",                      "seven", r"median over all seven targets \u2212([0-9]+\.[0-9]+)"),
    ("docs/README_CORE_RESULTS_EN.md", "five",  r"median over those five targets \u2212([0-9]+\.[0-9]+)"),
    ("docs/README_CORE_RESULTS_EN.md", "seven", r"median over all seven targets \u2212([0-9]+\.[0-9]+)"),
    ("docs/08_PORTFOLIO_UPDATE.md",    "five",  r"median over\s+those five targets \u2212([0-9]+\.[0-9]+)"),
    ("docs/00_EXECUTIVE_SUMMARY.md",   "five",  r"중앙값 그 5개 −([0-9]+\.[0-9]+)"),
    ("docs/00_EXECUTIVE_SUMMARY.md",   "seven", r"중앙값 7표적 전체 −([0-9]+\.[0-9]+)"),
]
for rel, scope, rx in SITES:
    body = (EXT / rel).read_text()
    m = re.findall(rx, body)
    if len(m) != 1:
        check(f"{rel}: the {scope}-target median sentence", False,
              f"wording not found exactly once ({len(m)} matches) - re-check the number")
        continue
    got = -float(m[0])
    check(f"{rel}: median over {scope} targets", abs(got - MED[scope]) < 5e-4,
          f"prose {got:+.3f} vs CSV {MED[scope]:+.3f}")
check("the two C1-B medians are kept apart",
      MED["five"] != MED["seven"],
      f"five={MED['five']:+.3f}  seven={MED['seven']:+.3f}  "
      f"(same value would make this check vacuous)")

# 1c. "C0 moves no atoms" is true for 45 of the 60 models, not all 60: 1QJB carries a
#     phosphoserine and topoaa rebuilds it.  Prose that drops the scope turns a measured
#     limitation into a claim, so re-derive the count and the 1QJB range and pin both.
FID = pd.read_csv(RES / "24_c0_coordinate_fidelity.csv")
zero = int((FID.topoaa_internal_rmsd < 1e-6).sum())
qr = FID[FID.target == "1qjb"].topoaa_internal_rmsd
C0F = {"zero": zero, "total": len(FID),
       "lo": round(float(qr.min()), 2), "hi": round(float(qr.max()), 2)}
check("C0 fidelity: models with a 0.0000 A topology step",
      zero == 45 and len(FID) == 60, f"{zero} of {len(FID)}")
for rel, rx, keys in [
    ("README.md", r"0\.0000 \u00c5 on (\d+) of (\d+) models", ("zero", "total")),
    ("README.md", r"topology rebuild \(([0-9]+\.[0-9]+)\u2013([0-9]+\.[0-9]+) \u00c5\)", ("lo", "hi")),
]:
    m = re.findall(rx, (EXT / rel).read_text())
    if len(m) != 1:
        check(f"{rel}: the C0 fidelity sentence", False,
              f"wording not found exactly once ({len(m)} matches)")
        continue
    got = tuple(float(x) for x in (m[0] if isinstance(m[0], tuple) else (m[0],)))
    want = tuple(float(C0F[k]) for k in keys)
    check(f"{rel}: C0 fidelity {'/'.join(keys)}",
          all(abs(a - b) < 5e-3 for a, b in zip(got, want)), f"prose {got} vs CSV {want}")
for rel, needle in [
    ("docs/00_EXECUTIVE_SUMMARY.md", f"0.{int(C0F['lo']*100):02d}~0.{int(C0F['hi']*100):02d}"),
    ("docs/07_VALIDATION_AND_LIMITATIONS.md", f"0.{int(C0F['lo']*100):02d}\u20130.{int(C0F['hi']*100):02d}"),
]:
    body = (EXT / rel).read_text()
    check(f"{rel}: 1QJB topology range", needle in body,
          f"expected {needle!r} from the CSV")

# --------------------------------------------------------------- 2. structures
print("\n2. structure file integrity")
pk = pd.read_csv(FIG / "data" / "structure_image_picks.csv")
missing = [p for p in pk.shipped_as if not pathlib.Path(p).exists()]
check("every shipped structure exists", not missing, f"{len(pk)} files, {len(missing)} missing")
bad = []
for p in pk.shipped_as:
    f = pathlib.Path(p)
    if not f.exists():
        continue
    txt = f.read_text(errors="replace")
    n = sum(1 for l in txt.splitlines() if l.startswith(("ATOM", "HETATM")))
    if n < 50:
        bad.append((f.name, n))
check("every shipped structure has atoms", not bad, f"worst: {bad[:3] if bad else 'none'}")

# --------------------------------------------------------------- 3. figures
print("\n3. figures agree with their source data")
figs = sorted(FIG.glob("fig*.png"))
check("8 figures present", len(figs) == 8, f"{[f.name for f in figs]}")
need = {f.name.split("_")[0] for f in figs}
have = {f.name.split("_")[0] for f in (FIG / "data").glob("fig*.csv")}
check("every figure has source data", need <= have, f"missing: {sorted(need - have)}")
st = sorted((FIG / "structures").glob("*_crystal_vs_ai_vs_hybrid.png"))
check("7 structure images present", len(st) == 7, f"{len(st)} found")
r = subprocess.run([sys.executable, str(EXT / "scripts" / "50_figures.py"), "--self-test"],
                   capture_output=True, text=True, cwd=EXT)
check("figure checker fails on planted error (negative control)",
      r.returncode == 0 and "SELF-TEST PASSED" in r.stdout,
      r.stdout.strip().splitlines()[-1] if r.stdout else r.stderr[-200:])

# --------------------------------------------------------------- 4. code/config
print("\n4. run code and configs")
for p in ("scripts/30_unified_dockq.py", "scripts/40_analyse.py",
          "scripts/43_pairwise_tests.py", "scripts/50_figures.py",
          "configs/haddock3/hybrid_C0_rescoring.cfg"):
    check(p, (EXT / p).exists())
cfgs = sorted((EXT / "configs" / "boltz2").glob("*.yaml"))
check("a Boltz-2 config per new target", len(cfgs) == 4, f"{[c.name for c in cfgs]}")

# --------------------------------------------------------------- 5. originals
print("\n5. existing study preserved")
sh = EXT / "scripts" / "60_verify_originals.sh"
r = subprocess.run(["bash", str(sh)], capture_output=True, text=True, cwd=EXT)
tail = (r.stdout + r.stderr).strip().splitlines()
check("60_verify_originals.sh", r.returncode == 0,
      tail[-1] if tail else "(no output)")

# --------------------------------------------------------------- 6. licences
print("\n6. external data provenance")
man = pd.read_csv(RES / "target_manifest.csv")
check("every new target records a PDB id and release date",
      man.pdb_id.notna().all() and man.release_date.notna().all(),
      f"{list(man.pdb_id)}")

# --------------------------------------------------------------- 7. secrets
print("\n7. personal and authentication information")
PATTERNS = [
    ("email", re.compile(r"[\w.+-]+@[\w-]+\.[\w.]+")),
    ("AWS key", re.compile(r"AKIA[0-9A-Z]{16}")),
    ("GitHub token", re.compile(r"gh[pousr]_[A-Za-z0-9]{36}")),
    ("private key", re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----")),
    ("bearer/api token", re.compile(r"(?i)(api[_-]?key|secret|password|token)\s*[:=]\s*['\"][^'\"]{12,}")),
]
scan = [p for p in EXT.rglob("*")
        if p.is_file() and p.suffix in {".py", ".md", ".sh", ".cfg", ".yaml", ".yml", ".csv", ".json"}
        and not str(p.relative_to(EXT)).startswith(NOT_SHIPPED)]
hits = []
for p in scan:
    try:
        txt = p.read_text(errors="ignore")
    except Exception:
        continue
    for label, rx in PATTERNS:
        for m in rx.finditer(txt):
            hits.append((p.relative_to(EXT), label, m.group()[:60]))
check("no secrets in shippable files", not hits,
      f"scanned {len(scan)} files; hits: {hits[:5]}")
# positive control: the scanner must fire on a planted secret
probe = EXT / "results" / "_secret_probe.tmp"
# assembled at run time so this source file contains no string its own patterns match
probe.write_text("AK" + "IA" + "IOSFODNN7EXAMPLE" + "\n"
                 + "api_key" + " = " + "'" + "abcdefghijklmnop" + "'" + "\n")
fired = [lab for lab, rx in PATTERNS if rx.search(probe.read_text())]
probe.unlink()
check("secret scanner fires on a planted secret (positive control)",
      {"AWS key", "bearer/api token"} <= set(fired), f"fired on {fired}")

# Local absolute paths carry the account name. This is REPORTED, not failed: the
# existing public repo already contains /home/nudge in 28 files, and the paths are
# what makes "which file produced this row" checkable. Scrubbing half of it would
# lose the provenance without gaining privacy. The decision is the owner's.
home = [p.relative_to(EXT) for p in scan
        if "/home/nudge" in p.read_text(errors="ignore")]
print(f"  [INFO] /home/nudge appears in {len(home)} of {len(scan)} shippable files "
      f"(exposes the local account name; the existing public repo already does this)")
for f in sorted(home)[:6]:
    print(f"         {f}")

# --------------------------------------------------------------- 8. large files
print("\n8. large files")
shippable = [p for p in EXT.rglob("*")
             if p.is_file() and not str(p.relative_to(EXT)).startswith(NOT_SHIPPED)]
big = sorted(((p.stat().st_size, p.relative_to(EXT)) for p in shippable
              if p.stat().st_size > 10 * 1024 ** 2), reverse=True)
check("nothing over 10 MiB in the shippable tree", not big,
      f"{[(str(f), f'{s/1024**2:.1f} MiB') for s, f in big[:5]]}")
ship = sum(p.stat().st_size for p in shippable)
check("shippable tree under 200 MiB", ship < 200 * 1024 ** 2,
      f"{ship/1024**2:.1f} MiB in {len(shippable)} files")
for d in NOT_SHIPPED:
    tot = sum(p.stat().st_size for p in (EXT / d.rstrip("/")).rglob("*") if p.is_file()) \
        if (EXT / d.rstrip("/")).exists() else 0
    print(f"       excluded {d:<12} {tot/1024**3:.2f} GiB")

# --------------------------------------------------------------- 9. reports
print("\n9. reports")
want = ["00_EXECUTIVE_SUMMARY", "01_TARGET_CURATION", "02_EXPERIMENTAL_DESIGN",
        "03_EXECUTION_REPORT", "04_METHOD_COMPARISON", "05_RESCORING_ANALYSIS",
        "06_REFINEMENT_ANALYSIS", "07_VALIDATION_AND_LIMITATIONS",
        "08_PORTFOLIO_UPDATE"]
for w in want:
    check(f"docs/{w}.md", (DOCS / f"{w}.md").exists())
check("docs/README_CORE_RESULTS_EN.md (English core results)",
      (DOCS / "README_CORE_RESULTS_EN.md").exists())
spec10 = ["target_manifest", "execution_status", "all_model_metrics",
          "headline_comparison", "refinement_comparison", "rescoring_comparison",
          "ranking_comparison", "confidence_correlation", "runtime_memory",
          "failed_cases"]
missing = [c for c in spec10 if not (RES / f"{c}.csv").exists()]
check("the 10 result CSVs the spec names", not missing, f"missing: {missing}")

print("\n" + "=" * 68)
if fails:
    print(f"PHASE 10: {len(fails)} FAILED")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("PHASE 10: all checks passed")
