#!/usr/bin/env python3
"""Verify numbers typed into the markdown against raw_results/. Self-tests first."""
from __future__ import annotations
import pathlib, re, sys
import numpy as np, pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent
DOCS = "".join(p.read_text() for p in sorted(R.glob("*.md")))
DOCS += "".join(p.read_text() for p in sorted((R / "pymol_scripts").glob("*.pml")))
DOCS = DOCS.replace("−", "-")
BAD = 0


def want(text, why):
    global BAD
    if re.fullmatch(r"\d+", text):
        ok = re.search(r"(?<![\w.])" + re.escape(text) + r"(?![\w.])", DOCS) is not None
    else:
        ok = text in DOCS
    if not ok:
        BAD += 1
    print(f"  [{'PASS' if ok else 'MISSING'}] {why}: {text!r}")


print("0. comparator self-test (must say MISSING)")
_b = BAD
want("__string_that_cannot_exist__", "deliberate miss")
if BAD == _b:
    sys.exit("comparator broken")
BAD = _b
print("   checker is live\n")

print("1. headline")
h = pd.read_csv(R / "raw_results/48_headline_comparison.csv")
for _, r in h.iterrows():
    want(f"{r.top_ranked_dockq:.3f}", f"top-ranked {r.target} {r.method}")
print("\n2. paired change")
p = pd.read_csv(R / "raw_results/48_paired_hybrid_change.csv")
for _, r in p.iterrows():
    want(f"{r.median_delta:+.3f}".replace("+", "+"), f"delta {r.target} {r.arm}")
    want(str(int(r.n_worsened)), f"n_worsened {r.target} {r.arm}")
print("\n3. selector quality")
s = pd.read_csv(R / "raw_results/48_selector_quality.csv")
for _, r in s.iterrows():
    want(str(int(r.rank_of_best)), f"rank_of_best {r.target} {r.method}")
want(f"{float(s[(s.target=='8kdx')&(s.method=='B_boltz2')].loss_vs_best.iloc[0]):.3f}",
     "8kdx ipTM selection loss")
print("\n4. runtime and memory")
b = pd.read_csv(R / "raw_results/42_boltz_runs.csv")
want(str(int(b.peak_vram_mib.max())), "max peak VRAM")
want(str(int(b.wall_s.sum())), "total GPU seconds")
want(str(int(b.n_models.sum())), "total models predicted")
print("\n5. interactions")
i = pd.read_csv(R / "raw_results/52_interaction_recovery.csv")
# arm == "reference" 행은 결정구조의 상호작용 수만 기록하고 recall 이 없다
# (2026-12-02, Phase 1 C3 에서 입력 sha256 추적용으로 추가한 행).
i = i[(i.status == "ok") & i.recall.notna()]
for _, r in i.iterrows():
    want(f"{r.recall:.3f}", f"interaction recall {r.target} {r.arm}")
print("\n6. Method A stages")
a = pd.read_csv(R / "raw_results/49_methodA_stages.csv")
for _, r in a[a.stage.str.startswith("A1")].iterrows():
    want(str(int(r.n_distinct_dockq)), f"distinct DockQ {r.target} rigidbody")
print("\n7. files referenced by the docs exist")
for m in sorted(set(re.findall(r"`(raw_results/[A-Za-z0-9_./]+\.csv)`", DOCS))):
    if not (R / m).exists():
        BAD += 1
        print(f"  [MISSING FILE] {m}")
for m in sorted(set(re.findall(r"`(pymol_scripts/[A-Za-z0-9_.{},]+\.pml)`", DOCS))):
    if "{" in m:
        continue
    if not (R / m).exists():
        BAD += 1
        print(f"  [MISSING FILE] {m}")
print("  (checked)")
print(f"\nDOC CHECK FAILURES: {BAD}")
sys.exit(1 if BAD else 0)
