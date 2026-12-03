#!/usr/bin/env python3
"""Verify the numbers typed into the portfolio markdown against raw_results/.

Catches transcription errors in the documents themselves.  Runs its own
comparator against a deliberately wrong value first, so a silently-broken
checker cannot report PASS.
"""
from __future__ import annotations
import pathlib, sys
import numpy as np, pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent
DOCS = "".join(p.read_text() for p in sorted(R.glob("*.md")))
DOCS += "".join(p.read_text() for p in sorted((R / "pymol_scripts").glob("*.pml")))
DOCS = DOCS.replace("−", "-")          # Unicode minus -> ASCII
BAD = 0


def want(text, why, word=False):
    """word=True -> match only as a standalone number, so '69' cannot be found
    inside '0.691'.  Bare integers default to word matching."""
    global BAD
    import re as _re
    if word or _re.fullmatch(r"\d+", text):
        ok = _re.search(r"(?<![\w.])" + _re.escape(text) + r"(?![\w.])", DOCS) is not None
    else:
        ok = text in DOCS
    if not ok:
        BAD += 1
    print(f"  [{'PASS' if ok else 'MISSING'}] {why}: {text!r}")


def absent(text, why):
    global BAD
    ok = text not in DOCS
    if not ok:
        BAD += 1
    print(f"  [{'PASS' if ok else 'PRESENT!'}] {why}: {text!r}")


print("0. comparator self-test (the next line MUST say MISSING)")
_b = BAD
want("__a_string_that_cannot_be_in_any_document__", "deliberate miss")
if BAD == _b:
    sys.exit("comparator is broken: it accepted a string that is not present")
BAD = _b
print("   comparator rejects an absent string -> checker is live\n")

print("1. DockQ re-evaluation")
d = pd.read_csv(R / "raw_results/20_dockq_three_scales.csv")
ok = d[d.status == "ok"]
want(str(int((d.status == "ok").sum())), "fully scored complexes")
want(str(int(pd.to_numeric(d.official_dockq, errors="coerce").notna().sum())), "official DockQ scored")
want(str(int(pd.to_numeric(d.capri_pep_dockq, errors="coerce").notna().sum())), "capri_peptide scored")
want(str(int((d.mapping_strategy == "explicit").sum())), "explicit mapping count")
want(str(int((d.mapping_strategy == "auto").sum())), "auto mapping count")
for s, lab in [("set49", "set49"), ("postcutoff", "post-cutoff")]:
    v = pd.to_numeric(d[d.set == s].official_dockq, errors="coerce").dropna()
    want(f"{v.median():.3f}", f"{lab} official median DockQ")
    want(str(int((v >= 0.80).sum())), f"{lab} high-quality count")

print("\n2. scale agreement and class changes")
a = pd.read_csv(R / "raw_results/21_scale_agreement.csv")
for _, r in a.iterrows():
    want(f"{r.spearman:.3f}", f"Spearman {r.scale_a} vs {r.scale_b}")
c = pd.read_csv(R / "raw_results/21_capri_class_changes.csv")
for _, r in c.iterrows():
    want(str(int(r.n_class_changed)), f"class changes ({r.scale})")
    want(f"{r.pct_changed}%", f"class change pct ({r.scale})")

print("\n3. conclusions by scale")
cc = pd.read_csv(R / "raw_results/21_conclusions_by_scale.csv")
for _, r in cc.iterrows():
    want(f"{r.set49_median:.3f}", f"set49 median ({r.scale})")
    want(f"{r.postcutoff_median:.3f}", f"post-cutoff median ({r.scale})")
want(f"{float(cc[cc.scale.str.contains('capri')].mwu_p.iloc[0]):.3f}", "capri_peptide MWU p")

print("\n4. confidence")
p = pd.read_csv(R / "raw_results/22_iplddt_vs_iptm_paired.csv")
for _, r in p.iterrows():
    want(f"{r.rho_iptm:.3f}", f"rho ipTM ({r.scale})")
    want(f"{r.rho_interface_plddt:.3f}", f"rho interface pLDDT ({r.scale})")
    want(f"[{r.delta_ci95_low:+.3f}, {r.delta_ci95_high:+.3f}]".replace("+", "+"),
         f"paired CI ({r.scale})")
w = pd.read_csv(R / "raw_results/22_confidence_within_complex.csv")
g = w[w.metric.isin(["iptm", "complex_iplddt", "ptm", "interface_iptm_mean"])]
want(f"{g.gain_over_median.min():+.3f}".replace("+", "+"), "min selection gain")
want(f"{g.oracle_gap.max():.3f}", "max oracle gap")
want(f"{g.oracle_gap.min():.3f}", "min oracle gap")

print("\n5. hotspots and interactions")
h = pd.read_csv(R / "raw_results/24_hotspot_summary.csv").set_index("structure")
want(f"{float(h.loc['06_haddock3_best_score','max_dist']):.2f}", "HADDOCK Phe19 displacement")
rep = pd.read_csv(R / "raw_results/25_plip_reproduction.csv").set_index("structure")
for k, lab in [("02_crystal_4HFZ", "4HFZ ceiling recall"),
               ("03_boltz2_best_dockq", "Boltz-2 best recall"),
               ("09_extended_baseline", "extended control recall")]:
    want(f"{float(rep.loc[k,'recall']):.3f}", lab)
want(str(int(rep.loc["01_crystal_1YCR", "n_crystal"])), "crystal interaction count")
b = pd.read_csv(R / "raw_results/26_benchmark_plip_reproduction.csv").set_index("pdb_id")
for k in ["8vjp", "36ou", "24sq"]:
    want(f"{float(b.loc[k,'official_dockq']):.3f}", f"{k} official DockQ")

print("\n6. case study")
cs = pd.read_csv(R / "raw_results/23_case_study_index.csv").set_index("key")
want(f"{float(cs.loc['03_boltz2_best_dockq','dockq']):.3f}", "best Boltz-2 DockQ")
want(f"{float(cs.loc['04_boltz2_highest_confidence','dockq']):.3f}", "highest-confidence DockQ")
want(f"{float(cs.loc['03_boltz2_best_dockq','iptm']):.4f}", "best model ipTM (lowest)")
want(f"{float(cs.loc['04_boltz2_highest_confidence','iptm']):.4f}", "highest ipTM")

print("\n6b. rigid vs flexible (doc 14)")
tr = pd.read_csv(R / "raw_results/30_haddock_tracked_models.csv")
mc = pd.read_csv(R / "raw_results/31_haddock_metric_changes.csv")
bi = pd.read_csv(R / "raw_results/30_haddock_seletop_bias.csv").set_index("condition")
tx = pd.read_csv(R / "raw_results/30_haddock_stage_transitions.csv")
for c in ["unbound_extended", "bound_from_1ycr"]:
    want(str(int(bi.loc[c, "n_distinct_energy_vector"])), f"distinct energy vectors ({c})")
    want(str(int(bi.loc[c, "n_distinct_dockq_all"])), f"distinct DockQ values ({c})")
    want(f"{bi.loc[c,'selected_dockq_median']:.3f}", f"selected median DockQ ({c})")
    want(f"{bi.loc[c,'notselected_dockq_median']:.3f}", f"not-selected median DockQ ({c})")
u = mc[(mc.condition == "unbound_extended") & (mc.outcome_group == 2)].iloc[0]
for m, lab in [("dockq", "DockQ"), ("irmsd", "iRMSD"), ("lrmsd", "LRMSD"), ("fnat", "Fnat")]:
    want(f"{u[f'A1_rigid_{m}']:.3f}", f"unbound g2 A1 {lab}")
    want(f"{u[f'A2_flexref_{m}']:.3f}", f"unbound g2 A2 {lab}")
for _, r in tx.iterrows():
    want(f"{r.median_delta_dockq:+.4f}".replace("+", "+"), f"median delta ({r.condition}, {r.transition})")
al = pd.read_csv(R / "raw_results/31_haddock_alignment.csv")
rigid = al[al.structure.str.contains("A1_rigid")]
want(f"{float(rigid.rmsd.min()):.3f}", "rigid-stage receptor RMSD")

print("\n7. claims that must NOT reappear")
absent("계면 pLDDT가 모든 칸에서 ipTM보다 낫다**", "withdrawn claim as a live statement")
absent("점수-DockQ Spearman −0.9213 |", "uncorrected sign in a table cell")
absent("score가 −31.8에서 −113.4로 좋아졌다고 본다", "cross-stage score comparison as a live claim")

print("\n8. files referenced by the docs exist")
import re
for m in sorted(set(re.findall(r"`(raw_results/[A-Za-z0-9_./]+\.csv)`", DOCS))):
    f = R / m
    if not f.exists():
        BAD += 1
        print(f"  [MISSING FILE] {m}")
for m in sorted(set(re.findall(r"`(pymol_scripts/[A-Za-z0-9_.]+\.pml)`", DOCS))):
    if not (R / m).exists():
        BAD += 1
        print(f"  [MISSING FILE] {m}")
for m in sorted(set(re.findall(r"`(logs/[A-Za-z0-9_.]+\.log)`", DOCS))):
    if not (R / m).exists():
        BAD += 1
        print(f"  [MISSING FILE] {m}")
print("  [PASS] all referenced raw_results / pymol_scripts / logs paths exist"
      if BAD == 0 else f"  {BAD} missing")

print(f"\nDOC CHECK FAILURES: {BAD}")
sys.exit(1 if BAD else 0)
