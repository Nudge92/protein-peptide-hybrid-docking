#!/usr/bin/env python3
"""Long-format graph source CSVs (English column names) for the deck author."""
from __future__ import annotations
import csv, json, pathlib
import numpy as np, pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent
G = R / "raw_results/graph_data"
G.mkdir(parents=True, exist_ok=True)
written = []


def put(name, df, chart, note):
    df.to_csv(G / name, index=False)
    written.append(dict(file=name, rows=len(df), suggested_chart=chart, note=note))
    print(f"  {name:40s} {len(df):5d} rows")


def capri(x):
    if x is None or not np.isfinite(x):
        return "unscored"
    return ("high" if x >= 0.80 else "medium" if x >= 0.49
            else "acceptable" if x >= 0.23 else "incorrect")


TARGETS = pd.DataFrame([
 dict(target="mdm2p53", pdb_id="1YCR", receptor="MDM2 N-terminal domain",
      peptide="p53 TAD", binding_mode="alpha helix", resolution_A=2.60,
      release_date="1997-11-19", receptor_len=109, peptide_len=15, total_residues=124,
      after_training_cutoff=False, hetero_atoms="none", receptor_state="holo"),
 dict(target="36ou", pdb_id="36OU", receptor="PSD-95 PDZ3 (DLG4)",
      peptide="CRIPT", binding_mode="extended / beta-strand addition", resolution_A=1.35,
      release_date="2026-11-04", receptor_len=119, peptide_len=9, total_residues=128,
      after_training_cutoff=True, hetero_atoms="none", receptor_state="holo"),
 dict(target="8kdx", pdb_id="8KDX", receptor="Fyn SH3 domain",
      peptide="tau 212-226", binding_mode="polyproline II", resolution_A=1.01,
      release_date="2024-02-28", receptor_len=61, peptide_len=15, total_residues=76,
      after_training_cutoff=True, hetero_atoms="none", receptor_state="holo")])
put("g01_target_selection.csv", TARGETS, "table / bar of total_residues",
    "after_training_cutoff=False means the structure predates the Boltz-2 cutoff")

A = pd.read_csv(R / "raw_results/48_methodA_all_models.csv") if (R / "raw_results/48_methodA_all_models.csv").exists() else pd.DataFrame()
B = pd.read_csv(R / "raw_results/48_methodB_all_models.csv")
C = pd.read_csv(R / "raw_results/48_methodC_all_models.csv")

long = []
if not A.empty:
    for _, r in A.iterrows():
        long.append(dict(target=r.target, method="A_physics_haddock3", stage=r.stage,
                         model_id=r.model, seed="", information_given="binding site GIVEN",
                         dockq=r.dockq, irmsd=r.irmsd, lrmsd=r.lrmsd, fnat=r.fnat,
                         haddock_score=r.score))
for _, r in B.iterrows():
    long.append(dict(target=r.target, method="B_ml_cofolding_boltz2", stage="prediction",
                     model_id=r.model, seed=r.get("seed", ""),
                     information_given="sequences only",
                     dockq=r.dockq, irmsd=r.irmsd, lrmsd=r.lrmsd, fnat=r.fnat,
                     haddock_score=None, iptm=r.get("iptm"),
                     interface_plddt=r.get("complex_iplddt")))
for _, r in C.iterrows():
    long.append(dict(target=r.target, method=f"C_hybrid_{r.arm}", stage=r.arm,
                     model_id=r.get("model_id", r.model), seed="",
                     information_given="inherits Boltz-2 pose; restraints from the prediction"
                     if r.arm == "C2b" else "inherits Boltz-2 pose; no restraints",
                     dockq=r.dockq, irmsd=r.irmsd, lrmsd=r.lrmsd, fnat=r.fnat,
                     haddock_score=r.score))
L = pd.DataFrame(long)
L["capri"] = L.dockq.map(capri)
put("g02_method_comparison_dockq.csv", L[["target","method","stage","model_id","seed",
    "information_given","dockq","capri"]],
    "grouped box plot, x = method, facet = target",
    "NEVER pool methods without showing information_given")
put("g03_method_comparison_irmsd.csv", L[["target","method","stage","model_id",
    "irmsd","lrmsd","fnat"]],
    "box plots of iRMSD / LRMSD / Fnat",
    "iRMSD and LRMSD are lower-is-better; Fnat is higher-is-better")
if not A.empty:
    put("g04_rigid_vs_flexible.csv", A, "slope chart by stage",
        "HADDOCK score weights differ per stage - do not pool stages on one score axis")
put("g05_boltz_vs_hybrid.csv", L[L.method.str.startswith(("B_", "C_"))],
    "grouped box, x = method", "same models flow B -> C1 / C2b")
if (R / "raw_results/48_paired_hybrid_per_model.csv").exists():
    put("g06_paired_before_after.csv",
        pd.read_csv(R / "raw_results/48_paired_hybrid_per_model.csv"),
        "dumbbell plot, one row per model", "paired on absolute file path")
put("g07_haddock_score_vs_dockq.csv",
    L.dropna(subset=["haddock_score"])[["target","method","stage","model_id","haddock_score","dockq"]],
    "scatter, facet by stage", "lower score = better; weights differ per stage")
if "iptm" in L.columns:
    put("g08_confidence_vs_dockq.csv",
        L[L.method.str.startswith("B_")][["target","model_id","seed","iptm",
                                          "interface_plddt","dockq","capri"]],
        "scatter, colour by target", "WITHIN-target ranking is the question here, not between")
put("g09_native_contact_recovery.csv", L[["target","method","stage","model_id","fnat"]],
    "box plot of Fnat", "fraction of native contacts recovered")

rt = []
bo = pd.read_csv(R / "raw_results/42_boltz_runs.csv")
for _, r in bo.iterrows():
    rt.append(dict(target=r.target, method="B_ml_cofolding_boltz2", unit="per seed run (5 models)",
                   wall_s=r.wall_s, resource="GPU", peak_vram_mib=r.peak_vram_mib))
for _, r in C.iterrows():
    rt.append(dict(target=r.target, method=f"C_hybrid_{r.arm}", unit="per model",
                   wall_s=r.wall_s, resource="CPU 4 cores", peak_vram_mib=None))
put("g10_runtime.csv", pd.DataFrame(rt), "bar of median wall_s by method", "measured, not estimated")
put("g11_gpu_memory.csv", bo[["target","seed","wall_s","peak_vram_mib","n_models","oom"]],
    "bar of peak_vram_mib with an 8188 MiB ceiling line",
    "measured by polling nvidia-smi; includes the CUDA context, so it is NOT the same "
    "quantity as a framework-reported figure")

summ = (L.groupby(["target", "method"])
        .agg(n_models=("dockq", "size"), dockq_median=("dockq", "median"),
             dockq_best=("dockq", "max"), fnat_median=("fnat", "median"))
        .round(4).reset_index())
put("g12_target_specific.csv", summ, "heatmap target x method of dockq_median",
    "dockq_best is an ORACLE value - show dockq_median or the top-ranked value beside it")

pd.DataFrame(written).to_csv(G / "README_graph_data.csv", index=False)
print(f"\n{len(written)} graph files -> {G}")
