#!/usr/bin/env python3
"""Phase 7 - execution_status.csv: what was planned, what ran, what did not and why.

The planned matrix is written out explicitly so that a skipped cell is visible as
a row rather than as an absence.  Every 'completed' claim is checked against the
structures actually on disk, not against a log line.
"""
from __future__ import annotations
import csv, glob, pathlib
import pandas as pd

EXT = pathlib.Path("/home/nudge/Project/PP_EXT8")
PPF = pathlib.Path("/home/nudge/Project/PP_FINAL/hybrid")
RES = EXT / "results"

PLANNED = {
    "mdm2p53": dict(study="existing", arms=["A", "B", "C1", "C2b"]),
    "36ou":    dict(study="existing", arms=["A", "B", "C1", "C2b"]),
    "8kdx":    dict(study="existing", arms=["A", "B", "C1", "C2b"]),
    "1d4t":    dict(study="new", arms=["A", "B", "C0", "C1", "C2b"]),
    "1evh":    dict(study="new", arms=["A", "B", "C0", "C1", "C2b"]),
    "1pq1":    dict(study="new", arms=["A", "B", "C0", "C1", "C2b"]),
    # 1qjb has no Method A row here: it is in NOT_RUN with its reason.
    "1qjb":    dict(study="new", arms=["B", "C0", "C1", "C2b"]),
}
# Requested but not runnable, with the evidence.
NOT_RUN = [
    dict(target="1eg3", study="new", arm="ALL", status="not_run",
         expected_models=0,
         reason="PDB 1EG3 contains ONE polymer entity (DYSTROPHIN, UniProt P11532, "
                "auth residues 46-306) and 266 waters. There is no beta-dystroglycan "
                "peptide chain in the deposited coordinates, so no protein-peptide "
                "reference complex exists and DockQ cannot be computed. Evidence: "
                "_entity table has `1 polymer` + `2 water`; a single DBREF line; "
                "rcsb_entry_info.polymer_entity_count = 1. The entry released the "
                "same day from the same paper, 1EG4, has polymer_entity_count = 2. "
                "No substitution was made: the requested ID was kept and reported."),
    dict(target="1qjb", study="new", arm="B_on_gpu", status="not_run", expected_models=15,
         reason="1QJB (245 + 8 = 253 tokens) does not fit in this machine's RTX 4060 Ti "
                "8 GiB at ANY diffusion-sample count. Measured: 5 samples -> 0/5 models, "
                "3 -> 0/3, 2 -> 0/2, 1 -> 0/1, every run logging 'WARNING: ran out of "
                "memory, skipping batch' and still exiting with returncode 0. Reducing "
                "the sample count to make it fit was rejected because it would give this "
                "target a different model count from the other six. 1QJB's Method B "
                "models are therefore CPU-generated while the other six targets are GPU. "
                "That is not cosmetic: over 45 paired models the same seed on CPU scores "
                "0.044 DockQ LOWER than on GPU (42/45, sign test p = 1.1e-10), while two "
                "runs on the SAME accelerator are bit-identical (5/5). Evidence: "
                "results/13_gpu_capacity_probe.csv, results/14_accelerator_summary.csv, "
                "results/15_reproducibility_noise_floor.csv."),
    dict(target="1qjb", study="new", arm="A", status="not_run", expected_models=20,
         reason="Method A builds the peptide from sequence with RDKit "
                "MolFromSequence, which cannot produce the phosphoserine SEP at "
                "position 5. Building it as plain SER would substitute a modified "
                "residue, which the brief forbids, and would delete the phosphate "
                "that drives mode-1 14-3-3 binding. HADDOCK3's own topology DOES "
                "define SEP, so the blocker is the peptide builder, not the docking."),
]


def count_models(target, arm):
    if arm == "B":
        if target == "mdm2p53":
            return len(glob.glob(str(pathlib.Path(
                "/home/nudge/Project/elix/mdm2p53/results/work/dev/p1/boltz")
                / "msa_seed*/**/mdm2_p53_model_*.cif"), recursive=True))
        base = PPF if target in ("36ou", "8kdx") else EXT
        return len(glob.glob(str(base / f"work/boltz/{target}_seed*/**/{target}_model_*.cif"),
                             recursive=True))
    if arm in ("C1", "C2b"):
        base = PPF if target in ("mdm2p53", "36ou", "8kdx") else EXT
        return len(glob.glob(str(base / f"work/hybrid_{target}/*/run_{arm}/*_emref/emref_1.pdb*")))
    if arm == "C0":
        return len(glob.glob(str(EXT / f"work/c0_{target}/*/run_C0/*_emscoring/emscoring_1.pdb*")))
    if arm == "A":
        runs = {"mdm2p53": "/home/nudge/Project/elix/mdm2p53/results/work/dev/"
                           "p2_peptide/haddock/unbound_extended/run",
                "36ou": str(PPF / "work/methodA_36ou/run_A"),
                "8kdx": str(PPF / "work/methodA_8kdx/run_A")}.get(
            target, str(EXT / f"work/methodA_{target}/run_A"))
        return len(glob.glob(runs + "/*_emref/emref_*.pdb*"))
    return 0


rows = []
for t, spec in PLANNED.items():
    for arm in spec["arms"]:
        n = count_models(t, arm)
        exp = 15 if arm in ("B", "C0", "C1", "C2b") else 20
        if t in ("mdm2p53", "36ou", "8kdx") and arm in ("C1", "C2b"):
            note = ("the existing study ran all 15 but its work-directory tags "
                    "collided before the 2026-12-02 fix, so only the survivors are "
                    "on disk and only they can be re-scored on the unified scale")
        else:
            note = ""
        rows.append(dict(target=t, study=spec["study"], arm=arm,
                         status="completed" if n > 0 else "missing",
                         models_on_disk=n, models_expected=exp,
                         complete=(n >= exp), note=note, reason=""))
for r in NOT_RUN:
    rows.append(dict(target=r["target"], study=r["study"], arm=r["arm"],
                     status=r["status"], models_on_disk=0,
                     models_expected=r["expected_models"], complete=False,
                     note="", reason=r["reason"]))
df = pd.DataFrame(rows)
RES.mkdir(parents=True, exist_ok=True)
df.to_csv(RES / "execution_status.csv", index=False)
print(df[["target", "study", "arm", "status", "models_on_disk",
          "models_expected", "complete"]].to_string(index=False))
print(f"\nwrote {RES/'execution_status.csv'}")
