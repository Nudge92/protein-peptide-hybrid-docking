# Execution limits and how to configure paths

## Why the paths were not rewritten

The analysis scripts in this repository are published **exactly as they ran**, absolute
paths and all.

That was deliberate. These scripts are the record of what produced the numbers in
`results/`. Rewriting their paths without being able to re-run the pipeline — Boltz-2
needs a GPU, HADDOCK3 needs a separately licensed CNS build, and the inputs are
100+ GB of run directories that are not published — would mean shipping code that has
never been executed in the form you are reading. **Unverified edits to working code are
worse than honest, documented limits.**

**New code written for this release uses repository-relative paths only** and runs from
a clean clone with no edits:

| Script | Status |
|---|---|
| `scripts/evaluation/60_plot_figures.py` | ✅ runs from a clean clone |
| `scripts/visualization/render_figures.sh` + the 12 `.pml` files | ✅ runs from a clean clone |
| `scripts/hybrid/40_boltz_to_haddock.py` | ✅ no hardcoded project paths — all inputs are arguments |
| `scripts/hybrid/41_make_air_from_prediction.py` | ✅ same |
| `scripts/preprocessing/upstream_copies/07a`, `07b` | ✅ take `--ids` / `--src` / `--out` |
| everything else | ⚠ path-dependent — see the table below |

## What each path pointed at

| Path on the original machine | What it held |
|---|---|
| `~/Project/elix/mdm2p53/` | the MDM2–p53 source project: Boltz-2 predictions, HADDOCK3 runs, native structures |
| `~/Project/peptide_pipeline/` | the 81-complex benchmark source project: curated sets, predictions, in-house scores |
| `~/Project/PP_FINAL/hybrid/` | the hybrid study work directory: Boltz-2 runs, HADDOCK3 runs, references |
| `~/Project/PP_FINAL/work/` | scratch directories for PLIP and benchmark case preparation |
| `~/miniforge3/envs/boltz2/bin/boltz` | Boltz-2 2.2.1 |
| `~/miniforge3/envs/mdm2p53-core/bin/DockQ` | official DockQ 2.1.3 |
| `~/miniforge3/envs/mdm2p53-core/bin/python` | Python 3.11 with gemmi, RDKit, numpy < 2 |
| `~/miniforge3/envs/cheapcross/bin/python` | Python 3.8 with a working PyMOL 2.5.0 |
| `~/miniforge3/envs/opharm/bin/plip` | PLIP 3.0.1 |
| `~/Project/elix/mdm2p53/scripts/haddock/haddock3_run.sh` | the Docker wrapper that mounts a locally built CNS 1.3 into the HADDOCK3 container — a copy is published at `scripts/physics/haddock3_run.sh` |

## How to configure the paths

Every path-dependent script declares its roots as **module-level constants in the first
~30 lines**. Changing those constants is all that is required. The exception is noted at
the end.

| Script | Constants to set | Line |
|---|---|---|
| `evaluation/20_official_dockq.py` | `DQ` (DockQ binary), `PEP`, `MDM2` | 17–19 |
| `evaluation/21_compare_scales.py` | `PEP` | 14 |
| `evaluation/22_confidence_recheck.py` | `PEP` | 19 |
| `evaluation/23_build_case_study.py` | `M`, `PYMOL_PY` | 15, 17 |
| `evaluation/24_hotspot_analysis.py` | `M` | 24 |
| `evaluation/25_plip_interactions.py` | `PLIP`, `WORK` | 25–26 |
| `evaluation/26_benchmark_cases.py` | `PEP`, `WORK`, `PYMOL_PY`, `GEMMI_PY` | 15–19 |
| `evaluation/27_pipeline_verify.py` | `PEP` | 12 |
| `evaluation/28_graph_data.py` | `PEP` | 14 |
| `evaluation/30_haddock_stages.py` | `HD` | 16 |
| `evaluation/31_haddock_stage_structures.py` | `HD`, `PYMOL_PY` | 16, 18 |
| `evaluation/50_make_figures.py` | `H`, `MD`, `GEM` | 14–15, 74 |
| `evaluation/52_interactions.py` | `PLIP`, `WORK` | 19–20 |
| `hybrid/43_hybrid_batch.py` | `HADDOCK`, `PY_STRUCT` | 19–20 |
| `ai/42_predict_targets.py` | `BOLTZ` | 14 |
| `hybrid/45_run_rest.sh` | paths are inline throughout — this is a one-off driver script, not a reusable tool | — |
| **`evaluation/47_compare_methods.py`** | ⚠ **`R` on line 17 is not enough.** It also has absolute paths inline at **lines 39 and 63–66** (the `interface_metrics.json` and the three Method A run directories). | 17, 39, 63–66 |

## What you cannot reproduce from this repository alone

| | Why |
|---|---|
| Boltz-2 prediction | needs a GPU and the model; inputs are in `configs/boltz2/` |
| HADDOCK3 refinement | needs the container **and your own CNS 1.3 licence/build** |
| Re-scoring from raw runs | the 100+ GB of run directories are not published; the scored outputs are, in `results/` |
| The 90 paired hybrid runs on one DockQ scale | would require re-running all 90; recorded as an open item |

What **is** fully reproducible from the repository: every figure, and every number in
the README, re-derived from the result CSVs by
`scripts/evaluation/60_plot_figures.py` (30 consistency checks, `--self-test` proves
they can fail).

## Paths inside the result CSVs

Several result CSVs carry `native_path` / `pred_path` / `model_path` columns holding
absolute paths. They are left as written: editing them would break the sha256 and
provenance checks the project's own verification scripts run against those files.

One absolute path also appears inside data rather than code —
`configs/haddock3/example_ambig_from_prediction.tbl` records in its header the exact
prediction file the restraints were derived from. That is provenance, not a dependency,
and it is left intact on purpose: it is the evidence that no crystal structure was read.
