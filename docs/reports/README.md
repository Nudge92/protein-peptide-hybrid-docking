# Research reports (Korean)

The working research record, as written during the project. **28 of the original 39
documents** are published here; the files themselves are byte-identical to the originals
and were not edited for this release.

## What was left out, and why

| Excluded | Count | Reason |
|---|---|---|
| Interview answers, expected-question sets, plain-language interview explainers (`17`, `18` hybrid; `10`, `11`, `12` benchmark) | 5 | personal job-preparation material, not research |
| Slide source material (`19` hybrid, `13` benchmark) | 2 | presentation preparation; no deck was ever produced — see `NOT_GENERATED.md` in either folder |
| `01_EXISTING_PROJECT_AUDIT.md`, `03_TARGET_CANDIDATES.md` (hybrid) | 2 | intermediate work records; the outcome is in `04_FINAL_TARGET_SELECTION.md` |
| `FILE_MANIFEST.csv` (both) | 2 | inventory of the *original* delivery package, not of this repository — it would be wrong here |

Two kept documents still point at `13_PPT_SOURCE.md`
(`benchmark_81_complexes/00_EXECUTIVE_SUMMARY.md` line 133 and
`05_MDM2_P53_CASE_STUDY.md` line 119), and the hybrid executive summary's closing index
lists documents `17`–`19`. Those links are dead here. The documents were **not edited**
to hide it — changing the research record to tidy a link is a worse trade than a dead
link.

## 1. Three-target hybrid study — `hybrid_three_targets/`

| | |
|---|---|
| `00_EXECUTIVE_SUMMARY.md` | headline results and every correction made to them |
| `02_HARDWARE_AND_ENVIRONMENT.md` | measured hardware, versions, GPU/CPU usage |
| `04_FINAL_TARGET_SELECTION.md` | the three targets and why, including the weaknesses of the choice |
| `05_EXPERIMENTAL_DESIGN.md` | the three methods, what each was told, the DockQ scale crosswalk |
| `06_PHYSICS_BASED_DOCKING.md` · `07_ML_BASED_PREDICTION.md` | Method A and Method B as run |
| **`08_HYBRID_PIPELINE.md`** | the hybrid implementation and its coordinate gate |
| `09_RIGID_VS_FLEXIBLE.md` | rigid → flexible → EM, and the `randremoval` finding |
| **`10_METHOD_COMPARISON.md`** | the core comparison |
| `11_STRUCTURAL_ANALYSIS.md` · `12_SUCCESS_AND_FAILURE_CASES.md` | interfaces, interactions, case by case |
| `13_EXISTING_BENCHMARK.md` | how this study relates to the 81-complex benchmark — **read before mixing the two** |
| `14_RUNTIME_AND_GPU_MEMORY.md` | measured cost |
| **`15_VALIDATION_AND_LIMITATIONS.md`** | every check, every limitation, and §7: the author's own mistakes |
| `16_REPRODUCIBILITY.md` | exact commands and settings |
| `NOT_GENERATED.md` | what was deliberately not made, and what could not be measured |

## 2. 81-complex benchmark — `benchmark_81_complexes/`

| | |
|---|---|
| `00_EXECUTIVE_SUMMARY.md` · `01_PROJECT_OVERVIEW.md` | results and framing |
| **`02_DATASET_AND_PIPELINE.md`** | curation, preprocessing, the 7 pipeline stages |
| `03_PREDICTION_METHODS.md` | Boltz-2 and docking protocols |
| **`04_VALIDATED_RESULTS.md`** | the numbers, with every scoring failure listed |
| `05_MDM2_P53_CASE_STUDY.md` · `06_BINDING_INTERACTIONS.md` | deep case study, PLIP analysis |
| **`07_CONFIDENCE_ANALYSIS.md`** | the confidence question — between-complex and within-complex |
| `08_LIMITATIONS.md` | limitations |
| **`09_MY_CONTRIBUTIONS.md`** | the boundary between "wrote this" and "ran this tool" |
| `14_RIGID_VS_FLEXIBLE_DOCKING.md` | ⚠ **partly superseded.** Two of its conclusions were corrected by the later three-target work — see `hybrid_three_targets/15_VALIDATION_AND_LIMITATIONS.md` §3. Kept so that what was corrected is visible. |
| `NOT_GENERATED.md` | what was not made and why |

## Language

These are in Korean. The English summary of all of it is the repository
[README](../../README.md); the release documents
[`CODE_PROVENANCE.md`](../CODE_PROVENANCE.md), [`PATHS.md`](../PATHS.md) and
[`VERIFICATION.md`](../VERIFICATION.md) are also in English.
