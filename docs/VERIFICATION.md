# Verification performed for this public release

Everything below was run on **2026-12-03** against the files in this repository. No
prediction, docking or scoring was re-run — the research results are the ones the
original work produced.

## 1. Headline numbers re-derived from the result files

| Claim | Re-derived | Source file |
|---|---|---|
| benchmark complexes collected | **81** rows | `results/benchmark_81_complexes/20_dockq_three_scales.csv` |
| scored with official DockQ 2.1.3 | **78** (3 unscorable: `6b5q`, `8r7s`, `9pg4`) | same |
| post-cutoff set size / scored | 32 collected, **30** scored | same |
| **post-cutoff median DockQ** | **0.7590** | same |
| set49 median DockQ | 0.9295 (n = 48) | same |
| **confidence ↔ accuracy correlation** | **ρ = 0.762** (ipTM vs official DockQ, n = 73) | `results/benchmark_81_complexes/22_confidence_between_complexes.csv` |
| **hybrid improves model selection** | **2 of 3 targets** (MDM2–p53 0.676→0.810, Fyn SH3–tau 0.176→0.692; 36OU 0.834→0.810 is a loss) | `results/hybrid_three_targets/48_headline_comparison.csv` |
| **Fyn SH3–tau improvement** | **0.176 → 0.692** | same |

Every one of the six reference values supplied for this release matched the result
files exactly. Two needed their wording made precise:

- **"30 new structures"** — the post-cutoff set contains **32 complexes**; **30** are the
  ones that scored. 0.759 is the median of those 30.
- **"correlation 0.76"** — this is the **between-complex** ipTM correlation on the
  official scale (0.762). It is not a within-complex figure: within a single complex the
  same metric gives ρ = −0.549 (Fyn SH3–tau). The distinction is the project's main
  result, so the README states both.

`scripts/evaluation/60_plot_figures.py` re-derives 29 values from the CSVs on every run
and raises `CheckFailed` on any mismatch. `--self-test` corrupts an input to confirm the
check actually fires. Current status: **29/29 pass**.

## 2. File integrity

| Check | Result |
|---|---|
| staged files byte-identical to the original portfolio packages | **225 / 225** (`filecmp`, sha256) |
| curation tables and Boltz-2 inputs byte-identical to source | **10 / 10** |
| research reports byte-identical to source | **28 / 28** published (11 excluded, see `reports/README.md`) |
| shipped hybrid structures vs the project's own sha256 index | **12 / 12**, `provenance_ok = True` |
| Python files that compile | **33 / 33** |
| shell scripts that parse (`bash -n`) | **3 / 3** |
| secrets / API keys / tokens / private keys | **0 hits** |
| e-mail addresses | **0 hits** |
| largest file | 1.26 MB · repository total **20 MB** |

## 3. Figures re-rendered — and why

The structure images that existed before this release were rendered on **2026-12-01**.
The structures themselves were corrected on **2026-12-02** (the seed-missing work
directory bug). So the old images could not be trusted to match the published
coordinates.

All 12 were re-rendered from the sha256-verified structures. To tell a real change from
render noise, the same input was rendered twice first:

| | mean absolute pixel difference | pixels changed > 8/255 |
|---|---|---|
| **noise floor** (same input, two renders) | 0.0003 | 0.0008 % |
| 9 benchmark figures, new vs 2026-12-01 | 0.0000 – 0.0003 | ≤ 0.0008 % → **unchanged** |
| hybrid MDM2–p53 | 0.0001 | 0.0004 % → **unchanged** |
| **hybrid 36OU** | **1.74** | **2.17 %** → **changed** |
| **hybrid Fyn SH3–tau** | **4.49** | **5.31 %** → **changed** |

PyMOL's ray-traced output is not byte-deterministic, so byte differences alone prove
nothing — hence the noise floor. The two images that changed are exactly the two
targets the 2026-12-02 correction affected. **The images in this repository are the
corrected ones.**

## 4. Corrections made while assembling this repository

| Problem | Fix |
|---|---|
| `environment_peptide_pipeline.yml` and `environment_boltz2.yml` were byte-identical copies of one file, whose own `name:` is `boltz2` — the first name was wrong | duplicate removed; one correctly named file kept. Same for `requirements-pip_*.txt` |
| `configs/boltz2/mdm2_p53.yaml` is not a Boltz-2 input — it is the mdm2p53 project's target definition (and carries small-molecule records irrelevant here) | moved to `configs/targets/1ycr_mdm2_p53_target.yaml`; the real Boltz-2 inputs (`36ou.yaml`, `8kdx.yaml`) added from the run directories |
| `peptide_pipeline_config.yaml` configures a different project's permeability/affinity axes | removed as out of scope |
| no curation tables were present, so the "Data & Curation" claims were unverifiable from the repository | the 7 RCSB-derived curation tables added |
| one MDM2–p53 C2b model sits **exactly** on the ±0.010 improvement boundary; reading the rounded `delta` column puts it inside the dead band, while the report's float arithmetic (`0.710 − 0.700 = 0.0100000…09`) puts it outside | the figure script recomputes the delta the same way the report does, so the drawn counts match the published table 6/6 |
| `.gitignore` pattern `env/` matched at any depth and **silently excluded `configs/env/`** — the seven environment files the README links to would not have been committed | changed to `/env/`; `git add --dry-run` now sees 311 of 311 files on disk |

### Second review pass (requested before upload)

| Requested | Done |
|---|---|
| exclude personal job-preparation material | 7 documents removed: interview answers (`17`, `18` hybrid; `12` benchmark), plain-language interview explainers (`10`, `11` benchmark), slide source material (`19` hybrid, `13` benchmark) |
| exclude the unfinished `11_three_methods.pml` | removed, with its README row and the comment in `render_figures.sh` updated |
| keep only core research and verification reports | 28 of 39 kept; 2 intermediate work records and 2 stale package manifests also removed. Index and rationale: [`reports/README.md`](reports/README.md) |
| confirm the final portfolio deck | **no deck exists.** Both source packages' `NOT_GENERATED.md` record that it was deliberately never produced. Nothing was fabricated, and no PDF was exported from a non-existent file. |
| state the core conclusion in one sentence | README leads with it |
| separate 32 collected / 30 evaluated / 0.759 / 0.793 | explicit four-row table in README §2, repeated in §6.1 and §8 |
| name the correlation and split between- from within-complex | "Spearman" stated in §5; §6.2 is a dedicated four-row table |
| do not edit absolute paths without verification | nothing edited; [`PATHS.md`](PATHS.md) now lists the exact constant and line number to change in each script |
| confirm MIT covers only own code | scope preamble added to `LICENSE`; external licences tabulated in README §11 and `DATA_LICENSE.md`. No third-party source headers found in any published file. |
| README first screen | purpose → core result → pipeline diagram → key result figure, before any section |

## 5. Known gaps in this release

- Most scripts carry the original machine's absolute paths and will not run unedited.
  See [`PATHS.md`](PATHS.md) for the reasoning and the inventory.
- The research reports under `docs/reports/` are in Korean, as written during the work.
  Only the repository README and the `docs/*.md` files written for the release are in
  English.
- Two published reports link to `13_PPT_SOURCE.md`, which was excluded as job-preparation
  material, so those two links are dead. The reports were not edited to hide it.
- **No presentation deck exists for this project.** Both source packages'
  `NOT_GENERATED.md` record that the final slide deck was deliberately never produced.
  Nothing was fabricated to fill the gap, and no PDF could be exported from a deck that
  does not exist.
- The 81-complex benchmark's physics-docking arm exists only on the in-house scoring
  scale. Any co-folding-vs-docking comparison is therefore in-house on both sides;
  cross-scale versions of that comparison appear in the source reports and are flagged
  there.
