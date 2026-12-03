# Code provenance — what was built here and what was not

The point of this document is to not overstate anything.

## 1. No model was trained

**Zero** model training, fine-tuning or weight modification happened in this project.
Boltz-2 and HADDOCK3 are other people's software, used as released. No model weights
are in this repository.

| External tool | Version | What was actually done with it |
|---|---|---|
| **Boltz-2** | 2.2.1 | input generation, execution, VRAM polling, OOM recovery logic. **The model is someone else's.** |
| **HADDOCK3** | 2026.11.0 | configuration, restraint generation, execution. Getting it to run meant **building CNS 1.3 for Linux and mounting it into the container** — the official image ships without CNS for licence reasons. That is an installation problem solved, not software written. |
| **DockQ** | 2.1.3 | called as the official scorer; a 3-strategy chain-mapping fallback was written around a failure it has on 15 of 81 complexes. **DockQ was not modified** — the bug was worked around and the result verified. |
| **PLIP** | 3.0.1 | called; XML parsed; both chains' numbering mapped by alignment |
| **PyMOL** | 2.5.0 | figure scripts |
| smina, RDKit, Open Babel, gemmi, biotite, MMseqs2 (server), Snakemake | — | called |

## 2. Written for this project

### The hybrid pipeline — new here. The two source projects had zero hybrid runs.

| File | What it does |
|---|---|
| `scripts/hybrid/40_boltz_to_haddock.py` | mmCIF → two PDBs, **plus the coordinate-preservation gate**: every common atom compared to the source, tolerance 0.001 Å, script exits non-zero on failure. Carries two negative controls that go through the real write-and-re-read path, and a `--break-checker` flag that proves the controls can fail. |
| `scripts/hybrid/41_make_air_from_prediction.py` | HADDOCK AIR restraints derived from the **prediction only**. The crystal path is never an argument; the `.tbl` header records the source file and that fact. |
| `scripts/hybrid/43_hybrid_batch.py` | per-model batch runner for arms C1 / C2a / C2b, with work-directory tag collision detection before any `rmtree` |
| `configs/haddock3/hybrid_C*.cfg` | the three arm configurations |

### Evaluation and scoring

| File | What it does |
|---|---|
| `scripts/evaluation/20_official_dockq.py` | official DockQ 2.1.3 driver: 3 mapping strategies with fallback, verification of which chains were used, failure reasons recorded, refuses to overwrite |
| `scripts/evaluation/21_compare_scales.py` | three-scale agreement, CAPRI class changes, and **re-derivation of the conclusions by importing the source repository's own filtering code** |
| `scripts/evaluation/22_confidence_recheck.py` | confidence correlations, ROC, paired bootstrap of the difference between two metrics |
| `scripts/evaluation/47_compare_methods.py` | the A/B/C comparison; pairs models on **absolute path** and reports unmatched count |
| `scripts/evaluation/50_make_figures.py` | publishes figure structures with a provenance gate (re-converts the model and requires a byte match) and a structure↔label gate |
| `scripts/evaluation/52_interactions.py` | PLIP comparison; checks input sha256 against the figure index |
| `scripts/evaluation/60_plot_figures.py` | **new for this public repository** — draws the six performance figures and re-derives every number it prints from the result CSVs, failing loudly on mismatch (`--self-test` proves the checks can fail) |
| (in the source repo) `peptide_pipeline/src/scoring.py` | DockQ / Fnat / iRMSD / LRMSD implemented from the published formulae, biotite-based, residue correspondence by sequence alignment |

> On `scoring.py`: **the formula is from Basu & Wallner; the implementation is mine.**
> "I implemented DockQ" is accurate. "I invented DockQ" is not.

### Data curation

`scripts/preprocessing/upstream_copies/07a`, `07b`, `07c`, `07d` — RCSB GraphQL
collection of 689 candidates, 60 % identity clustering, length-bucket selection to 32,
end-to-end prediction with automatic OOM recovery by MSA truncation, and the
filter/cluster/bootstrap comparison. These are copies of the source project's files,
included so the curation is auditable; `07c_BACKUP_before_out_flag.py` is the version
before the one safety change described below.

### The only change made to a source repository

`07c_run_postcutoff.py` hardcoded its output path, so re-running it with a different
`--set` **silently overwrote the existing evaluation CSV**. An `--out` argument and a
`--force` guard were added, tested in both directions (existing path → refused, new
path → works). The pre-change file is kept beside it. Every other source repository
was left byte-identical.

## 3. What the validation layer actually caught

This is the part that distinguishes "ran a tool" from "checked the answer".

| Finding | Why it mattered |
|---|---|
| Boltz-2 **OOM exits with code 0** | judging by exit code would have recorded 49/49 successes. Judging by output file caught 11/11 failures. |
| OOM loss is **not random** | successful receptors median 117 aa, failed 231 aa — the surviving subset was biased small |
| official DockQ `--mapping` **fails on 15 of 81** | dropping the flag lets it pick the same mapping itself |
| interaction recovery came out **0.000 everywhere** | a missing receptor-numbering map — my bug, and it looked like a plausible finding ("only Boltz-2 misses them") because HADDOCK and template arms were non-zero |
| "interface pLDDT beats ipTM" **collapses under a paired test** | the two confidence intervals were compared by eye. Bootstrapping the difference put zero inside it. **Conclusion withdrawn.** |
| HADDOCK's "200 models" are **21 distinct poses** | a consequence of `randremoval=false`. Reporting n=200 would have overstated the sampling. |
| an intermediate aggregate **flipped a sign** | the input CSV was sorted by affinity, so the first 46 finished were the 46 strongest. −0.32 at n=46 became +0.31 at n=298. **Retracted.** |
| **work directories were missing the seed in their name** | `rmtree` overwrote each seed, so published structures for two targets belonged to a different seed than their label. **The checks did not catch this — an external audit did**, by comparing sha256 of the shipped files against the run directories. One conclusion was retracted; sha256 + provenance + label gates and 23 regression tests were added. |

## 4. One-line summary

> No prediction model was built. What was built is the pipeline that runs the
> predictions, the scorer, the curation, and the validation layer that asks whether the
> numbers can be believed. That layer retracted two of this project's own conclusions —
> which is the result it was for.
