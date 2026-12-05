# Protein–Peptide Hybrid Docking

**Can you trust an AI structure prediction — and if not, can classical physics tell you
which prediction to trust?**

This project compares three ways to predict a protein–peptide complex — physics-based
docking (**HADDOCK3**), AI co-folding (**Boltz-2**), and a **hybrid** that chains them —
and measures what the chain is actually good for.

> ### Core result
>
> **Hybrid refinement and physical scoring improved model selection in 2 of 3 targets.**
>
> Not by producing better geometry. Refinement moved DockQ by −0.03 to +0.00. The gain
> came from **ranking**: the HADDOCK score, which never saw any training data, found the
> good model where the AI's own confidence could not. On Fyn SH3–tau, confidence picked
> a model scoring DockQ **0.176**; the physics score picked **0.692** — out of the same
> 15 models.
>
> **Extended to 7 targets, the win count stays at 2 — only the denominator grows, and
> the two wins are not arbitrary: in both, AI co-folding had failed.** On the five
> targets where co-folding already scored DockQ ≥ 0.83, the hybrid cost accuracy
> **every time** — median over those five targets −0.019 (the median over all seven is
> −0.016, dragged up by the two rescues). A hybrid is a safety net, not an upgrade.
> Measured in [`PP_EXT8/`](PP_EXT8/) — 444 models, one official DockQ 2.1.3 scale, plus
> a rescoring-only arm (**C0**) whose coordinate change is a measured 0.0000 Å on 45
> of 60 models — the exception, 1QJB, carries a phosphoserine that forces a topology
> rebuild (0.27–0.39 Å), and is reported as a limitation rather than smoothed over.

**No model was trained here.** Boltz-2 and HADDOCK3 are existing programs. What was
built is the pipeline between them, the restraint generator, the scoring and curation
code, and the validation layer that asks whether the numbers can be believed —
[`docs/CODE_PROVENANCE.md`](docs/CODE_PROVENANCE.md).

## The pipeline

```mermaid
flowchart TD
    subgraph INPUT[" "]
        SEQ["Receptor sequence<br/>+ peptide sequence"]
        CRY["Crystal structure<br/>(scoring only)"]
    end

    SEQ --> B["<b>Boltz-2 2.2.1</b> (GPU)<br/>3 seeds x 5 diffusion samples<br/>= 15 models"]
    B --> CIF["Predicted complex<br/>mmCIF, chains A + B"]

    CIF --> CONV["<b>40_boltz_to_haddock.py</b><br/>split chains, cif to pdb"]
    CONV --> GATE{"coordinate check<br/>every common atom<br/>moved < 0.001 A?"}
    GATE -->|no| STOP["STOP"]
    GATE -->|yes| REC["receptor.pdb + peptide.pdb"]

    CIF --> AIR["<b>41_make_air_from_prediction.py</b><br/>contacts within 5 A<br/>crystal never read"]
    AIR --> TBL["ambig.tbl"]

    REC --> HAD["<b>HADDOCK3 2026.11.0</b> (CPU)<br/>topoaa to flexref to emref<br/>randremoval = false"]
    TBL --> HAD
    HAD --> OUT["Refined complex<br/>+ HADDOCK score"]

    OUT --> EVAL["<b>DockQ 2.1.3</b>"]
    CIF --> EVAL
    CRY -.-> EVAL
    EVAL --> RES["DockQ / iRMSD / LRMSD / Fnat<br/>+ CAPRI class"]

    style GATE fill:#fff4e6,stroke:#f47230
    style STOP fill:#ffe9e9,stroke:#ec4647
    style B fill:#e8f2fd,stroke:#257de0
    style HAD fill:#e6f7f2,stroke:#00b894
```

## The core result, measured

![Method comparison](figures/fig4_method_comparison.png)

| Target | **A** physics | **B** AI co-folding | **C2b** hybrid | selection |
|---|---|---|---|---|
| MDM2–p53 (1YCR) | 0.220 `incorrect` | 0.676 `medium` | **0.810 `high`** | ✅ improved |
| PSD-95 PDZ3–CRIPT (36OU) | 0.244 `acceptable` | **0.834 `high`** | 0.810 `high` | ❌ lost, narrowly |
| Fyn SH3–tau (8KDX) | 0.180 `incorrect` | 0.176 `incorrect` | **0.692 `medium`** | ✅ improved |

DockQ of the model **each method picked with its own score** — the number you could
actually use. Method A was additionally given the crystal binding site and still lost on
all three; see [§3](#3-methods).

---

> **How to read every number here.** DockQ depends on which implementation computed it.
> Official **DockQ 2.1.3** uses a 10 Å interface; **HADDOCK3's built-in `caprieval`**
> uses 5 Å. On 34 structures scored both ways the median difference is +0.001, but it is
> target-dependent and reaches +0.024 on MDM2–p53. Every table below says which scale it
> used, and the two are never mixed inside one comparison without a warning.

**Two separate experiments live here and are never pooled:**

| | **81-complex benchmark** | **3-target hybrid study** |
|---|---|---|
| Question | does confidence rank **targets**? | does confidence rank **models**? |
| Complexes | 81 collected, **78 scored** | 3 |
| Models per complex | 1 | **15** (3 seeds × 5 diffusion samples) |
| Methods | Boltz-2, smina docking | Boltz-2, HADDOCK3, **hybrid** |
| Answer | **yes** — Spearman ρ +0.762, n = 73 | **no** — ipTM failed on 2 of 3 targets |

---

## 1. Project Overview

An AI structure predictor returns a complex **and a confidence score**. Teams use that
score to decide whether to trust the structure. This project asks whether the score
deserves that job, and whether classical physics can do it instead.

**Three ways to predict a protein–peptide complex:**

| | **Physics-based docking** | **AI-based prediction** | **Hybrid** |
|---|---|---|---|
| What it does | searches for a low-energy arrangement of two given structures | folds and docks both chains at once, from sequence | takes the AI pose, then refines it with physics |
| Needs | both 3D structures **+ the binding site** | **two sequences only** | the AI's output |
| Learns from data | no — it cannot memorise an answer | yes (training cutoff 2023-06-01) | inherits the AI's knowledge |
| Tool here | HADDOCK3 2026.11.0 + CNS 1.3 | Boltz-2 2.2.1 | Boltz-2 → HADDOCK3 |
| Score it ranks by | HADDOCK score (an energy sum) | ipTM / interface pLDDT | HADDOCK score |

The hybrid is the part built in this project. The two source projects contained zero
hybrid runs.

**Targets.** Three binding modes, fixed before any result was seen:

| | PDB | Binding mode | Receptor / peptide | Released | vs. training cutoff |
|---|---|---|---|---|---|
| MDM2–p53 | **1YCR** | α-helix | 109 / 15 aa | 1997-11-19 | **before** — likely memorised |
| PSD-95 PDZ3–CRIPT | **36OU** | extended β-strand | 119 / 9 aa | 2026-11-04 | after |
| Fyn SH3–tau | **8KDX** | polyproline II | 61 / 15 aa | 2024-02-28 | after |

8KDX was included **because it was a known failure** (DockQ 0.177 in the earlier
benchmark). A test built only from successes cannot fail.

---

## 2. Data & Curation

Everything derives from public RCSB PDB entries. No proprietary data.

### The 81-complex benchmark

| Set | Complexes | Released | Source | Role |
|---|---|---|---|---|
| `set49` | 49 (24 receptor clusters) | 1991–2019 | PDBbind v2020 general index | **inside** the training window |
| `postcutoff` | **32** | 2023-06-28 … 2026-11-04 | RCSB GraphQL | **after** the training cutoff |

Collection criteria: receptor 50–250 residues, peptide 3–20 residues, both entities
protein. **689 candidates** were screened, clustered at 60 % receptor sequence identity,
and one per length bucket kept → **32**. `set49` was 51 candidates minus 2 whose peptide
was not a separate chain.

Preprocessing: chains identified from RCSB FASTA + entity length; peptide sequence kept
in **two columns** (`pep_seq_raw` with caps, `pep_seq_core` standard amino acids only);
residue correspondence by **sequence alignment**, never by assuming numbering matches.

### ⚠ Three different counts, and they must not be confused

A filter in the post-cutoff pipeline keeps only standard amino acids in the peptide
sequence (`07c_run_postcutoff.py:113`). Where a crystal peptide contains non-standard
residues, they were dropped **before scoring**, so DockQ was computed against part of
the peptide. Worst case `24sq`: 12 residues → 7.

| | n | Median DockQ (official 2.1.3) | What it is |
|---|---:|---|---|
| **collected** | **32** | — | post-cutoff complexes gathered from RCSB |
| **evaluated** | **30** | **0.759** | the ones that scored (2 failed: `8r7s`, `9pg4`). **This is the headline number for the whole evaluated set.** |
| └ of which, affected by the filter | 14 | 0.686 | peptide residues were dropped before scoring |
| └ **unaffected by the filter** | **16** | **0.793** | **the clean subset — nothing was dropped** |

Both 0.759 and 0.793 are reported everywhere in this repository, because reporting
either alone is misleading. **The flaw was found, measured and documented — not
patched**: fixing it would require re-predicting and re-scoring the whole set, which was
out of scope for this work.

Curation tables: [`data/benchmark_81_complexes/`](data/benchmark_81_complexes/).
Per-complex results including every failure reason:
[`results/benchmark_81_complexes/20_dockq_three_scales.csv`](results/benchmark_81_complexes/20_dockq_three_scales.csv).

### Supported scope — measured, not claimed

**Standard linear peptides · receptors 56–246 aa · no heteroatoms, non-standard residues
or metal cofactors · fits in 8 GB VRAM.**

| Type | Verdict | Evidence |
|---|---|---|
| standard linear peptide | **verified** | 75 of 81 scored `ok`; clean subset median 0.903 |
| cyclic (head-to-tail) | **not supported** — 0 successes | `8r7s` cyclosporin A: DockQ `nan`, all 3 mapping strategies failed |
| macrocycle (lasso) | **not supported** — 0 successes | `8ibp`: DockQ 0.137 |
| modified (glycopeptide) | **not supported** — 0 successes | `9grf`: CAPRI scoring failed |
| small molecule | **no code path** | 0 hits for `ligand`/`smiles`/`ccd` in the input generator |

---

## 3. Methods

### What each method was told

This is the single most important table in the repository.

| Method | Sequence | Receptor structure | **Binding site** | Peptide starting pose |
|---|---|---|---|---|
| **A** physics (HADDOCK3) | ✅ | ✅ crystal receptor (**holo**) | ✅ **from the crystal interface** | ✅ extended, built from sequence |
| **B** AI (Boltz-2) | ✅ | ❌ folds it itself | ❌ finds it itself | ❌ |
| **C** hybrid | — | inherited from B | ❌ restraints derived **from B's own prediction** | B's pose |

**Method A was given the answer's binding site and still lost on all three targets.**
That asymmetry runs *against* the AI, so it does not weaken the AI's win — but this is
**not a fair-information comparison** and is never described as one.

### Three hybrid arms

| Arm | HADDOCK3 stages | Restraints | Purpose |
|---|---|---|---|
| **C1** | `topoaa → emref` | none | energy minimisation only; does the pose survive? |
| **C2a** | `topoaa → flexref → emref` | **none** | **negative control** |
| **C2b** | `topoaa → flexref → emref` | **derived from the prediction** | the real hybrid |

No `rigidbody` stage: adding it would throw away the pose Boltz-2 found and search at
random, defeating the premise.

**C2a is why C2b exists.** Unrestrained flexible refinement destroyed the pose:
36OU **0.836 → 0.244**, MDM2–p53 **0.835 → 0.157**. The first 1000 steps of `flexref`
are rigid-body dynamics, so with nothing holding the chains together they drift apart.
C2a was kept as a control rather than deleted.

Restraints for C2b come from
[`scripts/hybrid/41_make_air_from_prediction.py`](scripts/hybrid/41_make_air_from_prediction.py),
which **never receives a path to the crystal structure** — the generated `.tbl` header
records the source file and that fact.

---

## 4. Prediction Pipeline

The diagram is [at the top of this README](#the-pipeline).

The coordinate gate in it is not decoration. If the format conversion moves the pose,
"refine what the AI found" is no longer what the pipeline does. Measured worst case over
all runs: **0.00086 Å** — that is PDB's 3-decimal coordinate rounding, not motion. The
checker carries two negative controls that go through the real write-and-re-read path,
and a `--break-checker` flag that proves those controls can fail.

| Stage | Script | What it guarantees |
|---|---|---|
| predict | `scripts/ai/42_predict_targets.py` | 3 seeds × 5 diffusion samples, peak VRAM polled per run |
| convert | `scripts/hybrid/40_boltz_to_haddock.py` | every common atom within 0.001 Å, atom count preserved, or it exits non-zero |
| restrain | `scripts/hybrid/41_make_air_from_prediction.py` | no crystal structure is read; provenance stamped into the `.tbl` |
| refine | `scripts/physics/haddock3_run.sh` + `configs/haddock3/hybrid_C2b.cfg` | `randremoval = false`; pose is refined, not re-searched |
| score | `scripts/evaluation/20_official_dockq.py` | official DockQ 2.1.3, 3-strategy chain mapping with verification |
| compare | `scripts/evaluation/47_compare_methods.py` | models paired on **absolute path**, unmatched count reported |

---

## 5. Evaluation Metrics

| Metric | What it is | Tool |
|---|---|---|
| **DockQ** | 0–1 composite of Fnat, iRMSD and LRMSD; the standard CAPRI-aligned quality score | official **DockQ 2.1.3** |
| **CAPRI class** | incorrect < 0.23 ≤ acceptable < 0.49 ≤ medium < 0.80 ≤ high | DockQ 2.1.3 |
| **iRMSD / LRMSD** | interface and ligand backbone RMSD after superposition (Å) | DockQ 2.1.3 |
| **Fnat** | fraction of native contacts recovered | DockQ 2.1.3 |
| **ipTM / interface pLDDT** | Boltz-2's self-reported confidence | Boltz-2 |
| **HADDOCK score** | weighted sum of vdW, electrostatics, desolvation and restraint energy | HADDOCK3 |
| **Interaction recovery** | fraction of crystal interactions reproduced | PLIP 3.0.1 |
| **Spearman ρ** | rank correlation; all correlations in this repository are **Spearman**, never Pearson | scipy |

**Two rules applied throughout.**

1. **`best-of-N` is an oracle.** You need the answer key to pick it, so it is never
   reported alone. The usable number is `top-ranked` — the model each method chose with
   its own score. Both appear in every table.
2. **HADDOCK score is not an affinity.** It is a weighted energy sum whose weights change
   between stages. It is never labelled kcal/mol or Kd, and never compared across stages.

---

## 6. Results

### 6.1 The 81-complex benchmark

![Co-folding vs physics docking](figures/fig1_cofolding_vs_docking.png)

AI co-folding beats classical docking on both sets, paired per complex. Both arms are on
the in-house scale here, because the docking arm was only ever scored on that scale — a
cross-scale comparison would not be a comparison.

![DockQ inside vs after the training window](figures/fig2_dockq_by_set.png)

| Set | n evaluated | Median DockQ (official 2.1.3) | ≥ 0.80 |
|---|---:|---|---|
| `set49` (1991–2019, in training window) | 48 | **0.929** | 35 |
| `postcutoff` (after 2023-06-01) — all evaluated | **30** | **0.759** | 14 |
| `postcutoff` — clean subset, filter had no effect | **16** | **0.793** | — |

**The two sets are not statistically distinguishable** — cluster-level difference +0.032,
95 % CI [−0.072, +0.201]. That is a non-result and is reported as one: this data cannot
show that performance drops outside the training window, and cannot show that it doesn't.

### 6.2 Confidence: between complexes vs within a complex

These are **two different questions with two different answers**, and conflating them is
the mistake this project exists to expose.

![Confidence vs accuracy](figures/fig3_confidence_vs_dockq.png)

| | What is correlated | n | **Spearman ρ** | Verdict |
|---|---|---:|---|---|
| **Between-complex** | one model per complex, across 73 complexes | 73 | **+0.762** (95 % CI [0.630, 0.855]) | confidence **does** tell you which target is solvable |
| **Within-complex** | 15 models of Fyn SH3–tau (8KDX) | 15 | **−0.549** | it runs **backwards** |
| **Within-complex** | 15 models of MDM2–p53 (1YCR) | 15 | **+0.005** | no information |
| **Within-complex** | 15 models of PSD-95 PDZ3–CRIPT (36OU) | 15 | **+0.741** | but across a DockQ range of only 0.02 |

Both metrics are ipTM against DockQ; the between-complex figure uses official DockQ
2.1.3. Interface pLDDT edges out ipTM between complexes (Spearman ρ 0.798 vs 0.762), but
the paired bootstrap of the **difference** includes zero — so **"interface pLDDT is
better" was withdrawn as a claim** and kept only as the gate metric, with that caveat
attached.

### 6.3 The 3-target hybrid study

See [the core result table](#the-core-result-measured) at the top. The oracle numbers
beside it: best-of-N for A / B / C2b is 0.280 / 0.835 / 0.810 (MDM2–p53),
0.295 / 0.844 / 0.844 (36OU), 0.299 / 0.650 / 0.692 (Fyn SH3–tau).

![Selector quality](figures/fig5_selector_rank.png)

The improvement is not better geometry. It is ranking:

| Target | rank the best model got under **ipTM** | under **HADDOCK score (C1)** | under **HADDOCK score (C2b)** |
|---|---|---|---|
| MDM2–p53 | **15 / 15** | 2 | **1** |
| PSD-95 PDZ3–CRIPT | 4 / 15 | **1** | 14 |
| Fyn SH3–tau | **13 / 15** | **1** | **1** |

On Fyn SH3–tau only 3 of the 15 Boltz-2 models were any good (DockQ 0.516 / 0.621 /
0.650) and **ipTM ranked those three lowest**. The HADDOCK score put exactly those three
first. That is the value of the hybrid: **a selector independent of the training data.**
It is not reliable — C2b put the best model 14th on 36OU — and n = 3 targets is three
cases, not a law.

![Paired refinement](figures/fig6_paired_refinement.png)

Paired on the same model, refinement **did not help the geometry**: Δ median −0.029 to
+0.000. The one systematic exception is quality-dependent — high-quality inputs (≥ 0.80)
lose a little, the one medium-quality input gains (8KDX 0.650 → 0.692). Refinement pulls
toward the mean.

> ⚠ That paired table mixes scales (`before` official 10 Å, `after` HADDOCK 5 Å).
> Re-scored on one scale on the 5–6 runs per arm that survived on disk, **MDM2–p53's C2b
> sign flips** (−0.018 → +0.009) while **36OU stays negative** (−0.028). The general
> claim "refinement makes good predictions worse" was therefore **withdrawn**; it holds
> for 36OU only. Full re-scoring would need 90 re-runs.

### 6.4 Structures

| | |
|---|---|
| ![](figures/structures/02_exp_vs_boltz2.png) | ![](figures/structures/10_hybrid_before_after_8kdx.png) |
| **MDM2–p53, crystal vs three Boltz-2 models.** Best DockQ (0.835) was the model with the **lowest** ipTM of the 15. | **Fyn SH3–tau, hybrid before/after.** Black = crystal, blue = Boltz-2 input, green = C1, orange = C2b. |
| ![](figures/structures/06_benchmark_success.png) | ![](figures/structures/07_benchmark_failure.png) |
| **Success: `8vjp`** Mcl-1 + stapled BH3 helix, DockQ 0.911. | **Failure: `24sq`** HRas + AP6296, DockQ 0.061 — 5 of 12 peptide residues are non-standard and were dropped before scoring. |
| ![](figures/structures/08_rigid_vs_flexible.png) | ![](figures/structures/05_hotspot_pocket.png) |
| **Rigid → flexible → EM** stages of HADDOCK3 on MDM2–p53. | **The hotspot pocket**: p53 Phe19 / Trp23 / Leu26 buried in MDM2. |

All 12 structure images: [`figures/structures/`](figures/structures/). Coordinates:
[`structures/`](structures/).

### 6.5 Cost, measured

| | |
|---|---|
| GPU | **203 s total**, peak VRAM **6142 MiB / 8188**, OOM **0** |
| CPU | ~35 min (96 hybrid runs 29.5 min + Method A 5 min 38 s) |
| Per hybrid run | C1 ≈ 8 s · C2a ≈ 19 s · C2b ≈ 29 s, 4 cores |

Peak VRAM was measured by polling `nvidia-smi` for the whole process. An earlier record
of "< 1 GB" for the same workload came from Boltz-2's internal accounting. **They are not
the same quantity** and are not mixed.

---

## 7. Validation

| Check | Method | Result |
|---|---|---|
| Coordinate preservation | every common atom, tolerance 0.001 Å | **≤ 0.00086 Å**, atom count preserved |
| …and the checker itself | perturb the **written PDB**, re-read, compare | both failure modes detected; breaking the comparator on purpose turns it red and exits 1 |
| **Negative control C2a** | refine with no restraints — must collapse | **it collapsed**: 0.836 → 0.244, 0.835 → 0.157 |
| Model pairing | join on **absolute path** (`model_0.cif` exists in every seed dir) | **90 / 90**, 0 unmatched, warning built in |
| Published structure identity | sha256 of every shipped PDB vs the run directory | **12 / 12** match, provenance flag `True` |
| HADDOCK score formula | recompute from weights vs reported value | max error **0.0011** = rounding |
| Scoring reproducibility | re-score 10 complexes from stored structures | **10 / 10** to stored precision |
| Scale crosswalk | both DockQ implementations on the same 34 structures | median +0.001, 95 % limits [−0.016, +0.031] |
| Re-run determinism | re-run HADDOCK3 on the same input | identical **to the ATOM line**, DockQ 10/10 |
| Overwrite protection | run against an existing output path | **refused** |
| Source repositories | `git status --porcelain` | **unchanged** except one documented `--out`/`--force` guard |

**Errors found during the work are recorded, including the one the checks missed.** Five
mistakes were caught by the validation layer. The sixth — a work-directory name missing
the seed, so `rmtree` overwrote each seed and the published 36OU/8KDX structures belonged
to a different seed than their label — **was caught by an external audit**, not by the
checks. The fix added sha256 + provenance + label-match gates at the publishing step and
23 regression tests. One earlier conclusion ("DockQ and interaction recovery disagree")
was **retracted** as a consequence. See
[`docs/reports/hybrid_three_targets/15_VALIDATION_AND_LIMITATIONS.md`](docs/reports/hybrid_three_targets/15_VALIDATION_AND_LIMITATIONS.md) §7.

Verification performed for this public release — including re-rendering every figure from
the corrected structures — is in [`docs/VERIFICATION.md`](docs/VERIFICATION.md).

---

## 8. Limitations

- **No AI model was trained or fine-tuned here.** Boltz-2 and HADDOCK3 are other people's
  software. The boundary between "wrote this" and "ran this tool" is drawn file by file
  in [`docs/CODE_PROVENANCE.md`](docs/CODE_PROVENANCE.md).
- **Structure generation and model selection are separate results.** Co-folding won on
  generation; physics won on selection. Neither statement transfers to the other.
- **The hybrid is not better everywhere.** It lost on 36OU, and its selector failed there
  (14/15). The headline is 2 of 3, not 3 of 3 — and on 7 targets it is 2 of 7
  ([`PP_EXT8/`](PP_EXT8/)), with both wins on targets where co-folding had failed.
- **n = 3 targets in this directory; 7 once the extension is counted.** Still no repeat
  runs with different seeds here. (Re-running the *same* seed is bit-identical — that is
  reproducibility, not replication.) The extension adds 4 targets, a CPU↔GPU paired
  control, and BH-corrected pairwise tests — but **all 4 of its new targets were
  released 1999–2003, inside Boltz-2's training window**, so their 0.93–0.98 co-folding
  scores cannot be read as general performance either.
- **The three methods got different inputs.** Method A received the crystal binding site.
  "Fair comparison" is not a phrase that applies.
- **DockQ is a geometry score, not an affinity.** Nothing here predicts binding strength.
  Neither does the HADDOCK score.
- **Time separation is not leakage control.** 36OU is post-cutoff, but **1BE9 (1998) is
  the same complex**, and Fyn SH3 structures date from the 1990s. Sequence- and
  structure-homology leakage was **not measured**.
- **All three receptors are holo.** MDM2 has **zero** ligand-free X-ray structures in the
  PDB at ≤ 3.0 Å, so an apo condition was impossible for it; the other two were held to
  the same condition for consistency.
- **No comparison to AlphaFold3.** Not installed. So "Boltz-2 is best" is not claimed.
- **14 of 30 evaluated post-cutoff complexes lost peptide residues before scoring**
  (§2). Both the full-set and clean-subset medians are reported.
- **Scoring failures are kept, not hidden.** 6 of 81 complexes failed to score; all
  reasons are in the results CSV.

---

## 9. Installation

Measured environment — the numbers above come from this machine:

| | |
|---|---|
| GPU | NVIDIA RTX 4060 Ti, **8188 MiB**, compute capability 8.9, driver 580.178.04 |
| CPU / RAM | AMD Ryzen 7 7700 (8c/16t) · 30 GiB |
| OS | Ubuntu 24.04.4 LTS |

| Tool | Version | Note |
|---|---|---|
| Python | **3.11.18** | `boltz2` and `mdm2p53-core` envs |
| **Boltz-2** | **2.2.1** | PyTorch 2.15.0+cu132 |
| **HADDOCK3** | **2026.11.0** | `ghcr.io/haddocking/haddock3:latest` |
| **CNS** | **1.3 r9** | built for Linux and mounted — **not in the official image, and not redistributable** |
| **DockQ** | **2.1.3** | official package |
| PLIP / PyMOL | 3.0.1 / 2.5.0 | PyMOL from conda; `/usr/bin/pymol` is broken on Python ≥ 3.12 |
| gemmi / RDKit / numpy | 0.7.5 / 2026.9.2 / 1.26.4 | |

```bash
git clone https://github.com/Nudge92/protein-peptide-hybrid-docking.git
cd protein-peptide-hybrid-docking

# analysis + figures only (no GPU, no docking)
pip install -r requirements.txt

# full prediction environment
conda env create -f configs/env/environment_boltz2.yml      # Boltz-2 2.2.1
conda env create -f configs/env/mdm2p53_env_core.yaml       # DockQ 2.1.3, gemmi

# HADDOCK3: pull the container, then supply your own CNS 1.3 build
docker pull ghcr.io/haddocking/haddock3:latest
# CNS is licensed separately: http://cns-online.org/  (free for academics)
# scripts/physics/haddock3_run.sh mounts it into the container
```

**Input data** is public: every structure comes from RCSB. PDB IDs are in
[`data/benchmark_81_complexes/`](data/benchmark_81_complexes/) and
[`data/hybrid_three_targets/targets.tsv`](data/hybrid_three_targets/targets.tsv); the
collection scripts in [`scripts/preprocessing/`](scripts/preprocessing/) download them
via the RCSB GraphQL API.

---

## 10. Usage

### What runs out of the box

| | |
|---|---|
| ✅ **Verified to run from a clean clone** | `scripts/evaluation/60_plot_figures.py` · `scripts/visualization/render_figures.sh` and the 12 `.pml` scripts it drives |
| ⚠ **Published as run, path-dependent** | every other script. They carry the absolute paths of the machine they ran on and **will not work unedited**. They are published **unmodified on purpose**: they are the record of what produced the results, and rewriting paths in code that cannot be re-executed here would mean shipping untested code. [`docs/PATHS.md`](docs/PATHS.md) lists every path, what it pointed at, and exactly which constants to change to port each script. |

```bash
# regenerate the six performance figures from the result CSVs (no GPU, ~15 s)
python -I scripts/evaluation/60_plot_figures.py

# prove the figure script's consistency checks can actually fail
python -I scripts/evaluation/60_plot_figures.py --self-test

# re-render the 12 structure images with PyMOL (~2 min)
bash scripts/visualization/render_figures.sh /path/to/python-with-pymol
```

### The pipeline as it was run

```bash
# 1. Boltz-2 prediction — 3 seeds x 5 diffusion samples (GPU)
boltz predict configs/boltz2/8kdx.yaml --out_dir <out> --use_msa_server \
      --diffusion_samples 5 --seed 20261128 --output_format mmcif --no_kernels

# 2. convert + the coordinate gate (stops if any atom moved > 0.001 A)
python -I scripts/hybrid/40_boltz_to_haddock.py --cif <model.cif> --out <workdir>

# 3. restraints from the PREDICTION ONLY (no crystal path is passed)
python -I scripts/hybrid/41_make_air_from_prediction.py \
       --pred <model.cif> --out <workdir>/ambig_from_prediction.tbl

# 4. HADDOCK3 refinement
bash scripts/physics/haddock3_run.sh <workdir> configs/haddock3/hybrid_C2b.cfg

# 5. score against the crystal structure
DockQ <prediction.cif> <reference.pdb> --mapping AB:AB --short
```

Full command log with every flag:
[`docs/reports/hybrid_three_targets/16_REPRODUCIBILITY.md`](docs/reports/hybrid_three_targets/16_REPRODUCIBILITY.md).
Run logs as captured: [`results/logs/`](results/logs/).

Seeds: Boltz-2 `20261128, 20261129, 20261130`; RDKit ETKDGv3 `randomSeed = 1`;
HADDOCK3 `randremoval = false` for hybrid arms (the default `true` discards half the
restraints per model, which is sampling noise when you are refining one model).

---

## 11. References

External source code is **not vendored** in this repository — only configuration files,
driver scripts and results.

| | Licence | |
|---|---|---|
| **Boltz-2** 2.2.1 | MIT | Passaro et al. *Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction.* 2025 — https://github.com/jwohlwend/boltz |
| **HADDOCK3** 2026.11.0 | Apache-2.0 | Bonvin lab — https://github.com/haddocking/haddock3 |
| **CNS** 1.3 | separate academic licence | Brünger et al. *Acta Cryst.* D54 (1998) 905 — http://cns-online.org/ |
| **DockQ** 2.1.3 | MIT | Basu & Wallner. *DockQ: A Quality Measure for Protein-Protein Docking Models.* PLoS ONE 11 (2016) e0161879 — https://github.com/bjornwallner/DockQ |
| **PLIP** 3.0.1 | GPL-2.0 | Adasme et al. *Nucleic Acids Res.* 49 (2021) W530 |
| **PyMOL** 2.5.0 | open-source build | https://github.com/schrodinger/pymol-open-source |
| **CAPRI criteria** | — | Lensink et al. *Proteins* 2007 |
| **PDBbind** v2020 | — | http://www.pdbbind.org.cn/ (identifiers only; no affinity values redistributed) |
| **RCSB PDB** | archive files CC0 1.0 | https://www.rcsb.org/ — Berman et al. *Nucleic Acids Res.* 28 (2000) 235 |

### Licensing of this repository

**The [MIT licence](LICENSE) covers only the code written for this project** — the
contents of `scripts/`, `configs/` and `docs/`. It does **not** extend to the external
programs above, which keep their own licences and are not included here, nor to the
PDB-derived data. Coordinates and metadata in `structures/` and `data/` derive from RCSB
PDB archive files, which wwPDB policy places under **CC0 1.0**; attribution to the
original depositors is encouraged. Scope statement: [`NOTICE.md`](NOTICE.md). Full
breakdown, including what is deliberately absent and why:
[`DATA_LICENSE.md`](DATA_LICENSE.md).

---

## 12. Portfolio

```
protein-peptide-hybrid-docking/
├── configs/        HADDOCK3 .cfg, Boltz-2 input YAML, conda environments, DockQ constants
├── data/           curation tables for both experiments (RCSB-derived metadata)
├── scripts/
│   ├── preprocessing/   RCSB collection, clustering, selection (+ upstream copies)
│   ├── physics/         HADDOCK3 input builder and container wrapper
│   ├── ai/              Boltz-2 driver with VRAM polling
│   ├── hybrid/          converter + coordinate gate, restraint generator, batch runner
│   ├── evaluation/      official DockQ driver, scale comparison, confidence, PLIP, figures
│   └── visualization/   PyMOL scripts + render wrapper
├── results/        all result CSVs, long-format graph data, run logs
├── structures/     reference / predicted / refined PDBs (sha256-indexed)
├── figures/        6 performance figures + 12 structure images
├── docs/           research reports (KR), code provenance, path inventory, verification
└── PP_EXT8/        validation extended 3 → 7 targets: its own scripts/results/figures/docs
```

**The validation extension** — [`PP_EXT8/`](PP_EXT8/) re-runs this comparison on 4 more
targets and rescores all **444** models — every arm, not just the hybrid — on a single
official DockQ 2.1.3 scale, adding a rescoring-only arm (**C0**, coordinate change
0.0000 Å on 45 of its 60 models), a CPU↔GPU paired control, and BH-corrected
pairwise tests. It reuses the pipelines above; nothing
new was trained. English summary:
[`PP_EXT8/docs/README_CORE_RESULTS_EN.md`](PP_EXT8/docs/README_CORE_RESULTS_EN.md).

**What was built here, and what was not** —
[`docs/CODE_PROVENANCE.md`](docs/CODE_PROVENANCE.md) draws the line file by file:

> No prediction model was built. What was built is the pipeline that runs the
> predictions, the scorer, the curation, and the validation layer that asks whether the
> numbers can be believed. That layer retracted two of this project's own conclusions —
> which is the result it was for.

Research record as written during the work (Korean, 28 documents):
[`docs/reports/`](docs/reports/) — the index there lists what was published and what was
left out.

AI-assisted development is disclosed in
[`AI_ASSISTED_DEVELOPMENT.md`](AI_ASSISTED_DEVELOPMENT.md).
