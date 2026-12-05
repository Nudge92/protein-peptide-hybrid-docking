# Core results, in English — for the public README

Drop-in text for `protein-peptide-hybrid-docking/README.md`.
Every number below is in `PP_EXT8/results/`; nothing here is estimated or carried over
from the three-target study without being re-measured.

---

## Core result (replaces the current "Core result" block)

> **The hybrid helps in 2 of 7 targets — and in both of them, AI co-folding had failed.**
>
> Extending the hybrid arm from 3 targets to 7 and re-scoring all **444 models with one
> official DockQ 2.1.3** does not overturn the original finding: the gain still comes from
> **ranking**, not from geometry. What it adds is the boundary. Where Boltz-2 collapsed,
> the HADDOCK score recovered **+0.504 DockQ** (Fyn SH3–tau, 0.176 → 0.680) and
> **+0.173** (MDM2–p53, 0.676 → 0.849). Where Boltz-2 already scored ≥ 0.83, the hybrid
> **cost DockQ on all five targets** — median over those five targets −0.019;
> median over all seven targets −0.016, dragged up by the two rescues. Two different
> quantities; the ≥ 0.83 claim is the first one.
>
> **A hybrid is a safety net, not a performance upgrade.**

## Top-ranked DockQ, one scoring implementation for every arm

DockQ of the model each method picked **with its own score**. No reference structure is
used to choose a model; `best-of-N` is an oracle and is reported separately.

| Target | PDB | **A** physics | **B** AI co-folding | **C0** rescoring only | **C1** hybrid | **C2b** hybrid |
|---|---|---|---|---|---|---|
| MDM2–p53 | 1YCR | 0.220 | 0.676 | — | **0.849** | 0.835 |
| PSD-95 PDZ3–CRIPT | 36OU | 0.244 | **0.834** | — | 0.815 | 0.811 |
| Fyn SH3–tau | 8KDX | 0.180 | 0.176 | — | 0.680 | **0.692** |
| SAP SH2–SLAM | 1D4T | 0.205 | 0.980 | **0.984** | 0.964 | 0.896 |
| Mena EVH1–ActA | 1EVH | 0.707 | 0.947 | **0.964** | 0.904 | 0.904 |
| Bcl-xL–Bim | 1PQ1 | 0.138 | 0.940 | **0.968** | 0.936 | 0.911 |
| 14-3-3–phosphopeptide | 1QJB | not run | **0.934** | 0.913 | 0.915 | 0.909 |

All 444 models scored with **official DockQ 2.1.3**, chain mapping `AB:AB` verified per
model. HADDOCK3's own `caprieval` numbers are never mixed into this table.

## Three findings worth the extension

### 1. Physical rescoring pays, and it is free

**C0** is a new arm that rescores Boltz-2's 15 poses with HADDOCK energy and **moves no
atoms**. That is measured, not asserted: across 45 models of 1D4T, 1EVH and 1PQ1 the
topology step displaces coordinates by **exactly 0.0000 Å**, and ΔDockQ is exactly 0.

| Target | ipTM's pick | physics' pick | gain |
|---|---|---|---|
| 1D4T | 0.980 | 0.984 | **+0.004** |
| 1EVH | 0.947 | 0.964 | **+0.017** |
| 1PQ1 | 0.940 | 0.968 | **+0.028** |
| 8KDX *(existing)* | 0.176 | 0.650 | **+0.474** |
| MDM2–p53 *(existing)* | 0.702 | 0.835 | **+0.133** |

No gain is negative on the new targets, and nothing can be lost: the structure is untouched.
Cost: **9.8 s per model** on CPU.

### 2. Physical refinement makes structures worse

Per input model, with the same ±0.01 dead band the original study used:

| Comparison | model pairs | better | same | **worse** | median Δ | BH-adjusted p |
|---|---|---|---|---|---|---|
| **C1 − B** | 77 | 14 | 18 | **45** | **−0.014** | 2e-5 |
| **C2b − B** | 76 | 10 | 9 | **57** | **−0.032** | <1e-5 |

The reason is a ceiling. Across all 77 pairs, ρ(input DockQ, ΔDockQ) = **−0.549**
(p = 2.4e-7): the better the input, the more refinement takes away. Adding
prediction-derived AIR restraints and flexible refinement (**C2b**) makes it worse, not
better — 75 % of its models lose DockQ.

### 3. Confidence tells you which target is easy, not which model is right

| Scope | Result |
|---|---|
| Between complexes (7 targets) | ρ = **+0.714**, p = 0.071 |
| Within one complex (15 models) | ρ ranges −0.55 … +0.74; only 2 of 7 reach p < 0.05, with opposite signs |

The within-complex correlations are measured over DockQ ranges of 0.017–0.056 — the width
of the dead band. The one target with a wide range, 8KDX (0.475), gives ρ = **−0.55**:
there, higher ipTM meant *worse* structures, and ipTM's top pick scored 0.176 when a 0.650
model sat in the same 15.

## What this benchmark cannot tell you

1. **All four new targets were released in 1999–2003**, before Boltz-2's training cutoff.
   Method B scoring 0.934–0.980 on them cannot be read as evidence that co-folding solves
   protein–peptide complexes; memorisation is not excluded. The extension measures what
   happens when physical refinement is applied to inputs that are already at the ceiling.
   **Targets released after the cutoff are the first thing this study needs.**
2. **n = 7 cannot support a significance claim.** With 7 targets, even if every one moved
   the same way, the smallest attainable two-sided sign-test p is 0.0156. No selection-level
   comparison survives BH correction (all p ≥ 0.375). *Not significant* is not *no difference*.
3. **1QJB ran on CPU**, because its 14-3-3 dimer does not fit in 8 GiB of VRAM at any
   diffusion-sample count. A paired CPU/GPU control over 45 models shows the accelerator is
   worth **+0.0486 DockQ** on its own (GPU higher in 42/45, sign test p = 1.1e-10) against a
   noise floor of **exactly zero** (same-accelerator reruns are bit-identical, 5/5, including
   across a reboot). 1QJB's Method B number is therefore not on the same footing as the
   other six, by more than four times the dead band.
4. **1EG3 was not run.** Its deposited structure contains no β-dystroglycan peptide chain —
   only the receptor and 266 waters. It was not silently swapped for another PDB entry;
   1EG4 is the fix and is recorded as future work.
5. **1QJB has no Method A.** HADDOCK3 `rigidbody` cannot build a topology for the
   phosphoserine. The residue was not mutated to serine to make the run succeed.
6. **C0 is not a pure rescoring for 1QJB.** Its topology step rebuilds the SEP-containing
   structure by 0.34–0.39 Å before scoring (largest displacement: SEP 5, 1.396 Å). This is
   reported rather than claimed as a completed identical-scoring condition.
7. **Only 6–7 of 15 hybrid structures survive from the original three-target study**
   (a work-directory tag collision predating the 2026-12-02 fix). Their input seeds were
   recovered by atom-level matching, 20/20, with a worst deviation of 0.000500 Å against a
   runner-up 10.5–31.9 Å away. One input per target was found to be **recorded twice** under
   two directory names; per-model tallies were corrected.

## Reproducing

| | |
|---|---|
| Boltz-2 | 2.2.1 · `--use_msa_server --output_format mmcif --no_kernels --num_workers 0` |
| Sampling | seeds 20261128 / 20261129 / 20261130 × 5 diffusion samples = 15 models |
| HADDOCK3 | 2026.11.0 + CNS 1.3 r9 (rebuilt with `MAXCP = 80000` for the merged-complex C0 input) |
| A | `topoaa → rigidbody(200) → caprieval → seletop(20) → flexref → emref → caprieval` |
| C0 | `topoaa → emscoring(nemsteps = 0) → caprieval` |
| C1 | `topoaa → emref`, no restraints |
| C2b | `topoaa → flexref → emref` with AIR derived **from the prediction**; the crystal contacts are never read |
| Evaluation | DockQ 2.1.3, `--mapping AB:AB`, 444/444 scored |
| Hardware | Ryzen 7 7700 (16 threads) · 30 GiB RAM · RTX 4060 Ti 8 GiB (sm_89) |

Boltz-2 exits with status 0 after an out-of-memory failure, so a run counts as complete
only when `n_models == diffusion_samples`. That gate is what caught 1QJB.
