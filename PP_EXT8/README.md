# PP_EXT8 — protein–peptide hybrid docking, validation extended from 3 targets to 7

Extension of [`protein-peptide-hybrid-docking`](https://github.com/Nudge92/protein-peptide-hybrid-docking).
**No model was trained or developed here.** The existing Boltz-2 2.2.1 and HADDOCK3 2026.11.0
pipelines were reused; what changed is the validation design.

> **The hybrid helps in 2 of 7 targets — and in both, AI co-folding had failed.**
> Where Boltz-2 collapsed, physical rescoring recovered **+0.504** and **+0.173** DockQ.
> Where Boltz-2 already scored ≥ 0.83, the hybrid cost DockQ on **all five** targets
> (median over those five targets −0.019; median over all seven targets −0.016 —
> two different quantities, the second dragged up by the two rescues).
> A hybrid is a safety net, not a performance upgrade.
>
> All four new targets were released **1999–2003**, before Boltz-2's training cutoff;
> their 0.93–0.98 Method B scores cannot be read as general performance.

| | |
|---|---|
| Targets | 7 (3 existing + 1D4T, 1EVH, 1PQ1, 1QJB) · 1EG3 not run, reason recorded |
| Models scored | **444**, all with official DockQ 2.1.3, mapping `AB:AB` verified per model |
| New arm | **C0** — rescoring whose coordinate change is a measured **0.0000 Å on 45 of 60 models**; the exception is 1QJB, whose phosphoserine forces a topology rebuild (0.27–0.39 Å), reported as a limitation |
| Reports | `docs/` — 9 in Korean + `README_CORE_RESULTS_EN.md` in English |

## Start here

| | |
|---|---|
| English core results, for the public README | [`docs/README_CORE_RESULTS_EN.md`](docs/README_CORE_RESULTS_EN.md) |
| 총괄 요약 | [`docs/00_EXECUTIVE_SUMMARY.md`](docs/00_EXECUTIVE_SUMMARY.md) |
| 명세 6개 질문의 답 | [`docs/04_METHOD_COMPARISON.md`](docs/04_METHOD_COMPARISON.md) |
| 한계·검증 장치 전문 | [`docs/07_VALIDATION_AND_LIMITATIONS.md`](docs/07_VALIDATION_AND_LIMITATIONS.md) |

## Layout

```
scripts/   10 predict · 13-15 accelerator & reproducibility controls
           30 unified DockQ · 31-32 audit and provenance recovery of the existing study
           40 analyse · 41 status · 42 conformation · 43 pairwise tests
           50 figures · 51 structure images · 60 verify originals · 70 phase-10 inspection
configs/   the Boltz-2 YAML and HADDOCK3 cfg actually used
results/   14 CSVs
figures/   8 figures + figures/data/ (source rows for every one) + structures/ (7 images)
docs/      the reports
```

Not shipped: `work/` (HADDOCK scratch), `external/` (a CNS 1.3 source tree — distributed
through its own registration, not ours to redistribute), `logs/`.

## Reproduce the analysis from the scored models

```bash
PY=.../envs/mdm2p53-core/bin/python
$PY -I scripts/30_unified_dockq.py --out results/all_model_metrics.csv \
                                   --inventory-out results/model_inventory.csv
$PY -I scripts/41_execution_status.py
$PY -I scripts/42_peptide_conformation.py
$PY -I scripts/40_analyse.py
$PY -I scripts/43_pairwise_tests.py
$PY -I scripts/50_figures.py --self-test   # negative control: MUST report the planted error
$PY -I scripts/50_figures.py
$PY -I scripts/51_structure_images.py --targets mdm2p53 36ou 8kdx 1d4t 1evh 1pq1 1qjb
$PY -I scripts/70_phase10_inspection.py
```

`70_phase10_inspection.py` is the gate: it re-derives every headline number in the
documents from the CSVs, re-runs the figure checker's negative control, re-runs the
secret scanner's positive control, and refuses to pass if any of them is silent.
