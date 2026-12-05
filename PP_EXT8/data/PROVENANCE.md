# Data provenance and licence

| What | Source | Licence |
|---|---|---|
| `raw/{1D4T,1EG3,1EVH,1PQ1,1QJB}.{cif,pdb,_entry.json}` | RCSB PDB, downloaded 2026-11-30 | PDB data are released to the public domain (**CC0 1.0**). Cite the primary publication of each entry. |
| `control_raw/{36OU,8KDX}.cif` | RCSB PDB — the existing study's targets, re-downloaded for the accelerator control | CC0 1.0 |
| `targets_new.tsv`, `targets_accel_control.tsv` | written here from the files above | this repository's licence |
| MSAs used by Boltz-2 | generated at run time by the **ColabFold MSA server** (`--use_msa_server`) | not redistributed here; the per-run md5 of each MSA is recorded in `results/10_boltz_runs_*.csv` so a rerun can be checked for drift |

Deliberately **not** in this tree:

| | Why |
|---|---|
| `external/cns_v1.3_r9_bigcp/` (1.48 GiB) | CNS 1.3 is distributed only through its own registration at `cns-online.org`. It is not ours to redistribute. The only change made to it is `MAXCP 8000 → 80000` in `source/param.inc`, which is one line and is documented in `configs/haddock3/hybrid_C0_rescoring.cfg`. |
| `work/` (0.41 GiB) | HADDOCK3 and Boltz-2 scratch. Every number that matters has been lifted into `results/`. |
| `logs/` | run logs; kept locally as evidence, not needed to reproduce. |

Release dates matter for reading the results and are recorded per target in
`results/target_manifest.csv` (`release_date`, `released_before_boltz2_cutoff`).
**All four new targets were released 1999–2003**, before Boltz-2's training cutoff.
