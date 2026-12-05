# Data and software licensing

The MIT licence in `LICENSE` covers **only the code written for this project**
(`scripts/`, `configs/`, `docs/`) — see [`NOTICE.md`](NOTICE.md). The data and the
external programs have their own terms, listed here.

## 1. Structures and metadata — RCSB PDB

Every coordinate file in `structures/` and every curation table in `data/` derives from
public RCSB PDB entries.

RCSB PDB's usage policy (https://www.rcsb.org/pages/usage-policy, checked 2026-12-03)
states that per wwPDB policy, *"data files contained in the PDB archive are available
under the CC0 1.0 Universal (CC0 1.0) Public Domain Dedication"*, and that users are
**encouraged** — not required — to attribute the original depositors. They are
redistributed here in processed form: alternative conformations resolved to the
highest-occupancy one, ligands, waters and hydrogens stripped, chains renamed to
A (receptor) / B (peptide).
The processing is described in
`docs/reports/hybrid_three_targets/05_EXPERIMENTAL_DESIGN.md` §6.

Entries used: the 81 PDB IDs in
`results/benchmark_81_complexes/20_dockq_three_scales.csv`, plus `1YCR`, `36OU`,
`8KDX`, `4HFZ`; and, for the validation extension in `PP_EXT8/`, `1D4T`, `1EG3`,
`1EVH`, `1PQ1`, `1QJB` (`PP_EXT8/data/raw/`, downloaded unmodified — per-file sha256 and
retrieval dates in [`PP_EXT8/data/PROVENANCE.md`](PP_EXT8/data/PROVENANCE.md)), plus
`36OU` and `8KDX` again in `PP_EXT8/data/control_raw/`. Please cite the original
structure depositions if you use them, and the archive itself:

> H.M. Berman, J. Westbrook, Z. Feng, G. Gilliland, T.N. Bhat, H. Weissig,
> I.N. Shindyalov, P.E. Bourne. *The Protein Data Bank.* Nucleic Acids Research 28
> (2000) 235–242. https://doi.org/10.1093/nar/28.1.235

The `set49` membership list came from the **PDBbind v2020 general PL index**. Only PDB
identifiers were taken from it; no PDBbind affinity values are redistributed here.

## 2. Predicted structures

The Boltz-2 and HADDOCK3 output coordinates in `structures/` were generated in this
project and are released under the same MIT terms as the code.

## 3. External programs — not included

| Program | Licence | Status here |
|---|---|---|
| **Boltz-2** | MIT (https://github.com/jwohlwend/boltz) | **not vendored.** Install it yourself. No weights in this repository. |
| **HADDOCK3** | Apache-2.0 (https://github.com/haddocking/haddock3) | **not vendored.** Pull the official container. |
| **CNS 1.3** | separate academic licence, http://cns-online.org/ | **not included and not redistributable.** HADDOCK3 needs it; the official HADDOCK3 image ships without it for this reason. Request your own licence and build. |
| **DockQ 2.1.3** | MIT (https://github.com/bjornwallner/DockQ) | **not vendored.** `configs/dockq_2.1.3_constants.txt` quotes the threshold constants the evaluation depends on, so the scoring conditions are readable without installing it. |
| **PLIP 3.0.1** | GPL-2.0 | **not vendored.** Called as an external binary. |
| **PyMOL 2.5.0** | open-source build, Python licence | **not vendored.** |

The extension in `PP_EXT8/` adds no new external program. Its HADDOCK3 runs needed CNS 1.3
rebuilt with a larger `MAXCP`; that source tree is **not** in this repository, for the
reason in the CNS row above — `PP_EXT8/results/90_cns_rebuild_incident.csv` records what
was changed so the build is reproducible from your own licensed copy.

No model weights, container images or third-party source trees are stored in this
repository.
