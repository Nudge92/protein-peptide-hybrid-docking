# Scope of the licence

The [MIT licence](LICENSE) applies **only to the code and documentation written for this
project**: the contents of `scripts/`, `configs/` and `docs/`.

## It does not apply to

| | |
|---|---|
| **The external programs this project runs** — Boltz-2, HADDOCK3, CNS, DockQ, PLIP, PyMOL | None is included here; each keeps its own licence. See [`DATA_LICENSE.md`](DATA_LICENSE.md) §3 and README §11. **CNS 1.3 is not redistributable** and must be obtained from http://cns-online.org/ . |
| **Structural data and metadata** in `structures/` and `data/` | Derived from RCSB PDB archive entries. Per wwPDB policy those archive files are available under the **CC0 1.0 Universal Public Domain Dedication**; attribution to the original depositors is encouraged. See [`DATA_LICENSE.md`](DATA_LICENSE.md) §1. |
| **Model weights, container images, third-party source trees** | None is stored in this repository. |

## Verified

No file published here carries a third-party copyright, Apache, GPL or BSD header; all
source files under `scripts/` — including `scripts/preprocessing/upstream_copies/`,
which are copies of the author's own files from the source projects — were written by
the repository author.

Predicted coordinates (Boltz-2 and HADDOCK3 output) in `structures/` were generated in
this project and are released under the same MIT terms as the code.
