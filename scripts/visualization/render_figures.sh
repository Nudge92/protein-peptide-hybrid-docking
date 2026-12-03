#!/usr/bin/env bash
# Re-render every structure figure from the structures in this repository.
#
# The .pml scripts are published exactly as they ran, so they expect the layout
# of the original package: `pymol_scripts/00_common.pml` and `structures/...`
# relative to the working directory, output into `figures_out/` or `figures/`.
# This wrapper creates that layout with symlinks, runs PyMOL, then removes them.
#
# Usage:  bash scripts/visualization/render_figures.sh [path/to/python-with-pymol]
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY="${1:-python}"
cd "$ROOT"

if ! "$PY" -c "import pymol" 2>/dev/null; then
    echo "error: '$PY' has no pymol module." >&2
    echo "       conda install -c conda-forge pymol-open-source=2.5" >&2
    echo "       then: bash $0 /path/to/that/env/bin/python" >&2
    exit 1
fi

cleanup() { rm -f "$ROOT/pymol_scripts" "$ROOT/figures_out"; }
trap cleanup EXIT

mkdir -p figures/structures
ln -sfn scripts/visualization pymol_scripts
ln -sfn figures/structures    figures_out

# Renders all 12 published figures. (An unfinished 11_three_methods.pml template
# existed in the working package and was NOT published: its input directory was
# never populated, so it cannot run.)
for f in scripts/visualization/benchmark/*.pml \
         scripts/visualization/hybrid/10_hybrid_before_after_{36ou,8kdx,mdm2p53}.pml; do
    echo "rendering $(basename "$f")"
    "$PY" -m pymol -cq "$f" >/dev/null
done

# the hybrid scripts write to figures/, the benchmark ones to figures_out/
mv -f figures/10_hybrid_before_after_*.png figures/structures/ 2>/dev/null || true

echo "done -> figures/structures/"
ls -1 figures/structures/
