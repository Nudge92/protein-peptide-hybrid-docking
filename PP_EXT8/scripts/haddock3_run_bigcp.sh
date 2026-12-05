#!/usr/bin/env bash
# HADDOCK3 wrapper that mounts the LOCALLY REBUILT CNS with a larger MAXCP.
#
# Why a second CNS build exists:
#   HADDOCK3's [emscoring] module reads the full parameter set and aborts on the
#   stock CNS 1.3 r9 build with
#       %PARRDR error encountered: exceeded MAXCP (PARAM) parameter
#   MAXCP is a COMPILE-TIME array bound (source/param.inc, "Maximum number of
#   dihedral parameters"), 8000 in the stock source.  This build raises MAXCP,
#   MAXCB and MAXCI to 30000 and changes nothing else.
#
#   The stock build in elix/mdm2p53/external is left in place and still produces
#   every C1/C2b/Method-A number, so the refinement arms are unaffected.
#
# Usage: haddock3_run_bigcp.sh <work dir> <config file name>
set -euo pipefail
WORK=$(cd "$1" && pwd)
CFG="$2"
CNS_TREE=/home/nudge/Project/PP_EXT8/external/cns_v1.3_r9_bigcp
CNS=$(ls "$CNS_TREE"/intel-x86_64bit-linux/source/cns_solve-*.exe 2>/dev/null | head -1)
if [ -z "${CNS:-}" ]; then
  echo "patched CNS binary not found under $CNS_TREE" >&2
  exit 2
fi
IMG=${HADDOCK3_IMAGE:-ghcr.io/haddocking/haddock3:latest}
CNS_IN_IMG=/usr/local/lib/python3.14/site-packages/haddock/cns/bin/x86_64-linux.bin
exec docker run --rm \
  -v "$WORK":/data -w /data \
  -v "$CNS":"$CNS_IN_IMG":ro \
  -u "$(id -u):$(id -g)" \
  "$IMG" "$CFG"
