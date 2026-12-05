#!/usr/bin/env bash
# All HADDOCK-side work for the extension, in sequence.
#
# Method A uses the published scripts/physics config unchanged and the STOCK CNS
# build, so it is produced under exactly the conditions the existing study used.
# C1/C2b use the published scripts/hybrid/43_hybrid_batch.py unchanged (its paths
# are all arguments) and the stock CNS build.
# C0 uses the patched CNS build (MAXCP) because emscoring needs it.
#
# Waiting is done on produced artefacts, never on pgrep: a pgrep -f pattern
# matches this script's own command line.
set -u
E=/home/nudge/Project/PP_EXT8
PY=/home/nudge/miniforge3/envs/mdm2p53-core/bin/python
HAD_STOCK=/home/nudge/Project/elix/mdm2p53/scripts/haddock/haddock3_run.sh
HYBRID=/home/nudge/Project/ppd-github/scripts/hybrid/43_hybrid_batch.py
cd "$E"

models_of () {  # 15 cif paths for a target, or nothing
  find work/boltz/$1_seed* -name "$1_model_*.cif" 2>/dev/null | sort
}

wait_for_models () {  # $1 target
  local n
  while true; do
    n=$(models_of "$1" | wc -l)
    [ "$n" -ge 15 ] && break
    sleep 20
  done
  echo "[$(date +%T)] $1: $n models present"
}

# ---------- Method A (physics docking from sequence) ----------
for t in 1evh 1pq1 1d4t; do
  if [ -d "work/methodA_$t" ] && [ ! -d "work/methodA_$t/run_A" ]; then
    echo "[$(date +%T)] Method A: $t"
    /usr/bin/time -f "%e s wall, %M KB maxRSS" \
      $HAD_STOCK "$E/work/methodA_$t" methodA.cfg > logs/20_methodA_$t.log 2>&1
    echo "[$(date +%T)]   rc=$? caprieval dirs: $(ls -d work/methodA_$t/run_A/*caprieval* 2>/dev/null | wc -l)"
  fi
done

# ---------- hybrid C1/C2b and rescoring C0, per target ----------
for t in 1d4t 1evh 1pq1 1qjb; do
  wait_for_models "$t"
  MODELS=$(models_of "$t" | tr '\n' ' ')
  if [ ! -s "results/21_hybrid_$t.csv" ]; then
    echo "[$(date +%T)] hybrid C1/C2b: $t"
    $PY -I "$HYBRID" --target "$t" --models $MODELS \
        --reference "work/refs/${t}_reference.pdb" \
        --work "work/hybrid_$t" --out "results/21_hybrid_$t.csv" --arms C1 C2b \
        > logs/21_hybrid_$t.log 2>&1
    echo "[$(date +%T)]   rc=$? rows=$(wc -l < results/21_hybrid_$t.csv 2>/dev/null)"
  fi
  if [ ! -s "results/22_rescore_c0_$t.csv" ]; then
    echo "[$(date +%T)] rescoring C0: $t"
    $PY -I scripts/21_rescore_c0.py --target "$t" --models $MODELS \
        --reference "work/refs/${t}_reference.pdb" \
        --work "work/c0_$t" --out "results/22_rescore_c0_$t.csv" \
        > logs/22_c0_$t.log 2>&1
    echo "[$(date +%T)]   rc=$? rows=$(wc -l < results/22_rescore_c0_$t.csv 2>/dev/null)"
  fi
done
echo "[$(date +%T)] HADDOCK QUEUE DONE"
