#!/usr/bin/env bash
# Remaining Method A + hybrid runs, in sequence (each uses 4 cores).
set -u
H=/home/nudge/Project/PP_FINAL/hybrid
PY=/home/nudge/miniforge3/envs/mdm2p53-core/bin/python
HAD=/home/nudge/Project/elix/mdm2p53/scripts/haddock/haddock3_run.sh
cd "$H"

# NOTE: an earlier version waited with `pgrep -f "43_hybrid_batch.py --target 36ou"`.
# That matched THIS session's own shell, whose command line contained the same text,
# so the wait never ended. Wait on the produced artefact instead.
until [ -s results/44_hybrid_36ou.csv ]; do sleep 10; done
echo "[$(date +%T)] 36ou hybrid done ($(wc -l < results/44_hybrid_36ou.csv) rows)"

# --- Method A for the two new targets
for code in 36ou 8kdx; do
  cp work/methodA_template.cfg work/methodA_$code/methodA.cfg
  echo "[$(date +%T)] Method A: $code"
  /usr/bin/time -f "%e s wall, %M KB maxRSS" $HAD "$H/work/methodA_$code" methodA.cfg \
      > logs/45_methodA_$code.log 2>&1
  echo "[$(date +%T)]   rc=$? ; caprieval dirs: $(ls -d work/methodA_$code/run_A/*caprieval* 2>/dev/null | wc -l)"
done

# --- hybrid for 8kdx
echo "[$(date +%T)] hybrid 8kdx"
$PY -I scripts/43_hybrid_batch.py --target 8kdx \
   --models $(find work/boltz -name "8kdx_model_*.cif" | sort | tr '\n' ' ') \
   --reference work/refs/8kdx_reference.pdb \
   --work work/hybrid_8kdx --out results/44_hybrid_8kdx.csv --arms C1 C2b \
   > logs/44_hybrid_8kdx.log 2>&1
echo "[$(date +%T)]   rc=$?"

# --- hybrid for mdm2p53 (reuse the existing 15 models)
echo "[$(date +%T)] hybrid mdm2p53"
$PY -I scripts/43_hybrid_batch.py --target mdm2p53 \
   --models $(find /home/nudge/Project/elix/mdm2p53/results/work/dev/p1/boltz/msa_seed2026113{0,} \
               /home/nudge/Project/elix/mdm2p53/results/work/dev/p1/boltz/msa_seed20261128 \
               /home/nudge/Project/elix/mdm2p53/results/work/dev/p1/boltz/msa_seed20261129 \
               -name "mdm2_p53_model_*.cif" 2>/dev/null | sort -u | tr '\n' ' ') \
   --reference /home/nudge/Project/elix/mdm2p53/results/work/dev/p1/natives/native_1YCR_AB.pdb \
   --work work/hybrid_mdm2p53 --out results/44_hybrid_mdm2p53.csv --arms C1 C2b \
   > logs/44_hybrid_mdm2p53.log 2>&1
echo "[$(date +%T)]   rc=$?"

# --- C2a control (no restraints) on 3 models per target
echo "[$(date +%T)] C2a control"
for code in 36ou 8kdx; do
  $PY -I scripts/43_hybrid_batch.py --target ${code}_C2actrl \
     --models $(find work/boltz -name "${code}_model_*.cif" | sort | head -3 | tr '\n' ' ') \
     --reference work/refs/${code}_reference.pdb \
     --work work/c2a_$code --out results/46_c2a_control_$code.csv --arms C2a \
     >> logs/46_c2a_control.log 2>&1
done
echo "[$(date +%T)] ALL DONE"
