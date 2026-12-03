# 16 — Reproducibility: Commands and Settings

실제로 실행한 명령어만 적었다. 돌리지 않은 것은 적지 않았다.

---

## 0. 전제 — 기존 결과를 보호한 조치

`peptide_pipeline/scripts/07c_run_postcutoff.py` 의 출력 경로가 하드코딩이라
`--set` 만 바꿔 돌리면 **기존 평가 CSV를 덮어썼다.** 실험 전에 먼저 고쳤다.

```python
# 추가된 부분
ap.add_argument("--out", default=os.path.join(R, "results", "07_postcutoff_scores.csv"))
ap.add_argument("--force", action="store_true")
...
if os.path.exists(a.out) and not a.force:
    raise SystemExit(f"거부: {a.out} 이 이미 있다. 다른 --out 을 주거나 --force 를 써라.")
```

**양방향 확인**:
- 기존 경로로 실행 → `거부: .../07_postcutoff_scores.csv 이 이미 있다` ✓
- 새 경로로 실행 → 정상 동작 ✓

이 패키지의 모든 생성 스크립트(`42`, `43`)도 같은 거부 규칙을 갖는다.
원본 백업: `configs/07c_BACKUP_before_out_flag.py`

---

## 1. Method B — Boltz-2 예측 (GPU)

```bash
cd /home/nudge/Project/PP_FINAL/hybrid
/home/nudge/miniforge3/envs/boltz2/bin/python -I scripts/42_predict_targets.py \
    --targets work/targets.tsv \
    --work    work/boltz \
    --out     results/42_boltz_runs.csv
```

내부에서 표적·시드마다 실행된 명령:

```bash
boltz predict <target>.yaml --out_dir <out> --use_msa_server \
      --diffusion_samples 5 --seed <20261128|20261129|20261130> \
      --output_format mmcif --no_kernels
```

- 시드 3개 × 확산 샘플 5개 = **표적당 15모델** (기존 MDM2–p53 프로토콜과 동일)
- 피크 VRAM은 `nvidia-smi --query-compute-apps=used_memory` 를 1초 간격 폴링해 기록
- 결과: `raw_results/42_boltz_runs.csv`

## 2. Method B 채점 — 공식 DockQ

```bash
DockQ <prediction.cif> <reference.pdb> --mapping AB:AB --short
```

참조 구조는 먼저 정규화했다 (`scripts/42b_make_references.py` 에 해당하는 인라인 단계):
최고 점유율 배좌만 남기고, 리간드·물·수소를 빼고, 사슬을 **A(수용체)/B(펩타이드)**로 통일.

## 3. Method A — HADDOCK3 물리 도킹 (CPU)

입력 생성:
```bash
python -I scripts/44_make_methodA_inputs.py \
    --reference work/refs/<code>_reference.pdb \
    --pep-seq   <PEPTIDE SEQUENCE> \
    --out       work/methodA_<code>
```
- 수용체: 결정구조 수용체 사슬 (**holo**)
- 펩타이드: RDKit ETKDGv3 + MMFF, **서열에서만** 생성
- 제약: **결정구조 계면 잔기** → `binding-site-guided`, blind 아님

실행:
```bash
/home/nudge/Project/elix/mdm2p53/scripts/haddock/haddock3_run.sh \
    work/methodA_<code> methodA.cfg
```

설정(`configs/methodA.cfg`): `topoaa → rigidbody(sampling=200) → caprieval →
seletop(20) → flexref → caprieval → emref → caprieval`

MDM2–p53은 **기존 결과를 재사용**했다 (재실행하지 않음):
`~/Project/elix/mdm2p53/results/work/dev/p2_peptide/haddock/unbound_extended/run`

## 4. Method C — Hybrid

```bash
python -I scripts/43_hybrid_batch.py \
    --target    <code> \
    --models    <모든 Boltz-2 *_model_*.cif> \
    --reference work/refs/<code>_reference.pdb \
    --work      work/hybrid_<code> \
    --out       results/44_hybrid_<code>.csv \
    --arms      C1 C2b
```

모델마다 내부에서:
```bash
# H1/H2 — 변환 + 좌표 보존 검증 (실패 시 중단)
python -I scripts/40_boltz_to_haddock.py --cif <model.cif> --out <wd>

# C2b 제약 — 예측에서만 유도 (결정구조 경로를 넘기지 않는다)
python -I scripts/41_make_air_from_prediction.py \
       --pred <model.cif> --out <wd>/ambig_from_prediction.tbl

# HADDOCK3
haddock3_run.sh <wd> C1.cfg      # topoaa -> emref
haddock3_run.sh <wd> C2b.cfg     # topoaa -> flexref -> emref
```

C2a 대조군(제약 없음)은 표적당 3모델에만 돌렸다:
```bash
python -I scripts/43_hybrid_batch.py --target <code>_C2actrl --arms C2a ...
```

## 5. 비교 분석

```bash
python -I scripts/47_compare_methods.py
```
- A/B/C 전 모델을 한 표로
- top-ranked(사용 가능) vs best-of-N(**오라클**) 분리
- B→C 짝지은 비교는 **절대 파일 경로**로 모델을 식별

## 6. 시드와 난수

| 요소 | 값 |
|---|---|
| Boltz-2 시드 | **20261128, 20261129, 20261130** (기록됨) |
| Boltz-2 확산 샘플 | 5 |
| HADDOCK3 `iniseed` | 설정 파일 기본값 (`configs/*.cfg` 에 기록) |
| RDKit ETKDGv3 | `randomSeed = 1` (실패 시 2, 3으로 재시도) |
| `randremoval` (hybrid) | **false** (모델 1개 정제에 무작위 제약 제거는 잡음) |

## 7. 실행하지 않은 것

- 새 모델 학습 · fine-tuning
- 81개 복합체 전체 재계산
- 추가 표적 선정
- 새로운 알고리즘 도입
- 동시 다중 GPU 실행
- 최종 PPT 제작

## 8. 환경 재현

```bash
conda env create -f configs/environment.yml     # boltz2 env
# HADDOCK3: docker + 직접 빌드한 CNS 1.3 (configs/haddock3_run.sh 주석 참조)
```
버전 전체는 `02_HARDWARE_AND_ENVIRONMENT.md`.
