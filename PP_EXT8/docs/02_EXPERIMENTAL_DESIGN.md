# 02 — 실험 설계 (Phase 3 · 4)

원칙: **기존 3표적에서 쓴 설정을 먼저 재사용한다.** 바꾼 것은 두 가지뿐이고 둘 다 강제된
것이며, 아래에 증거와 함께 적는다. 기존 결과·기존 계산 조건은 하나도 바꾸지 않았다.

---

## 1. 다섯 개의 arm

| arm | 하는 일 | 구조를 바꾸는가 | 순위를 다시 매기는가 | 설정 출처 |
|---|---|---|---|---|
| **A** physics | HADDOCK3 rigid(200) → seletop(20) → flexref → emref | ✅ | ✅ HADDOCK score | 기존 `configs/haddock3/methodA.cfg` 그대로 |
| **B** AI | Boltz-2 co-folding, 3 seed × 5 sample = 15 모델 | — (생성) | ✅ ipTM | 기존 `42_predict_targets.py` 프로토콜 |
| **C0** rescoring | topoaa → **emscoring (nemsteps=0)** → caprieval | ❌ **측정으로 확인** | ✅ HADDOCK score | **이번에 새로 설계** |
| **C1** hybrid EM | topoaa → emref(200), 제약 없음 | ✅ | ✅ HADDOCK score | 기존 `hybrid_C1.cfg` 그대로 |
| **C2b** hybrid flex | topoaa → flexref + emref, **예측에서 유도한 AIR** | ✅ | ✅ HADDOCK score | 기존 `hybrid_C2b.cfg` 그대로 |

C1/C2b는 기존 `scripts/hybrid/43_hybrid_batch.py` 를 **한 줄도 고치지 않고** 호출했다
(이 스크립트는 경로를 전부 인자로 받는다). 따라서 신규 표적의 C1/C2b는 기존 3표적과
같은 코드·같은 설정·같은 CNS 빌드로 생산됐다.

### 정답 구조가 들어가지 않는다는 보증
- **C2b의 AIR는 정제 대상 예측 구조 자체에서 만든다**(`41_make_air_from_prediction.py`).
  참조/결정 구조를 읽지 않으며, 그 사실이 생성된 `.tbl` 헤더에 기록된다.
- **참조는 caprieval 채점에만 들어간다.**
- **Method A는 예외다.** AIR를 결정 구조의 계면 잔기에서 만들므로 blind docking이 아니라
  **결합 부위 유도(binding-site-guided) 도킹**이다. 기존 연구와 동일한 조건이며, 이 비대칭을
  모든 비교에 명시한다.

---

## 2. ★ 강제된 변경 1 — 가속기: Boltz-2를 CPU로 먼저, 그 뒤 GPU로 다시 돌렸다

이 절은 계획이 아니라 **실제로 일어난 순서**를 적는다.

### 2.1 1차 실행 (2026-12-04~05): GPU 사용 불가 → CPU

적재된 NVIDIA 커널 모듈과 설치된 유저스페이스 드라이버가 어긋나 있었다.

```
/sys/module/nvidia/version  : 580.178.04              (적재된 커널 모듈)
libnvidia-ml.so.580.196.07  : 580.196.07              (설치된 라이브러리)
nvidia-smi                  : Failed to initialize NVML: Driver/library version mismatch
torch.cuda                  : Error 804 forward compatibility was attempted on non supported HW
lsmod                       : nvidia_drm 참조 19건, nvidia_modeset 29건
                              (디스플레이가 쓰는 중 → 모듈 재적재 불가)
sudo -n                     : 암호 필요
```

모듈만 다시 올리는 길이 막혀 있었으므로 **root 권한과 재부팅**이 필요했다. 사용자 머신을
임의로 재부팅하지 않고, `--accelerator cpu` 로 신규 4표적을 전부 예측했다. 그 외 설정은
기존과 동일(시드 `20261128/29/30`, `--diffusion_samples 5`, `--use_msa_server`,
`--output_format mmcif`, `--no_kernels`, recycling/sampling 기본값).

### 2.2 2차 실행 (2026-12-05): 사용자가 재부팅 → GPU 복구 → 재예측

재부팅 후 커널 모듈과 드라이버가 둘 다 580.196.07 로 일치하고 `torch.cuda.is_available()`
이 `True` 가 되었다. 사용자가 **신규 4표적을 GPU로 다시 예측**하도록 결정했다 — 기존 3표적이
GPU에서 생성됐으므로 하드웨어를 맞추는 쪽이다. CPU 판은 지우지 않고 `work/boltz_cpu/` 에
보존했다(§2.4의 대조가 거기서 나온다).

### 2.3 ★ 8 GiB 카드에 1QJB가 안 들어간다 — 측정값

`results/13_gpu_capacity_probe.csv`:

| target | 토큰(수용체+펩타이드) | diffusion samples | 생성 모델 | 판정 |
|---|---|---|---|---|
| 1d4t | 115 | 5 | 5/5 | ✅ |
| 1evh | 118 | 5 | 5/5 | ✅ |
| 1pq1 | 229 | 5 | 5/5 | ✅ (피크 6,792 MiB / 7,797 MiB) |
| 1qjb | 253 | 5 | **0/5** | ❌ OOM |
| 1qjb | 253 | 3 | **0/3** | ❌ OOM |
| 1qjb | 253 | 2 | **0/2** | ❌ OOM |
| 1qjb | 253 | 1 | **0/1** | ❌ OOM |

**sampling 수를 1까지 줄여도 안 된다** → 병목은 diffusion 배치가 아니라 trunk 자체다.
이 카드로 1QJB를 GPU에서 돌리는 방법은 없다. 그래서 **1QJB만 CPU로 유지**했다.
"샘플 수를 줄여 끼워 맞추기"는 하지 않았다 — 그렇게 하면 표적마다 모델 수가 달라진다.

★ **`rc=0` 을 성공으로 읽으면 안 된다.** OOM이 나도 boltz는 종료코드 0으로 끝난다
(`WARNING: ran out of memory, skipping batch` 뒤 `Number of failed examples: 1`).
그래서 `scripts/10_predict.py` 는 성공 판정을 `n_models == diffusion_samples` 로 하고
`complete` 열에 적는다. 이 게이트가 실제로 OOM 3건을 잡았다.

### 2.4 ★★ 가속기는 결과를 바꾼다 — 짝지은 45모델로 측정

원래는 "기존 8KDX를 CPU로 재예측"하는 대조를 계획했다. 위 순서 덕분에 **그보다 강한 대조**가
공짜로 생겼다: 1d4t/1evh/1pq1 의 **45모델이 같은 입력 YAML(바이트 동일)·같은 MSA(md5 동일
9/9)·같은 시드·같은 샘플 수로 두 번** 예측되어 있다. 가속기만 다르다.

먼저 **잡음 하한**을 쟀다(`results/15_reproducibility_noise_floor.csv`). 이걸 모르면
가속기 차이를 해석할 수 없다:

| 비교 | 평균 \|ΔDockQ\| | pose RMSD | 비트 동일 |
|---|---|---|---|
| GPU 재실행 vs GPU (같은 시드) | **0.0000** | 0.000 Å | **5/5** |
| CPU 재실행 vs CPU (같은 시드) | **0.0000** | 0.000 Å | **5/5** |
| GPU vs CPU (같은 시드) | 0.0486 | 1.077 Å | **0/5** |

**Boltz-2는 (시드, 가속기)가 같으면 비트 단위로 재현된다. 잡음 하한이 정확히 0이다.**
따라서 아래 차이는 전부 가속기 탓이다.

`results/14_accelerator_paired.csv` / `..._summary.csv`:

| target | n | GPU가 더 높음 | 평균 ΔDockQ (GPU−CPU) | pose RMSD 범위 |
|---|---|---|---|---|
| 1d4t | 15 | 15/15 | +0.0546 | 0.82 – 1.51 Å |
| 1evh | 15 | 12/15 | +0.0175 | 0.52 – 1.86 Å |
| 1pq1 | 15 | 15/15 | +0.0600 | 1.63 – **7.06 Å** |
| **합계** | **45** | **42/45** (동률 1, CPU 우세 2) | **+0.0440** | |

부호검정 p = 1.1×10⁻¹⁰, Wilcoxon p = 1.3×10⁻⁸.

배제한 교란: 입력 YAML 바이트 동일(9/9), MSA md5 동일(9/9), 선언된 정밀도 동일
(양쪽 로그 모두 `Using bfloat16 Automatic Mixed Precision (AMP)`), 같은 boltz 2.2.1 바이너리,
같은 참조 구조, 같은 DockQ 호출. 남는 차이는 **백엔드 커널 구현(누적 순서)** 이다.
메커니즘을 더 좁히지는 않았다 — 측정한 것은 "결과가 얼마나 달라지는가"다.

**이 결과가 보고에 거는 조건 3개**
1. **신규 3표적(1d4t/1evh/1pq1)은 GPU 판을 쓴다** → 기존 3표적과 하드웨어가 일치한다.
2. **1QJB는 CPU 판뿐이다** → 1QJB의 Method B 절대값은 다른 6표적과 **같은 눈금이 아니다.**
   평균 +0.044 만큼 불리한 쪽에 있을 것으로 보이며, 1QJB를 다른 표적과 나란히 읽을 때마다
   이 조건을 붙인다. ΔDockQ 판정 데드밴드(±0.01)보다 4배 큰 양이다.
3. ipTM 상위 모델 선택이 **3표적 중 2표적에서 가속기에 따라 달라졌다**(1d4t, 1evh).
   즉 가속기는 점수뿐 아니라 **어느 모델을 고르는지** 까지 바꾼다.

### 2.5 실측 비용 — CPU vs GPU

| target | 15모델 CPU 벽시계 | 15모델 GPU 벽시계 | 배수 |
|---|---|---|---|
| 1d4t | 310 s | 97 s | 3.2× |
| 1evh | 341 s | 97 s | 3.5× |
| 1pq1 | 954 s | 161 s | 5.9× |
| 1qjb | (CPU 전용, §2.3) | **불가** | — |

호스트 RAM 피크는 CPU 5.1–9.6 GiB, GPU 5.1–5.2 GiB. GPU 쪽 VRAM 피크는
`nvidia-smi` 를 2초 간격으로 읽은 **장치 전체** 사용량이므로 프로세스 귀속이 아니다
(데스크톱이 수백 MiB 를 쓰고 있다). 그 단서는 해당 CSV의 `vram_column_caveat` 열에 적었다.

### MSA 재질의는 결과를 바꾸지 않는다 (검증)
기존 프로토콜은 시드마다 MSA 서버를 다시 부른다. 그대로 따랐고, 시드별 MSA 파일의 md5를
비교했다. 기존 36ou·8kdx도, 신규 표적도 **시드 3개의 MSA가 전부 바이트 동일**이다.
즉 시드 간 차이는 MSA가 아니라 diffusion 잡음에서만 온다.

GPU 재예측에서도 MSA 서버를 다시 불렀고, **CPU 1차 실행과 md5가 9/9 동일**했다(`scripts` 가 아니라 결과 CSV의 `msa_md5` 열로 확인). 그래서 §2.4의 CPU↔GPU 비교에는 MSA 차이가 섞여 있지 않다.

---

## 3. ★ C0 설계 — "좌표를 안 바꾸는 물리 재채점"을 실제로 만드는 데 두 번 막혔다

C0의 목적: C1/C2b는 **구조를 바꾸고 동시에 순위를 다시 매긴다.** 그래서 모델 선택이
나아졌을 때 그 원인이 정제인지 재채점인지 분리되지 않는다. C0는 **좌표를 그대로 두고**
같은 물리 에너지 함수로 순위만 다시 매긴다.

### 막힘 1 — 분자를 쪼개서 주면 "복합체"가 아니라 "단량체 2개"를 채점한다
C1/C2b처럼 `molecules = ["receptor.pdb", "peptide.pdb"]` 로 주면 HADDOCK3의 scoring 모듈은
각 항목을 **따로 채점할 구조 하나**로 본다. 실제 출력:

```
structure        original_name        score
emscoring_1.pdb  receptor_haddock.pdb None
emscoring_2.pdb  peptide_haddock.pdb  None
```

→ C0 입력은 **두 사슬을 한 파일에 담은 복합체 PDB** 여야 한다. 그래서
`scripts/06_cif_to_complex_pdb.py` 를 만들었고, 기존 `40_boltz_to_haddock.py` 와 같은
원자 단위 좌표 보존 검사를 넣었다(`--break-checker` 로 검사기가 붉게 되는 것도 확인).

### 막힘 2 — 로컬 CNS 빌드가 emscoring에서 죽는다
```
%PARRDR error encountered: exceeded MAXCP (PARAM) parameter --> recompile program
```
`MAXCP` 는 CNS의 **컴파일 시 배열 상한**(`source/param.inc`, "Maximum number of dihedral
parameters")으로 배포 기본값이 8000이다. 원인을 추적한 결과 **emscoring 경로에서
`protein-CG-Martini-2-2.param` 이 읽히고 그 파일에 `DIHEdral` 항목이 38,445개** 있었다.
(`read_param.cns` 의 `if ($cgmodel eq true)` 가 이 경로에서 가드 역할을 하지 않는다 —
verbose 로그에 `@@$protcg_parameter_infile` 가 조건 평가 없이 실행된 것이 찍힌다.)

| MAXCP | emscoring |
|---|---|
| 8000 (배포본) | 중단 |
| 30000 | 중단 |
| **80000** | **정상 (score 산출)** |

→ **별도 트리**(`external/cns_v1.3_r9_bigcp`)에 `MAXCP=MAXCB=MAXCI=80000` 으로 CNS를 다시
빌드했다. 원본 트리(`elix/mdm2p53/external/cns_v1.3_r9`)는 그대로 두었고, C0 외의 모든
arm은 **원본 빌드**를 쓴다.

**교체 가능성 검증(drop-in equivalence).** 패치 빌드로 기존 C1 작업을 같은 입력에 다시 돌려
기존 기록값과 비교했다.

| 지표 | 패치 CNS(MAXCP=80000) | 2026-12-01 기록값 | 차 |
|---|---|---|---|
| DockQ | 0.177 | 0.177 | 0.000000 |
| HADDOCK score | −69.297 | −69.297 | 0.000000 |
| iRMSD | 8.574 | 8.574 | 0.000000 |
| fnat | 0.278 | 0.278 | 0.000000 |
| LRMSD | 15.889 | 15.889 | 0.000000 |

→ 배열 상한만 키운 빌드이고, 공유 경로의 결과는 **소수점까지 같다.**

### 막힘 3(기각한 설계) — `emref nemsteps=0` 은 좌표를 보존하지 않는다
"EM 스텝을 0으로 두면 안 움직인다"는 가정은 **틀렸다.** 측정:

| 양 | emref nemsteps=0 | emscoring nemsteps=0 (채택) |
|---|---|---|
| 원시 변위 max | 20.86 Å | 17.94 Å |
| 전체 중첩 후 내부 RMSD | **2.057 Å** | **0.000488 Å** |
| **수용체 중첩 후 펩타이드 RMSD(= 상대 배치)** | **4.270 Å** | **0.000487 Å** |
| 판정 | 움직였음 | **불변** |

원시 변위가 큰 것은 CNS가 계 전체를 강체로 재배치하기 때문이고, DockQ는 중첩 불변이므로
이 값은 의미가 없다. 의미 있는 양은 **상대 배치 RMSD** 이고, 채택한 C0에서 0.000487 Å
(= PDB의 소수점 3자리 반올림 한계)다. 즉 **C0는 좌표를 바꾸지 않는다 — 선언이 아니라 측정값이다.**
세 양을 모두 매 모델마다 기록한다(`results/22_rescore_c0_*.csv` 의
`raw_max` / `internal_rmsd_all` / `relative_pose_rmsd`).

---

## 4. 평가 조건 — 눈금을 하나로 통일했다

기존 연구는 Method B를 **공식 DockQ 2.1.3**(계면 10 Å), Method A·C를 **HADDOCK3 자체
caprieval**(계면 5 Å)로 채점했고, 자기 보고서에 그 차이를 적어 두었다. 이번 확장은
**모든 arm·모든 표적을 공식 DockQ 2.1.3 하나로 다시 채점한다**
(`scripts/30_unified_dockq.py`, 산출물 `results/all_model_metrics.csv`).

- 사슬 매핑은 `AB:AB` 로 고정하고, 매핑이 실제로 그렇게 선택됐는지 검증한다.
  (explicit → native-only → auto 3단 시도, 사용된 매핑을 기록)
- 상수: `INTERFACE_THRESHOLD 10.0`, `FNAT_THRESHOLD 5.0`, 백본 `CA,C,N,O`
  (`configs/dockq_2.1.3_constants.txt`)
- 새로 예측·도킹하는 것은 없다. **디스크에 있는 구조만 읽는다.** 기존 연구 폴더에는
  아무것도 쓰지 않는다(압축 해제조차 확장 폴더 캐시로 한다).

### 기존 3표적은 15개 중 일부만 통일 눈금으로 재채점된다 — 그 이유
기존 C1/C2b 런(2026-12-01)은 작업 디렉터리 태그 충돌 버그가 고쳐지기 전(2026-12-02)이라
한 표적의 15개 모델이 5개 태그로 뭉개졌고, `rmtree` 가 앞 시드의 디렉터리를 지웠다.
결과 CSV에는 15줄이 다 있지만 **디스크에 남은 정제 구조는 표적당 6–7개**다.
(`shutil.rmtree(wd)`, `scripts/hybrid/43_hybrid_batch.py:152` — 태그가 같으면 앞 시드의
디렉터리를 지우고 다시 만든다.)
따라서 통일 눈금 재채점은 남은 구조에 한해 가능하다. 신규 4표적은 고쳐진 코드로 돌았으므로
**15/15 전부** 재채점된다. 이 비대칭을 `headline_comparison.csv` 의 `n_models` 로 드러낸다.

두 가지를 뒤에 측정해서 `07_VALIDATION_AND_LIMITATIONS.md` 에 적었다. 여기서 추정으로
남기지 않는다:

- **두 구현의 차이**(§5): 같은 구조를 양쪽으로 채점하면 1D4T 하이브리드 30개는 30/30
  소수점 3자리까지 동일하고, 기존 생존 구조 40개에서는 25개가 다르다(평균 +0.008,
  최대 **+0.038**, 한 번도 음수가 아님). 최대값이 판정 데드밴드(±0.01)의 4배이므로
  두 구현의 값을 한 열에 섞지 않는다.
- **생존 구조의 정체**(§6): 작업 디렉터리에 남은 입력(`receptor.pdb`/`peptide.pdb`)을
  Boltz-2 모델 15개와 원자 단위로 맞춰 **20/20 확정**했다. 시드 없는 생존분은 전부
  시드 20261130이다. 양성 대조(이름에 시드가 적힌 5개)가 5/5 일치했다.

---

## 5. 순위·판정 규칙 (수치를 보기 전에 고정했다)

| 항목 | 규칙 |
|---|---|
| Method B 순위 | **ipTM 내림차순** (기존 연구와 동일), 동점은 모델명 |
| A·C0·C1·C2b 순위 | **HADDOCK score 오름차순**, 동점은 모델명 |
| top-ranked | 1순위 모델의 DockQ. **참조 없이 고를 수 있는 유일한 정직한 성능값** |
| best-of-N | 모델 집합의 최대 DockQ. **oracle** — 정답을 보고 고른 값이며 사전 성능이 아니다 |
| model selection regret | best-of-N − top-ranked |
| 개선/악화/변화없음 | ΔDockQ에 **±0.01 dead band**. 기존 연구와 같은 폭 |
| 반올림 | Δ는 전정밀도 값에서 계산하고 band를 그 값에 적용한다. 반올림된 열을 쓰지 않는다 |
| 상관 | **Spearman**. between-complex와 within-complex를 분리해 보고한다 |

---

## 6. 실행 환경 (실측)

| | |
|---|---|
| CPU | AMD Ryzen 7 7700 (16 스레드) |
| RAM | 30 GiB |
| GPU | RTX 4060 Ti 8 GiB (sm_89), 드라이버 580.196.07 — 1차 실행에서는 사용 불가, 재부팅 후 복구. **1QJB는 VRAM에 안 들어간다**(§2.3) |
| OS | Ubuntu 24.04, 커널 7.0.0-44-generic |
| Boltz-2 | 2.2.1 (`~/miniforge3/envs/boltz2`), torch 2.15.0+cu132 |
| HADDOCK3 | 2026.11.0 (`ghcr.io/haddocking/haddock3:latest`, 이미지 ID edc259cdd410) |
| CNS | 1.3 r9, 로컬 빌드. 원본 빌드 = arm A·C1·C2b / 패치 빌드(MAXCP 80000) = arm C0 |
| DockQ | 2.1.3 (`~/miniforge3/envs/mdm2p53-core`) |
| gemmi / RDKit | `mdm2p53-core` env |
| PyMOL | 2.5.0 (`cheapcross` env). `/usr/bin/pymol` 은 이 머신에서 깨져 있다 |
