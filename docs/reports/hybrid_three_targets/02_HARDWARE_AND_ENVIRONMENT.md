# 02 — Hardware and Environment

전부 **실측값**이다. 추정치는 쓰지 않았다.

## 1. 하드웨어

| 항목 | 값 |
|---|---|
| GPU | **NVIDIA GeForce RTX 4060 Ti**, **8188 MiB**, compute capability **8.9** |
| GPU 드라이버 | 580.178.04 |
| CPU | **AMD Ryzen 7 7700** 8코어 / **16 스레드** |
| RAM | **30 GiB** (가용 23 GiB) |
| 디스크 | `/home` 1.7 TB 중 **315 GB 여유** |
| OS | **Ubuntu 24.04.4 LTS**, kernel 7.0.0-44-generic |

## 2. 소프트웨어

| 도구 | 버전 | 확인 방법 |
|---|---|---|
| Python | 3.11.18 (`boltz2` env) | `sys.version` |
| PyTorch | **2.15.0+cu132** | `torch.__version__` |
| CUDA (torch 빌드) | **13.2** · `torch.cuda.is_available() = True` | `torch.version.cuda` |
| CUDA (nvcc) | 12.1 | `nvcc --version` |
| **Boltz-2** | **2.2.1** | `importlib.metadata.version` |
| **HADDOCK3** | **2026.11.0** (`ghcr.io/haddocking/haddock3:latest`) | 컨테이너 |
| **CNS** | **1.3 r9**, Linux용 직접 빌드 후 컨테이너에 마운트 | 공식 이미지에는 CNS가 없다(라이선스) |
| **DockQ** | **2.1.3** | `pip show dockq` |
| PLIP | 3.0.1 | `plip.basic.config.__version__` |
| PyMOL | 2.5.0 (conda env) | ★ 시스템 `/usr/bin/pymol`은 **고장**(`imp` 모듈 제거됨) |
| gemmi / RDKit / numpy | 0.7.5 / 2026.9.2 / 1.26.4 | — |

## 3. 측정된 GPU 사용량 — Boltz-2 (이번 실행)

`scripts/42_predict_targets.py` 가 `nvidia-smi --query-compute-apps=used_memory` 를
1초 간격으로 폴링해 런별 최대값을 기록했다. 원본: `raw_results/42_boltz_runs.csv`

| 표적 | 총 잔기 | 런 | 모델 | 런당 벽시계 | **피크 VRAM** | OOM |
|---|---|---|---|---|---|---|
| **36OU** (PSD-95 PDZ3–CRIPT) | 128 | 3 | 15 | 36.7 – 38.5 s | **6142 MiB** | 없음 |
| **8KDX** (Fyn SH3–tau) | 76 | 3 | 15 | 30.1 – 30.2 s | **4532 MiB** | 없음 |
| 합계 | — | 6 | **30** | **203 s** | 최대 **6142 MiB** | **0** |

설정: `--diffusion_samples 5 --seed {20261128,20261129,20261130} --use_msa_server
--output_format mmcif --no_kernels`

### ★ 8 GB 한계에 대한 정직한 읽기
- **6142 MiB는 8188 MiB의 75%다.** 여유가 있지만 "1 GB 미만"이라던 기존 MDM2 기록과는 다르다.
- 차이의 원인: 기존 수치는 Boltz 내부 보고값이고, **이번 값은 프로세스 전체(CUDA 컨텍스트 포함)**
  를 `nvidia-smi`로 잰 것이다. **같은 양이 아니다.** 두 숫자를 섞어 쓰면 안 된다.
- 실무적 결론: **이 크기(≤130잔기)에서는 8 GB로 충분하다** — OOM 0건.

## 4. 측정된 CPU 사용량 — HADDOCK3

| 작업 | 모델 수 | 벽시계 | 코어 |
|---|---|---|---|
| **Hybrid C1** (topoaa → emref) | 1 | **약 8 s** | 4 |
| **Hybrid C2a** (topoaa → flexref → emref, 제약 없음) | 1 | **약 19 s** | 4 |
| **Hybrid C2b** (+ 예측 유래 AIR) | 1 | **약 29 s** | 4 |
| **Method A** (rigidbody 200 → seletop 20 → flexref → emref) | 240 | `raw_results/graph_data/g10_runtime.csv` | 4 |

런 단위 기록은 `raw_results/graph_data/g10_runtime.csv`, 집계는 `14_RUNTIME_AND_GPU_MEMORY.md`.

## 5. 재현에 필요한 환경 파일

`configs/` 에 들어 있다 — `environment.yml`, `requirements-pip.txt`,
HADDOCK3 설정(`*.cfg`), 생성된 제약(`ambig_from_prediction.tbl` 예시),
DockQ 2.1.3 상수 발췌.
