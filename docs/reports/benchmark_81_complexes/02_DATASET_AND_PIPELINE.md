# 02 — Dataset and Pipeline

## 1. 데이터셋

| 집합 | 복합체 | 수용체 묶음 | 공개 시기 | 원천 | 용도 |
|---|---|---|---|---|---|
| set49 | 49 | 24 | 1991–2019 | PDBbind v2020 general PL index | 채점 코드 검증 · 베이스라인 |
| **post-cutoff** | **32** | 32 | **2023-06-28 ~ 2026-11-04** | RCSB GraphQL | **발표용 평가셋** |
| MDM2–p53 | 1 (+1 보조) | 1 | 1997 / 2013 | 수동 선택 | 심층 사례 |

Boltz-2 학습 컷오프는 **2023-06-01**이다. set49는 전부 그 이전, 평가셋은 전부 이후
(검증: 위반 0건). 전수 목록은 `raw_results/20_dockq_three_scales.csv` 81행.

### 수집 기준
- 수용체 50–250잔기, 펩타이드 3–20잔기, 두 엔티티 모두 단백질
- 후보 **689개** → 수용체 서열 **60% 동일성**으로 묶고 길이 버킷별 **묶음당 1개** → 32개
- set49는 51개 선별 → 2개 제외(*"펩타이드가 별도 사슬이 아님"*, `data/set49/excluded.tsv`)

### 전처리
| 단계 | 처리 |
|---|---|
| 사슬 식별 | RCSB FASTA + 엔티티 길이로 수용체/펩타이드 지정 |
| 서열 | `pep_seq_raw`(캡 포함) / `pep_seq_core`(표준 AA만) **2열로 분리 보존** |
| 비표준 잔기 | `X` 표기. 길이 걸름은 **표준 AA만 센다** (`scored_pep_len()`) |
| 수소 | 채점 시 제거 |
| 잔기 대응 | **서열 정렬**. 번호가 같다고 가정하지 않는다 |

### 중복 처리 — "제거"와 "가중"의 구분
- set49: 90% 동일성 단일연결 묶음 → **보고 시 묶음당 중앙값 1개**. 제거는 아니다
  (최대 묶음 9개, 49개 평균은 한 수용체를 9배로 센다)
- 평가셋: 60% 동일성, **묶음당 1개만 선정** → 실제 제거

### ★ 데이터 순도 — 32개 중 6개는 평범한 펩타이드가 아니다
`8alx`(저분자) · `8r7s`(사이클로스포린) · `8ibp`(라소펩타이드) · `8sii`(화학 프로브) ·
`8sp6`(비표준 잔기 4개) · `9grf`(당펩타이드). 추가로 `8b2f`는 펩타이드가 GGG 3잔기다.
→ 전체와 `clean` 부분집합을 **둘 다** 보고해야 한다. 지금은 전체로 보고하고 이 사실을 적는다.

## 2. 파이프라인 7단계 — 자동화 수준

| # | 단계 | 등급 | 실제 구현 |
|---|---|---|---|
| 1 | Protein and peptide input | **완료·검증** | `07a_build_postcutoff_set.py --ids <file>` (RCSB GraphQL) |
| 2 | Data preprocessing | **완료·검증** | `07b_select_postcutoff.py` (묶기 + 버킷 선정), `07c`가 구조 자동 다운로드 |
| 3 | Structure prediction | **완료·검증** | `07c_run_postcutoff.py` — YAML 생성 → Boltz-2 → **OOM 시 MSA 512행 절단 후 자동 재시도** |
| 4 | Structure alignment | **완료·검증** | `src/scoring.py` 수용체 Cα 중첩 + 서열 정렬 대응 |
| 5 | Structural evaluation | **완료·검증** | in-house + **공식 DockQ 2.1.3** (`scripts/20_official_dockq.py`) |
| 6 | Confidence analysis | **완료·검증** | `08a_confidence_analysis.py` + `scripts/22_confidence_recheck.py` |
| 7 | Result generation | **완료·검증** | `07d_compare.py` 걸름 F1/F2/F3 → 묶음 중앙값 → 부트스트랩 + MWU |

## 3. 재현성 테스트 (이번에 실행)

기존 구조로 `src/scoring.py`를 다시 돌려 커밋된 CSV와 대조:

| 항목 | 결과 |
|---|---|
| 재채점한 복합체 | 10개 (`36ou 8vjp 7yaa 24sq 8ebk 9f6s 8bzc 8b2f 9yb9 8gck`) |
| 저장 정밀도(4자리)에서 일치 | **10/10** |
| 최대 잔차 | 4.55e-05 ← **CSV가 4자리로 반올림돼 저장된 탓**, 계산 자체는 결정적 |
| 음성 대조 (36ou 결정구조 ↔ 8vjp 예측) | DockQ = **nan** = 올바른 거부 |

로그: `logs/27_pipeline_verify.log`

## 4. 실행 환경 (이번 재평가에서 실측)

| 도구 | 버전 | 위치 |
|---|---|---|
| python | 3.11.18 | `miniforge3/envs/boltz2` |
| numpy / pandas / scipy / biotite | 1.26.4 / 2.x / 1.13.1 / 1.6.0 | 동일 env |
| **DockQ** | **2.1.3** | `envs/mdm2p53-core/bin/DockQ` |
| **PLIP** | **3.0.1** | `envs/opharm/bin/plip` |
| **PyMOL** | **2.5.0** | `envs/cheapcross` ← ★ 시스템 `/usr/bin/pymol`은 **고장**(`imp` 모듈 제거) |
| gemmi | 0.7.5 | `envs/mdm2p53-core` |
| Boltz-2 | 2.2.1 | `envs/boltz2` (예측은 이번에 돌리지 않음) |
| HADDOCK3 | 2026.11.0 + CNS 1.3 (직접 빌드) | docker 래퍼 |
| GPU | RTX 4060 Ti **8 GB** | 피크 사용 0.78–0.90 GB |

전체 목록은 `configs/`에 환경 파일로 들어 있다.

## 5. 새 입력을 넣는 방법 (실제 명령어)

```bash
cd ~/Project/peptide_pipeline
conda activate boltz2

# 1) 후보 수집 — PDB ID 목록 → 메타데이터 TSV
python scripts/07a_build_postcutoff_set.py --ids my_ids.txt --out data/myset \
       --rec-min 50 --rec-max 250 --pep-min 3 --pep-max 20

# 2) 선별 — 60% 동일성 묶기 + 길이 버킷당 대표
python scripts/07b_select_postcutoff.py --src data/myset/candidates.tsv \
       --out data/myset/set_eval.tsv --per-bucket 8

# 3) 예측 + 채점 (GPU) ★ 아래 주의 참조
python scripts/07c_run_postcutoff.py --set data/myset/set_eval.tsv \
       --work runs/myset --struct-dir data/myset/structures

# 4) 공식 DockQ 재채점 (CPU)
python <이 패키지>/scripts/20_official_dockq.py --out <새 경로>.csv
```

### ★ 덮어쓰기 주의 (확인된 위험)
`07c_run_postcutoff.py` L177이 출력 경로를 **하드코딩**한다
(`results/07_postcutoff_scores.csv`). `--set`만 바꿔 돌리면 **기존 평가 결과를 덮어쓴다.**
`07d_compare.py`도 입력 5개가 하드코딩이다.

→ 이번 작업에서는 **원본을 건드리지 않기 위해 두 스크립트를 수정하지 않았고**, 대신
이 패키지의 `scripts/20_official_dockq.py`가 **출력 파일이 이미 있으면 거부**하도록 만들었다
(`REFUSING to overwrite`). 확장 시 첫 작업은 `--out` 인자 추가다.

## 6. 평가에 실제로 쓰인 복합체 수

| 단계 | set49 | post-cutoff |
|---|---|---|
| 수집 | 49 | 32 |
| 예측 산출 있음 | 49 | 31 (`9pg4` 표준 2잔기로 건너뜀) |
| in-house 채점 성공 | 49 | 30 (`8r7s` 계면 없음) |
| **공식 DockQ 채점 성공** | **48** | **30** |
| `--capri_peptide` 채점 성공 | 45 | 30 |
| 걸름 F1/F2/F3 통과 후 묶음 | 22~23 | 13 (길이 3–9 맞춤) / 30 (전체) |

실패 6건의 사유는 `04_VALIDATED_RESULTS.md` §4에 전부 적혀 있다.
