# 08 — Hybrid Pipeline (Boltz-2 → HADDOCK3)

이 저장소에서 **처음 만든** 부분이다. 기존 두 프로젝트에는 hybrid 실험이 0건이었다.

```
단백질 서열 + 펩타이드 서열
   ↓ Boltz-2 (GPU)
예측 복합체 (mmCIF, 사슬 A + B)
   ↓ scripts/40_boltz_to_haddock.py     ← 사슬 분리 + 좌표 보존 검증
receptor.pdb + peptide.pdb
   ↓ scripts/41_make_air_from_prediction.py  ← 제약을 예측에서만 유도 (C2b)
ambig_from_prediction.tbl
   ↓ HADDOCK3  topoaa → [flexref] → emref → caprieval
정제된 복합체 + DockQ/iRMSD/LRMSD/Fnat
```

## 1. 구조 준비 (H1) — `scripts/40_boltz_to_haddock.py`

Boltz-2는 **두 사슬을 한 mmCIF에** 쓴다. HADDOCK3의 `topoaa`는 분자를 **파일별로** 받는다.

| 처리 | 방식 |
|---|---|
| CIF → PDB | gemmi `read_structure` + `write_pdb` |
| 사슬 분리 | 체인 A(수용체) / B(펩타이드)로 나눠 2개 파일 |
| 잔기 번호 | **변경하지 않는다** (Boltz-2 번호 그대로 유지) |
| 원자명 | gemmi 표준화에 맡김 |
| 수소 | HADDOCK3 `topoaa`의 `autohis=true`가 붙인다 |
| 양성자화 | topoaa가 처리 |
| 말단 | topoaa가 처리 |
| 금속/보조인자 | 세 표적 모두 **없음** |

## 2. ★ 좌표 보존 검증 (H2) — 통과해야 다음으로 간다

변환으로 좌표가 움직이면 "AI가 찾은 자세를 다듬는다"는 전제가 깨진다. 그래서
**모든 공통 원자**를 원본 mmCIF와 비교하고, 넘으면 **스크립트가 죽는다**.

| 검사 | 내용 |
|---|---|
| 비교 대상 | `(사슬, 잔기번호, 잔기명, 원자명, altloc)` 키로 매칭한 **모든 원자** |
| 허용 오차 | **0.001 Å** |
| 원자 수 보존 | 수용체 + 펩타이드 = 원본 (불일치 시 중단) |
| **음성 대조 NC1** | 쓰여진 PDB 의 원자 하나를 **0.5 Å 옮겨 다시 쓰고 다시 읽어** 변위 검사가 잡는지 확인. 못 잡으면 **중단** |
| **음성 대조 NC2** | 쓰여진 PDB 의 잔기 하나를 **재번호해** 키 매칭이 "원본에 없는 원자"로 잡는지 확인. 못 잡으면 **중단** |

실측(MDM2–p53 최고 모델): 공통 원자 **1006개**, 최대 변위 **0.000798 Å**,
원자 수 879 + 127 = 1006 ✓, 음성 대조 검출됨 ✓.

★★ **2026-12-02 정정 (Phase 1 C4).** 이전의 "음성 대조"는 **실패할 수 없는 산술 항등식**
이었다 — 메모리 안의 좌표 튜플에 0.5 를 더하고 `norm((.5,.5,.5)) = 0.866 > 1e-3` 을
확인했을 뿐, `atom_table()` 키 생성·PDB 쓰기·재읽기 **어느 것도 타지 않았다.** 따라서
키 생성 버그나 쓰기 버그가 있어도 이 대조는 통과했다.
이제 대조는 **실제 비교 경로**(변형 → `write_pdb` → `read_structure` → `atom_table` →
비교)를 타고, 두 가지 고장 모드를 각각 겨눈다. 대조가 **살아 있음을 먼저 확인**했다:
`--break-checker displacement` / `--break-checker keys` 로 비교 함수의 한쪽을 일부러
무력화하면 해당 대조가 **NOT DETECTED 로 빨간불을 켜고 종료 코드 1 로 죽는다**
(로그: `../../peptide_dd/logs/phase1/c4_negative_control.log`).

★ 0.0008 Å은 **PDB 형식이 좌표를 소수 3자리로 쓰기 때문**이지 구조가 움직인 것이 아니다.

## 3. ★ 제약 생성 (C2b) — 예측에서만

`scripts/41_make_air_from_prediction.py`

- **예측 복합체 파일만 연다.** 결정구조 경로는 이 스크립트에 전달되지 않는다.
- 중원자 거리 **5 Å** 이내 잔기쌍을 계면으로 보고, 양쪽의 활성 잔기 목록을 만든다.
- HADDOCK AIR 형식(`assign ... 2.0 2.0 0.0`)으로 쓴다.
- `.tbl` 헤더에 **출처 파일 경로와 "결정구조를 읽지 않았다"**는 문장을 박는다.

예(MDM2–p53 최고 모델): 수용체 활성 21잔기, 펩타이드 활성 11잔기 → 32개 assign 블록.

## 4. ★ C2a가 실패한 것 — 설계를 바꾼 발견

처음에는 **제약 없이** flexref를 돌렸다(C2a). 결과:

| | DockQ | iRMSD | LRMSD | Fnat |
|---|---|---|---|---|
| Boltz-2 입력 | **0.835** | 0.791 | 1.427 | 0.750 |
| C2a (flexref, 제약 없음) | **0.157** | 4.783 | 11.856 | 0.042 |

**펩타이드가 날아갔다.** 원인은 flexref의 구조에 있다 — 앞 1000스텝이
**강체 동역학**(`mdsteps_rigid` 500 + `mdsteps_cool1` 500)이고, 붙잡는 제약이 없으면
두 분자가 그냥 멀어진다.

→ 그래서 **예측에서 유도한 제약**을 넣은 C2b를 만들었다. 결정구조를 쓰지 않으면서
포즈를 붙잡는 유일한 방법이다.
→ **C2a는 지우지 않고 대조군으로 남겼다.** "제약 없는 유연 정제는 쓸 수 없다"가 결과다.

## 5. 실행 설정

`configs/hybrid_C1.cfg`, `configs/hybrid_C2a.cfg`, `configs/hybrid_C2b.cfg`

```toml
# C2b
run_dir = "run_C2b"
mode = "local"
ncores = 4
molecules = ["receptor.pdb", "peptide.pdb"]
[topoaa]
autohis = true
[flexref]
ambig_fname = "ambig_from_prediction.tbl"
randremoval = false      # 모델 1개짜리 정제에서 제약 절반을 무작위로 빼지 않는다
[emref]
ambig_fname = "ambig_from_prediction.tbl"
randremoval = false
nemsteps = 200
[caprieval]
reference_fname = "reference.pdb"   # 채점 전용
```

★ `randremoval = false`: HADDOCK 기본값은 `true`로 **모델마다 제약의 절반을 무작위로
버린다**. 여러 모델을 샘플링할 때는 다양성을 위한 장치지만, **모델 1개를 정제하는
hybrid에서는 그냥 잡음**이라 껐다.

## 6. 실측 비용 (복합체당 1모델)

| 갈래 | 벽시계 | 코어 |
|---|---|---|
| C1 | **약 8 s** | 4 |
| C2a | 약 19 s | 4 |
| C2b | **약 29 s** | 4 |

## 7. 검증

| 검사 | 결과 |
|---|---|
| 좌표 보존 | 모든 모델에서 ≤ 0.001 Å (`convert_max_shift_A` 열) |
| 좌표 검사기 음성 대조 NC1 | 쓰여진 PDB 에 0.5 Å 주입 → 재읽기 후 검출 ✓ (0.866 Å) |
| 좌표 검사기 음성 대조 NC2 | 쓰여진 PDB 의 잔기 재번호 → 원본에 없는 원자 6개로 검출 ✓ |
| 대조 자체의 생존 확인 | `--break-checker` 로 비교를 무력화 → 두 대조가 각각 빨간불, exit 1 ✓ |
| 제약이 결정구조를 안 읽는지 | 스크립트 인자에 reference 없음 + `.tbl` 헤더 기록 |
| 짝짓기 키 | **절대 파일 경로** (`model_0.cif`는 시드마다 있어 파일명은 키가 아님) |
