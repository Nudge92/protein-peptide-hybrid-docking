# 14 — Rigid vs Flexible Docking (HADDOCK3)

기존 HADDOCK3 실행 결과만 사용했다. **새 도킹 0 · 새 GPU 계산 0 · 소스 저장소 수정 0.**

원본: `raw_results/30_haddock_*.csv`, `31_haddock_*.csv` ·
스크립트 `scripts/30_haddock_stages.py`, `31_haddock_stage_structures.py` ·
로그 `logs/30_*.log`, `logs/31_*.log` ·
구조 `structures/haddock_stages/` · 그림 `pymol_scripts/08`, `09`

---

## 1. 네 단계의 입력·출력·작동 원리

파라미터는 전부 **실행에 쓰인 `params.cfg`** 와 **haddock3 2026.11.0의 `defaults.yaml`**
에서 읽은 값이다(기억에서 쓰지 않았다).

| 단계 | 입력 | 출력 | 무엇이 움직이나 | 작동 원리 |
|---|---|---|---|---|
| **0_topoaa** | 수용체 PDB + 펩타이드 PDB | `.psf` 토폴로지 + 수소 붙인 `.pdb` | — | CNS 토폴로지 생성. `autohis=true`(히스티딘 양성자화 자동), `hydrogen_build="all"` |
| **1_rigidbody** | 토폴로지 2개 + `ambig.tbl` | **200 모델** | **분자 전체의 위치·방향만.** 내부 구조는 완전 고정 | 무작위 방향에서 시작해 AIR 제약을 만족시키는 강체 최소화. `sampling=200`, `randremoval=false`, `cmtight=true`, `npart=2`, `iniseed=20261128` |
| **2_caprieval** | 200 모델 + reference | `capri_ss.tsv` | — | 결정구조 대비 DockQ·iRMSD·LRMSD·Fnat 채점 |
| **3_seletop** | 200 모델 | **상위 20** | — | **HADDOCK score 순으로 20개만 통과** |
| **4_flexref** | 20 모델 | 20 모델 | **계면의 곁사슬 → 곁사슬+백본** (아래 §4) | 토션각 공간 시뮬레이티드 어닐링. `mdsteps_rigid=500` → `cool1=500` → `cool2=1000` → `cool3=1000`, `tadfactor=8`, `randremoval=true` |
| **5_caprieval** | 20 모델 | `capri_ss.tsv` | — | 채점 |
| **6_emref** | 20 모델 | 20 모델 | 계면 곁사슬+백본 (`nfle=0`) | 짧은 에너지 최소화, `nemsteps=200` |
| **7_caprieval** | 20 모델 | `capri_ss.tsv` | — | 채점 |

### ★ HADDOCK score는 단계마다 **다른 함수**다 (검증됨)

`score = w_vdw·Evdw + w_elec·Eelec + w_desolv·Edesolv + w_air·Eair + w_bsa·BSA`

| 가중치 | 1_rigidbody | 4_flexref | 6_emref |
|---|---|---|---|
| `w_vdw` | **0.01** | **1.0** | 1.0 |
| `w_elec` | 1.0 | 1.0 | **0.2** |
| `w_desolv` | 1.0 | 1.0 | 1.0 |
| `w_air` | 0.01 | 0.1 | 0.1 |
| `w_bsa` | −0.01 | −0.01 | **0.0** |

**검증**: 위 식과 각 단계 가중치로 다시 계산하면 공개된 score와 일치한다
(최대 오차 0.0011 = 반올림). 그리고 **같은 구조 하나**를 세 가중치로 채점하면
**−96.4 / −113.4 / −46.8** 로 67 단위가 벌어진다.

> **따라서 "score가 −31.8에서 −113.4로 좋아졌다"는 문장은 성립하지 않는다.**
> 두 숫자는 서로 다른 함수의 값이다. 단계를 가로질러 말하려면
> **한 가중치로 다시 채점**해야 한다 (§6에서 그렇게 했다).

## 2. 단계별 기존 평가 결과

| 조건 | 단계 | 모델 수 | DockQ 중앙 | DockQ 최고 | score 최고(공개값) |
|---|---|---|---|---|---|
| unbound_extended | A1 rigid-body | **200** | 0.301 | **0.348** | −36.850 |
| unbound_extended | A2 flexref | **20** | 0.269 | 0.269 | −113.413 |
| unbound_extended | A3 emref | **20** | 0.280 | 0.280 | −63.624 |
| bound_from_1ycr | A1 rigid-body | **200** | 0.999 | 0.999 | −57.087 |
| bound_from_1ycr | A2 flexref | **20** | 0.882 | 0.882 | −201.494 |
| bound_from_1ycr | A3 emref | **20** | 0.908 | 0.908 | −121.346 |

전수: `raw_results/30_haddock_stage_models.csv` (480행, 에너지 항 6종 포함)

## 3. 동일 모델 추적 — refinement 전후

추적은 **HADDOCK3 자신이 기록한 `ori_name`**(각 모듈의 `io.json`)으로 했다.
추측으로 짝지은 것이 아니다. `emref_1 ← flexref_1 ← rigidbody_87` 식이다.

### ★ 20개는 2개다

| 조건 | 선별 | 서로 다른 결과 그룹 | 그룹 크기 |
|---|---|---|---|
| unbound_extended | 20 | **2** | 11 + 9 |
| bound_from_1ycr | 20 | **2** | 11 + 9 |

PDB 파일 자체는 20/20 모두 내용이 다르지만(md5 기준), **채점 결과와 에너지 항은
2종**뿐이다. 즉 **20개 모델의 refinement가 아니라 2개 자세를 각각 10번쯤 반복한 것**이다.
`randremoval=true`가 모델마다 제약을 무작위로 빼는데도 결과가 갈라지지 않았다.

### 지표별 변화 (그룹 대표 1개씩)

**unbound_extended · 그룹 2 (n=9)** — 핵심 사례

| 지표 | A1 rigid | A2 flexref | A3 emref | Δ(flex) | Δ(em) |
|---|---|---|---|---|---|
| **DockQ** ↑ | 0.300 | **0.221** | 0.220 | **−0.079** | −0.001 |
| iRMSD ↓ | 3.598 | 4.046 | 4.063 | **+0.448** | +0.017 |
| LRMSD ↓ | 8.462 | 9.634 | 9.661 | **+1.172** | +0.027 |
| Fnat ↑ | 0.250 | 0.104 | 0.104 | **−0.146** | 0.000 |
| score ↓ (공개값) | −31.757 | −113.413 | −63.624 | −81.656 | +49.789 |

**unbound_extended · 그룹 1 (n=11)**

| 지표 | A1 rigid | A2 flexref | A3 emref | Δ(flex) | Δ(em) |
|---|---|---|---|---|---|
| DockQ ↑ | 0.283 | 0.269 | 0.280 | −0.014 | +0.011 |
| iRMSD ↓ | 3.501 | 3.425 | 3.370 | **−0.076** | −0.055 |
| LRMSD ↓ | 8.414 | 8.157 | 8.006 | **−0.257** | −0.151 |
| Fnat ↑ | 0.188 | 0.125 | 0.146 | **−0.063** | +0.021 |
| score ↓ (공개값) | −36.850 | −58.828 | −52.329 | −21.978 | +6.499 |

★ **DockQ의 세 성분이 서로 다른 방향으로 간다**: iRMSD·LRMSD는 좋아졌는데(−0.076, −0.257)
Fnat이 나빠져서(−0.063) DockQ가 내려갔다. **"DockQ가 내려갔다 = 전부 나빠졌다"가 아니다.**

**bound_from_1ycr · 그룹 1 (n=11) / 그룹 2 (n=9)** — 정답에서 출발한 대조

| 지표 | A1 | 그룹1 A2 | 그룹1 A3 | 그룹2 A2 | 그룹2 A3 |
|---|---|---|---|---|---|
| DockQ | 0.999 | 0.882 | 0.908 | **0.445** | 0.465 |
| iRMSD | 0.066 | 0.673 | 0.605 | **2.076** | 2.042 |
| LRMSD | 0.183 | 1.249 | 0.940 | **5.302** | 5.156 |
| Fnat | 1.000 | 0.833 | 0.875 | **0.271** | 0.312 |

전수: `raw_results/31_haddock_metric_changes.csv`, `30_haddock_tracked_models.csv`

## 4. 개선된 모델 / 악화된 모델

짝지은 비교(Wilcoxon), **단 실효 표본은 각 조건 2그룹**임을 유의.

| 조건 | 전이 | 중앙 ΔDockQ | 개선 | 악화 | 불변 | Wilcoxon p |
|---|---|---|---|---|---|---|
| unbound | rigid → flexref | **−0.0140** | **0** | **20** | 0 | 5.3e-05 |
| unbound | flexref → emref | +0.0110 | 11 | 0 | 9 | 0.021 |
| unbound | **rigid → emref (전체)** | −0.0030 | **0** | 9 | 11 | 5.3e-05 |
| bound | rigid → flexref | **−0.1170** | **0** | **20** | 0 | 5.3e-05 |
| bound | flexref → emref | +0.0260 | 20 | 0 | 0 | 5.3e-05 |
| bound | **rigid → emref (전체)** | −0.0910 | **0** | **20** | 0 | 5.3e-05 |

> ★ **semi-flexible refinement로 DockQ가 개선된 모델은 0개다** (두 조건 모두).
> energy minimisation은 그 손실을 **일부** 되돌린다. 전체 수지는 **0 개선 / 악화 또는 불변**.

**단 두 단계의 효과는 분리된다**: flexref는 구조를 크게 움직여 나빠지고(−0.014 / −0.117),
emref는 작게 되돌린다(+0.011 / +0.026). emref는 "펴주는" 단계이지 "찾는" 단계가 아니다.

## 5. ★ 실제로 어느 부분의 유연성이 허용되었나 (설정·코드 확인)

`4_flexref/params.cfg` 실측값과 haddock3 `defaults.yaml`의 공식 설명:

| 파라미터 | 값 | 공식 설명 |
|---|---|---|
| `nseg1` | **−1** | *"number of semi-flexible segments (−1 automatic, 0 rigid, >1 manual). If set to −1 then those are **automatically defined based on contacts**"* |
| `nseg2` | **−1** | 동일 — **분자 2(펩타이드)도** 계면이 semi-flexible |
| `nfle` | **0** | *"number of **fully flexible** segments"* → **완전 유연 구간은 없다** |
| `mdsteps_rigid` | 500 | *"hot phase **rigid body** dynamics"* |
| `mdsteps_cool1` | 500 | *"first cooling phase of **rigid body** dynamics"* |
| `mdsteps_cool2` | 1000 | *"second cooling phase ... with **flexible side-chains at the interface**"* |
| `mdsteps_cool3` | 1000 | *"third cooling phase ... with **flexible side-chains and backbone at the interface**"* |

### 결론 — 정확히 이것이 움직였다

1. **수용체와 펩타이드 둘 다**, **계면 잔기만**, **접촉으로 자동 정의**된 구간.
2. 순서: 강체(1000 스텝) → **곁사슬만**(1000) → **곁사슬 + 백본**(1000).
3. **완전 유연 구간 없음**(`nfle=0`). 계면 밖은 *"weak harmonic positional restraints"*.
4. `6_emref`도 `nseg1=nseg2=−1`, `nfle=0`으로 같고, 짧은 최소화(200스텝)만 한다.

### 설정만이 아니라 **좌표로도 확인**했다

예측 구조를 reference 수용체에 중첩했을 때 **수용체 자체의 이동량**:

| 단계 | 수용체 이동 (PyMOL `super`, chain A) |
|---|---|
| A1 rigid-body | **0.001 Å** — 수용체는 손대지 않았다 |
| A2 flexref | **0.31 – 0.70 Å** — **수용체가 실제로 움직였다** |
| A3 emref | **0.52 – 0.88 Å** — 계속 움직인다 |

> → `nseg1 = −1`이 **펩타이드만이 아니라 수용체 계면도** 유연하게 만들었다는 직접 증거다.
> (`super`는 이상치를 제거하므로 보수적 하한이다.)

원본: `raw_results/31_haddock_alignment.csv`

## 6. ★ 에너지가 내려가도 구조는 멀어진다 — 가중치 보정 후에도

§1에서 보였듯 공개된 단계별 score는 비교 불가다. **flexref 가중치 하나로 전부 재채점**:

| 조건 | A1 rigid | A2 flexref | A3 emref | DockQ 중앙 |
|---|---|---|---|---|
| unbound | −18.693 | −58.828 | **−79.732** | 0.301 → 0.269 → 0.280 |
| bound | −120.180 | −201.493 | **−325.822** | 0.999 → 0.882 → 0.908 |

> **공통 가중치로도 에너지는 단조 감소한다. 그런데 DockQ는 내려간다.**
> 즉 "에너지가 좋아졌다 = 구조가 정답에 가까워졌다"가 **아니다.** 이것은 가중치
> 아티팩트가 아니라 실제 현상이다.

### 기전 — 무엇을 최적화한 것인가

| 에너지 항 (중앙값) | A1 rigid | A2 flexref | A3 emref |
|---|---|---|---|
| **AIR (제약 위반)** | **363.24** | **26.88** | 22.42 |
| vdw | −24.61 | −17.34 | −19.78 |
| elec | −2.42 | −11.54 | −26.02 |
| desolv | −19.85 | −26.27 | −29.59 |

(unbound_extended)

**refinement가 실제로 한 일은 AIR 제약 위반을 363 → 27로 떨어뜨린 것이다.**
강체 단계에서는 `w_air=0.01`로 거의 무시되던 항이 refinement에서 `w_air=0.1`로 10배
무거워진다. 그래서 모델이 제약을 만족시키러 움직였고, **모호(ambiguous) 제약은
어느 잔기가 어느 잔기와 닿는지를 지정하지 않으므로 어긋난 등록(register)으로도
만족될 수 있다.** 그 결과 DockQ가 내려갔다.

이것은 §6의 핫스팟 결과와 일치한다 — 점수 1위 포즈의 Phe19가 제 자리에서 16.4 Å
벗어나 있다(`06_BINDING_INTERACTIONS.md` §3). 펩타이드가 홈 근처엔 있는데 **잘못 끼워졌다.**

## 7. 조건 분리 — unbound vs bound

| | `unbound_extended` | `bound_from_1ycr` |
|---|---|---|
| 펩타이드 출발 형태 | 서열에서 만든 extended | **결정구조의 결합 형태** |
| 성격 | 현실 조건 | **양성 대조 / 상한** |
| A1 DockQ | 0.301 (중앙) | **0.999** |
| flexref 후 | 0.269 | 0.882 |
| emref 후 | 0.280 | 0.908 |
| 전체 변화 | −0.003 (중앙) | **−0.091** |
| score ↔ 정확도 관계 | **반대로 간다** (이전 보고 ρ 해석 참조) | **같이 간다** |

★ **bound 조건은 "refinement가 정답을 망가뜨릴 수 있다"는 것을 보여주는 깨끗한 대조다.**
DockQ 0.999에서 출발해 0.445(그룹 2)까지 떨어진다. 정답을 주고 시작해도
semi-flexible refinement는 구조를 움직이고, 움직임의 방향이 늘 옳지는 않다.

★ 그리고 **bound 조건에서는 에너지와 정확도가 일치한다**: 에너지를 많이 얻은 그룹 1
(−201.5)이 DockQ 0.882를 지켰고, 덜 얻은 그룹 2(−65.2)는 0.445로 떨어졌다.
**unbound에서는 반대다** — 에너지를 많이 얻은 그룹 2(−113.4)가 DockQ 0.221로 더 나쁘다.
> **채점 함수는 출발 자세가 이미 맞을 때만 믿을 수 있다.**

## 8. seletop(20) 편향과 중복 모델

| | unbound_extended | bound_from_1ycr |
|---|---|---|
| rigid-body 모델 | 200 | 200 |
| **서로 다른 에너지 벡터** | **21** | **21** |
| **서로 다른 DockQ 값** | **4** | **2** |
| 선별된 20개의 DockQ 중앙 | **0.283** | 0.999 |
| 선별되지 **않은** 180개의 중앙 | **0.302** | 0.999 |
| 선별 20개의 DockQ 최고 | 0.300 | 0.999 |
| 전체 200개의 최고 | **0.348** | 0.999 |
| **최고 모델이 선별됐나** | **아니오** | 예 |
| 선별 20개에 든 서로 다른 DockQ 값 | **2** (전체 4 중) | **1** (전체 2 중) |

### 읽을 것

1. ★ **`seletop`이 가장 좋은 모델을 버렸다.** unbound에서 DockQ 0.348짜리 33개 모델이
   전부 점수 순위 173–195라 **20위 안에 하나도 못 들었다.** refinement는 처음부터
   최선의 출발점을 받지 못했다.
2. ★ **선별된 20개가 평균보다 나쁘다** (0.283 vs 0.302). 무작위로 20개를 뽑는 것보다
   **못한** 선택이다.
3. ★ **"200개 샘플링"은 실질적으로 21개다.** `randremoval=false`라 200 시행이 같은
   최소점으로 수렴한다. 다양성을 늘리려면 `randremoval=true`를 쓰거나 시드를 바꿔야 한다.
4. ★ **"20개 정제"는 실질적으로 2개다.** 선별된 20개가 2개의 서로 다른 자세이고,
   정제 후에도 2종 결과만 나온다.

> **보고할 때**: "200 → 20 → 20"이 아니라
> **"21개 자세 중 2개가 통과했고, 그 2개를 정제했다"** 가 정확하다.

## 9. Boltz-2와 HADDOCK3의 입력 정보 차이

| | **Boltz-2 (co-folding)** | **HADDOCK3 (physics docking)** |
|---|---|---|
| 단백질 **서열** | ✅ | ✅ (구조 안에) |
| 펩타이드 **서열** | ✅ | ✅ (구조 안에) |
| 단백질 **3D 구조** | ❌ **안 받는다 — 스스로 접는다** | ✅ **받아야 한다** |
| 펩타이드 **3D 출발 형태** | ❌ | ✅ (extended 또는 bound) |
| **결합 부위** | ❌ **안 받는다 — 스스로 찾는다** | ✅ **활성 잔기 12개를 받는다** |
| MSA (진화 정보) | ✅ 깊이 321 | ❌ |
| 학습 데이터 | ✅ (컷오프 2023-06-01) | ❌ 없음 |

HADDOCK3가 받은 활성 잔기(`haddock_summary.json` 실측):
- p53 쪽: **Phe19, Trp23, Leu26**
- MDM2 쪽: **54, 58, 61, 62, 67, 72, 93, 96, 99** — p53 핫스팟 중심 5 Å 안의 잔기를 코드가 선택

> ★ **같은 조건의 비교가 아니다.** HADDOCK3는 결합 부위를 알려주고 시작한다.
> 그런데도 최고 DockQ가 0.348(unbound)이고, 서열만 받은 Boltz-2는 0.835다.
> **비대칭이 Boltz-2에 불리한 방향이므로 결론은 약해지지 않는다** —
> 다만 표에 "받은 정보" 열을 반드시 둔다.

★ 또 하나: **활성 잔기가 결정구조에서 나왔다.** 즉 unbound 조건도 완전한 blind가 아니다.
라벨은 `binding-site-guided docking`이지 `blind docking`이 아니다.

## 10. Rigid docking · Flexible docking · Co-folding

### 한국어

**Rigid docking (강체 도킹)**
두 분자를 **딱딱한 덩어리**로 보고 **위치와 방향만** 바꿔 가며 맞춰 본다.
레고 블록 두 개를 손으로 돌려 끼우는 것과 같다. 빠르지만, 결합할 때 실제로 일어나는
모양 변화를 흉내 내지 못한다.
→ 이 프로젝트: `1_rigidbody`, 200개 생성, 최고 DockQ 0.348.

**Flexible docking (유연 도킹)**
강체로 맞춘 뒤, **닿는 부분의 아미노산이 움직이도록** 풀어 준다.
이 실행에서는 **곁사슬 먼저, 그다음 곁사슬+백본** 순으로 풀었고,
**수용체와 펩타이드 양쪽 모두** 계면만 유연하게 했다. 계면 밖은 약한 용수철로 묶어 둔다.
→ 이 프로젝트: `4_flexref`. **DockQ가 개선된 모델은 0개**였다.

**Co-folding (공폴딩)**
도킹이 아니다. 두 서열을 주면 AI가 **단백질을 접는 것과 붙이는 것을 동시에** 한다.
결합 부위를 알려줄 필요가 없다. 대신 학습 데이터에 있던 구조를 외웠을 수 있다.
→ 이 프로젝트: Boltz-2, 최고 DockQ 0.835.

**한 줄 차이**: 강체는 *움직이지 않는다*, 유연은 *닿는 데만 움직인다*,
공폴딩은 *처음부터 구조를 만들어 낸다*.

### Easy English

**Rigid docking.** Treat both molecules as solid blocks. Only move and rotate them.
It is fast, but it cannot reproduce the shape change that really happens on binding.
In this project: 200 models, best DockQ 0.348.

**Flexible docking.** Start from a rigid pose, then let the contact residues move.
Here the side chains were released first, then side chains and backbone together,
on **both** molecules, at the interface only. Everything else is held by weak springs.
In this project: **not a single model improved**. The median DockQ went down.

**Co-folding.** This is not docking. You give two sequences and the AI folds the protein
and places the peptide at the same time. You do not tell it where the binding site is.
The risk is that it may have memorised structures from its training data.
In this project: best DockQ 0.835, with sequences only.

**One-line difference:** rigid does not bend, flexible bends only where the two touch,
and co-folding builds the whole structure from scratch.

**What I learned from the numbers:** flexible refinement lowered the energy every time,
and lowered the accuracy too. Lower energy does not mean a better structure.

## 11. 시각화

| 스크립트 | 보여주는 것 |
|---|---|
| `pymol_scripts/08_rigid_vs_flexible.pml` | rigid(파랑) → flexref(주황) → emref(초록) vs 결정(검정). **refinement가 펩타이드를 홈 밖으로 들어 올린다** |
| `pymol_scripts/09_flexref_receptor_motion.pml` | **수용체 자체**의 rigid vs flexref 중첩 + AIR 활성 잔기 9개 |

둘 다 실행 확인 완료. 구조는 `structures/haddock_stages/` (24 PDB + reference).

## 12. 한계

1. **실효 표본이 조건당 2그룹**이다. Wilcoxon p=5.3e-05는 20개 "모델" 기준이지
   **2개 자세 기준이 아니다.** 결론은 방향만 말할 수 있다.
2. **한 표적(MDM2–p53) 한 번의 실행**이다. 다른 표적·다른 시드에서 같을지 모른다.
3. **AIR 제약이 결정구조에서 나왔다.** unbound 조건도 완전 blind가 아니다.
4. **시드가 고정(`iniseed=917`)이다.** flexref의 `randremoval=true`가 모델마다 제약을
   무작위로 빼는데도 2종 결과만 나온 이유는 확인하지 않았다 — **측정하지 않았다.**
5. HADDOCK score를 **결합 자유에너지나 친화도로 해석하지 않는다.** 가중치 합이고,
   단계마다 가중치가 다르다.
