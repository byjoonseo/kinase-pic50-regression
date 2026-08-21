# 🧬 티로신 키나아제 억제제 pIC50 예측 (회귀분석)

[Kaggle Tyrosine Kinases Ligands with Bioactivity Data](https://www.kaggle.com/datasets/ricardoromeroochoa/tyrosine-kinases-ligands-with-bioactivity-data)를
써서, **화합물의 물리화학적 특성(분자량·지용성·수소결합 부위 수)과 구조 정보(SMILES fingerprint)만으로
키나아제 억제 효능(`pIC50`)을 예측**할 수 있는지 검증하는 프로젝트다. 화합물을 실험실에서 직접
합성·측정하기 전에 계산만으로 미리 스크리닝하는 것이 목적이다.

이 프로젝트는 [`docs/REGRESSION_ANALYSIS_SOP.md`](docs/REGRESSION_ANALYSIS_SOP.md)(18차시,
penguins/auto-mpg 프로젝트에서 정리한 표준 절차)를 참고했지만, 데이터 구조 차이(동일 화합물
반복 측정, 정답과 결정론적으로 얽힌 컬럼, SMILES 구조 컬럼)로 인해 여러 지점에서 설계가
다르다. 문제 정의부터 전처리, 모델링, 신뢰성 검증까지 전 과정을 **[Claude Code](https://claude.com/product/claude-code)**와의
대화형 세션으로 수행했다.

> 실제 작업 과정: [`claude_code_workflow.md`](claude_code_workflow.md) ·
> 비전문가용 요약 리포트: [`docs/analysis_report.md`](docs/analysis_report.md) ·
> 문제 정의(v0→v1): [`docs/problem_definition.md`](docs/problem_definition.md)

## 핵심 결과

`molecule_chembl_id`(화합물) 단위로 나눈 `GroupShuffleSplit`(train 17,121행/test 4,320행,
분자 중복 0개)으로 평가했다.

| 모델 | 특성 | RMSE ↓ | MAE ↓ | R² ↑ |
|---|---|---:|---:|---:|
| 기준선(train 평균값 예측) | — | 1.5308 | 1.3040 | −0.0002 |
| 선형회귀 | descriptor 4개 | 1.4615 | 1.2322 | 0.0883 |
| 랜덤포레스트 | descriptor 4개 | 1.3075 | 1.0269 | 0.2704 |
| XGBoost | descriptor 4개 | 1.3358 | 1.1050 | 0.2384 |
| 선형회귀 | descriptor + fingerprint | 1.1429 | 0.9166 | 0.4425 |
| XGBoost | descriptor + fingerprint | 0.9611 | 0.7589 | 0.6058 |
| **랜덤포레스트 — 최종 모델** | **descriptor + fingerprint** | **0.8885** | **0.6644** | **0.6631** |

- **구조 정보(SMILES → Morgan fingerprint 512비트)를 추가하자 성능이 크게 뛰었다.** 같은
  랜덤포레스트 기준 MAE가 1.0269 → 0.6644로, 기준선 대비 개선폭이 21%에서 49%로 늘었다 —
  자세한 기여도 분석(descriptor-only/fingerprint-only 분리 비교)은
  [아래 "구조 정보의 기여도"](#구조-정보fingerprint의-기여도) 참고.
- **5-fold GroupKFold 교차검증으로 이 결과가 우연이 아님을 확인했다.** MAE 0.6484 ± 0.0069로
  단일 분할 결과(0.6644)와 거의 일치한다 — 자세한 내용은
  [아래 "데이터 신뢰성 검증"](#데이터-신뢰성-검증) 참고.
- **모델 오차가 이미 실험 자체의 잡음 수준에 근접했다.** 동일 화합물을 반복 측정했을 때의
  화합물 내부 표준편차가 평균 0.6705인데, 최종 모델 MAE(0.6644)와 거의 같다 — 즉 지금
  성능은 "이 데이터로 낼 수 있는 상한에 가깝다"는 뜻일 수 있다.

## 주요 시각화

| 타깃(pIC50) 분포 | 숫자 변수 전체 상관관계 |
|---|---|
| ![pIC50 분포](outputs/day6/pIC50_distribution.png) | ![상관관계 히트맵](outputs/day6/rel3_correlation_heatmap.png) |

| LogP vs pIC50 (비선형 확인) | 최종 모델 변수 중요도 상위 20 |
|---|---|
| ![LogP vs pIC50](outputs/day6/q1_logp_vs_pic50.png) | ![변수 중요도](outputs/day6/feature_importance_top20.png) |

## 데이터 신뢰성 검증

단순 성능 개선보다 지금 결과가 믿을 만한지 먼저 확인했다.

- **동일 화합물 반복 측정(assay variability) 분석**: 전체 17,676개 화합물 중 2,534개(14.3%)가
  2~6회 반복 측정됐다. 이 화합물들의 `pIC50` 내부 표준편차는 평균 0.6705, 중앙값
  0.4942 — 같은 화합물을 다시 측정해도 이 정도는 흔들린다는 뜻이다.
- **랜덤포레스트 5-fold GroupKFold 교차검증**: MAE 0.6484 ± 0.0069, RMSE 0.8804 ± 0.0151,
  R² 0.6679 ± 0.0082. 단일 분할 결과(MAE 0.6644)와 거의 일치해, 특정 분할에서 우연히 잘
  나온 결과가 아님을 확인했다. (일반적인 `KFold`가 아니라 `GroupKFold`를 썼다 — 동일 분자가
  train/validation에 동시에 들어가면 앞서 잡았던 데이터 누수가 재발하기 때문이다.)

산출물: [`outputs/day6/replicate_variability_summary.csv`](outputs/day6/replicate_variability_summary.csv),
[`outputs/day6/cv_5fold_results.csv`](outputs/day6/cv_5fold_results.csv) ·
스크립트: [`10_cross_validation.py`](scripts/10_cross_validation.py),
[`12_replicate_variability.py`](scripts/12_replicate_variability.py)

## 구조 정보(fingerprint)의 기여도

기본 descriptor(`MW`/`LogP`/`NumHDonors`/`NumHAcceptors`) 4개만 썼을 때와 구조 정보를
추가했을 때를 동일 조건에서 비교 중이다. 단일 분할 기준으로는 랜덤포레스트 MAE가
1.0269 → 0.6644로 줄어 구조 정보의 기여가 뚜렷했는데, `descriptor-only` /
`fingerprint-only` / `descriptor+fingerprint` 3가지를 같은 GroupKFold 조건에서 정량
비교하는 작업은 **진행 중**이다.

스크립트: [`14_feature_ablation.py`](scripts/14_feature_ablation.py) (작성 완료, 실행 예정)

## 오차 분석 — activity cliff

테스트셋에서 절대오차가 가장 큰 화합물 5개를 봤더니, 물리화학적 특성(`MW`, `LogP`,
`NumHDonors`)은 데이터 평균권으로 전혀 특이하지 않았다. 그런데 이 중 4개는 실제로는
거의 비활성인데도 모델이 효능 좋다고 과대예측했다 — 공통적으로 흔한 키나아제 억제제
힌지결합 골격(아미노피리미딘/퓨린계, SMILES의 `ncnc` 패턴)을 갖고 있어서, 모델이 "이
골격 = 효능 좋음"으로 과일반화한 것으로 보인다. 구조는 흔한데 실측 효능만 예외적인
**activity cliff** 사례로 판단했다.

예측 오차와 descriptor의 상관관계, 반복측정 편차가 큰 화합물이 예측 오차도 큰지에 대한
정량 분석은 **진행 중**이다.

산출물: [`outputs/day6/worst_residuals_top5.csv`](outputs/day6/worst_residuals_top5.csv) ·
스크립트: [`09_worst_residuals.py`](scripts/09_worst_residuals.py),
[`16_error_analysis.py`](scripts/16_error_analysis.py) (확장판, 작성 완료·실행 예정)

## 변수 중요도

랜덤포레스트 기본 `feature_importances_` 기준, 516개 특성(descriptor 4개 + fingerprint
512개) 중 `MW`가 1위(0.1129), fingerprint 비트 하나(`fp_428`)가 2위(0.0703), `LogP`가
3위(0.0347)였다. 기존 descriptor 4개가 전부 상위 10위 안에 들었다 — 정답 유출 컬럼
(`standard_value`/`class`)은 애초에 입력에서 제외돼 있어 커닝 가능성은 구조적으로 배제된다.

불순도 기반 중요도만으로는 다중공선성이 있는 특성끼리 순위가 왜곡될 수 있어,
permutation importance로 교차 검증하는 작업은 **진행 중**이다.

산출물: [`outputs/day6/feature_importance_full.csv`](outputs/day6/feature_importance_full.csv) ·
스크립트: [`08_feature_importance.py`](scripts/08_feature_importance.py),
[`15_permutation_importance.py`](scripts/15_permutation_importance.py) (작성 완료, 실행 예정)

## 한계

- **target kinase(어떤 키나아제인지) 정보가 데이터에 없다.** 원본 컬럼은
  `molecule_chembl_id`, `canonical_smiles`, `standard_value`, `class`, `MW`, `LogP`,
  `NumHDonors`, `NumHAcceptors`, `pIC50` 9개뿐이고, 어떤 키나아제 하위 유형(EGFR, ABL1 등)에
  대한 assay인지 구분하는 컬럼이 없다. 여러 키나아제의 assay가 섞여 있을 가능성을 코드로는
  배제할 수 없어서, 이 모델을 "특정 키나아제 전용 예측 모델"이라고 단정하지 않는다 — 여러
  키나아제를 아우르는 일반적인 물리화학적 경향을 학습했을 가능성이 더 크다.
- descriptor 4개만으로는 예측력이 제한적이다(R² 0.27). fingerprint를 더해 크게 개선했지만
  (R² 0.66), 그래도 activity cliff 같은 예외 케이스는 구조 유사성 기반 모델의 근본적인
  한계로 남는다.
- 반복 측정 편차(평균 0.67)가 최종 모델 MAE(0.66)와 비슷한 수준이라, 지금 구조에서 추가
  개선 여지가 크지 않을 수 있다 — 성능을 더 올리려면 특성 공학보다 label(assay) 자체의
  잡음을 줄이는 접근이 더 유효할 수 있다.

## Claude Code로 수행한 작업 과정과 역량

- **결정 지점마다 근거를 먼저 확인하고 사용자 판단을 거쳤다**: 정답 유출 의심 컬럼
  (`standard_value`, `class`)을 상관계수·구간화 여부 등 3개 기준으로 먼저 점검해 근거를
  제시한 뒤, 삭제/채우기/보존 중 무엇을 택할지는 사용자가 최종 결정하도록 했다.
- **일반 절차를 그대로 복사하지 않고 데이터 구조에 맞게 바꿨다**: SOP가 기본 권장하는
  단순 랜덤 8:2 분할·`KFold` 대신, 동일 화합물이 최대 6번 중복되는 구조를 고려해
  `GroupShuffleSplit`/`GroupKFold`로 바꿔 적용했다(순서대로 8:2를 잘랐을 때 실제로 988개
  분자가 겹친다는 것을 확인해서 근거로 남겼다).
- **의외의 결과를 그대로 보고했다**: "수소결합 주개/받개 둘 다 효능과 관련 있을 것"이라는
  가설과 달리 주개(`NumHDonors`)는 상관계수 -0.048로 사실상 무관하다는 결과를 그대로
  기록했고, "분자량이 클수록 좋다"는 단순 가설도 실제로는 특정 구간에서 정점을 찍는
  패턴으로 정정해서 보고했다.
- **스스로 SOP 준수 여부를 감사하고 이탈 지점을 숨기지 않았다**: 프로젝트 완료 후 자체
  적용한 SOP 문서 대비 실제 진행을 다시 대조해, "모델을 하나씩 학습해야 하는데 한 번에
  묶어서 진행했다", "다중공선성을 발견하고도 후속 조치를 안 했다" 같은 이탈 지점을 스스로
  찾아내 보고하고, 이어서 5-fold 교차검증 등 부족했던 신뢰성 검증을 보완했다.
- **비용이 큰 작업은 사용자 확인 후 범위를 정했다**: descriptor-only/fingerprint-only/합본
  3가지 비교를 3개 모델 전부(45회 학습, 오래 걸림) 대신 랜덤포레스트 단독(15회 학습)으로
  좁힐지 여부를 실행 전에 사용자에게 먼저 확인받았다.

## 프로젝트 구조

```
21차시/
├─ data/
│  ├─ raw/
│  │  └─ Kinase_final_data.csv          # 원본, 수정 금지
│  └─ processed/
│     ├─ kinase_features_clean.csv      # 정답 유출 컬럼 제거한 정제본 (21,441행)
│     ├─ train.csv / test.csv           # GroupShuffleSplit 분할 (17,121 / 4,320행)
│     └─ fingerprints_512.npy           # Morgan fingerprint 캐시 (21,441 x 512)
├─ scripts/                             # 재실행 가능한 분석 파이프라인 (01~16 순서로 실행)
│  ├─ 01_preprocess.py                  # 정답 유출 컬럼 제거 -> 정제본 생성
│  ├─ 02_target_distribution.py         # 타깃 pIC50 분포 확인
│  ├─ 03_eda_questions.py               # 확인해 볼 것 3가지 -> 그래프
│  ├─ 04_target_relationships.py        # 숫자/범주/상관관계 그래프
│  ├─ 05_baseline.py                    # GroupShuffleSplit 분할 + 기준선 계산
│  ├─ 06_models.py                      # 선형회귀/랜덤포레스트/XGBoost, descriptor 4개
│  ├─ 07_smiles_fingerprint.py          # SMILES -> Morgan fingerprint 추가 후 재학습
│  ├─ 08_feature_importance.py          # 최종 모델 변수 중요도
│  ├─ 09_worst_residuals.py             # 예측이 가장 크게 빗나간 사례 분석
│  ├─ 10_cross_validation.py            # 신뢰성 검증: 랜덤포레스트 5-fold GroupKFold CV
│  ├─ 11_cache_fingerprints.py          # fingerprint 캐시 생성 (12~16번이 재사용)
│  ├─ 12_replicate_variability.py       # 동일 화합물 반복 측정 편차 분석
│  ├─ 13_group_cv_models.py             # 3개 모델 GroupKFold 비교
│  ├─ 14_feature_ablation.py            # descriptor-only/FP-only/합본 비교
│  ├─ 15_permutation_importance.py      # permutation importance
│  └─ 16_error_analysis.py              # 오차-descriptor·오차-반복측정편차 상관분석
├─ outputs/day6/                        # 그래프·결과 CSV
├─ docs/
│  ├─ REGRESSION_ANALYSIS_SOP.md              # 18차시 — 회귀분석 표준 절차
│  ├─ problem_definition.md                   # 문제 정의 v0→v1
│  ├─ analysis_report.md                      # 비전문가용 분석 리포트
│  ├─ hourly_to_daily_aggregation_rules.md    # 20차시 참고용 (이 프로젝트와 무관)
│  └─ hourly_to_daily_conversion_plan.md      # 20차시 참고용 (이 프로젝트와 무관)
├─ claude_code_workflow.md               # 세션별 작업 흐름 상세 로그
├─ requirements.txt
└─ README.md                             # 이 파일
```

## 재현 방법

```bash
pip install -r requirements.txt

python scripts/01_preprocess.py
python scripts/02_target_distribution.py
python scripts/03_eda_questions.py
python scripts/04_target_relationships.py
python scripts/05_baseline.py
python scripts/06_models.py
python scripts/07_smiles_fingerprint.py
python scripts/08_feature_importance.py
python scripts/09_worst_residuals.py
python scripts/10_cross_validation.py
python scripts/11_cache_fingerprints.py
python scripts/12_replicate_variability.py
python scripts/13_group_cv_models.py
python scripts/14_feature_ablation.py
python scripts/15_permutation_importance.py
python scripts/16_error_analysis.py
```

- 실행 환경: Python 3.14, 패키지 버전은 `requirements.txt`에 고정.
- 모든 스크립트는 프로젝트 루트(`21차시/`) 기준 상대경로(`data/`, `outputs/`)를 사용하므로,
  이 디렉터리 구조를 그대로 유지한 채 루트에서 실행해야 한다.
- `02`~`04`는 `01`의 결과물만 있으면 되고 서로 독립적이라 순서를 바꿔도 된다. `06` 이후는
  `05`가 먼저 실행돼 `train.csv`/`test.csv`가 있어야 하고, `13`~`16`은 `11`이 만드는
  fingerprint 캐시가 있어야 한다.
- 차트의 한글 라벨은 Windows `Malgun Gothic` 폰트를 사용한다. 다른 OS에서 재현하려면 각
  시각화 스크립트 상단의 `plt.rcParams["font.family"]`를 보유 중인 한글 폰트로 바꿔야 한다.

## 데이터 출처

- 파일: `data/raw/Kinase_final_data.csv`
- [Kaggle — Tyrosine Kinases Ligands with Bioactivity Data](https://www.kaggle.com/datasets/ricardoromeroochoa/tyrosine-kinases-ligands-with-bioactivity-data)
- 한 행 = 화합물 하나에 대한 활성 측정 기록 하나. 화합물 구조(`canonical_smiles`), 억제
  효능(`standard_value`/`pIC50`), 물리화학적 특성(`MW`, `LogP`, `NumHDonors`,
  `NumHAcceptors`)이 함께 담겨 있다. 동일 화합물이 최대 6번 반복 측정된 경우가 있어
  행 수(21,441)와 고유 화합물 수(17,676)가 다르다(29.4%가 중복 측정).

GitHub: https://github.com/byjoonseo/kinase-pic50-regression
