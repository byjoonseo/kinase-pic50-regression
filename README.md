# Tyrosine Kinase 억제제 활성 예측 (회귀분석)

화합물의 물리화학적 특성만으로 티로신 키나아제(Tyrosine Kinase)에 대한 억제 효능(pIC50)을 예측할 수 있는지 검증하는 회귀분석 프로젝트입니다.

## 데이터 출처

- 파일: `data/raw/Kinase_final_data.csv`
- 출처 / 링크: [Kaggle — Tyrosine Kinases Ligands with Bioactivity Data](https://www.kaggle.com/datasets/ricardoromeroochoa/tyrosine-kinases-ligands-with-bioactivity-data)

## 데이터 한 줄 설명

과학자들이 "특정 효소를 막을 수 있는 약 후보 물질"들을 하나하나 실험해본 결과를 모은 데이터입니다. **한 행 = 화합물 하나에 대한 활성 측정 기록 하나**를 의미합니다 — 화합물의 구조(`canonical_smiles`)와 그 화합물이 키나아제를 얼마나 억제했는지(`standard_value`/`pIC50`), 몇 가지 물리화학적 특성(`MW`, `LogP` 등)이 한 행에 함께 담겨 있습니다.

> 단, 동일 화합물이 여러 번(최대 6번) 측정된 경우가 있어 행 수(21,441)와 실제 고유 화합물 수(17,676)가 다릅니다. 전체 행의 약 29.4%가 중복 측정된 화합물에 해당합니다.

## 이 데이터를 고른 이유

신약개발 분야 취업과 관련이 있을 것 같아서 선택했습니다.

## 이 프로젝트가 첫 번째와 다른 점

첫 번째 프로젝트(18차시)는 강사가 데이터와 분석 순서를 미리 정해준 상태에서 진행했습니다. 이 프로젝트(21차시)는 데이터 선정, 문제 정의, 전처리 판단을 직접 했습니다.

**문제를 직접 정의했습니다.** 실제로 존재하는 숫자 컬럼 조합으로 예측 주제 후보 5개를 만들어보고, 그중 `pIC50`(효능) 예측만 남기고 나머지는 제외했습니다. `MW`/`LogP`를 타깃으로 삼는 후보는 화합물 구조식만 있으면 바로 계산되는 값이라 "예측"할 실익이 없다고 판단했고, `standard_value` 예측 후보는 실사용 목적이 아니라 교육/비교용으로만 의미가 있다고 판단해서 뺐습니다.

**직접 내린 판단 (일부)**
- `standard_value`, `class` 컬럼이 타깃 `pIC50`과 사실상 같은 값(로그 변환/구간화 관계, 상관계수 -0.999999)이라는 걸 확인하고, 입력 변수에서 제외했습니다.
- `NumHDonors`(수소결합 주개 수)에 최대 37까지 있는 이상치를 발견했지만, 지우거나 값을 바꾸지 않고 그대로 두기로 판단했습니다 — 오류가 아니라 큰 분자의 실제 특성으로 보였기 때문입니다.
- train/test를 단순 랜덤 8:2가 아니라 `molecule_chembl_id`(화합물) 단위 `GroupShuffleSplit`으로 나누기로 판단했습니다 — 동일 화합물이 최대 6번 중복 등장해서, 무작위로 나누면 검증 점수가 부풀려지기 때문입니다.

## 폴더 구조

```
21차시/
├─ data/
│  ├─ raw/
│  │  └─ Kinase_final_data.csv          (원본, 수정 금지)
│  └─ processed/
│     ├─ kinase_features_clean.csv      (정답 유출 컬럼 제거한 정제본, 21,441행)
│     ├─ train.csv                      (GroupShuffleSplit 학습용, 17,121행)
│     └─ test.csv                       (GroupShuffleSplit 평가용, 4,320행)
├─ scripts/
│  ├─ 01_preprocess.py                  (정답 유출 컬럼 제거 → 정제본 생성)
│  ├─ 02_target_distribution.py         (타깃 pIC50 분포 확인)
│  ├─ 03_eda_questions.py               (확인해 볼 것 3가지 → 그래프)
│  ├─ 04_target_relationships.py        (숫자/범주/상관관계 그래프)
│  ├─ 05_baseline.py                    (GroupShuffleSplit 분할 + 기준선 계산)
│  ├─ 06_models.py                      (선형회귀/랜덤포레스트/XGBoost, 기본 4개 특성)
│  ├─ 07_smiles_fingerprint.py          (SMILES → Morgan fingerprint 추가 후 재학습)
│  ├─ 08_feature_importance.py          (최종 모델 변수 중요도)
│  └─ 09_worst_residuals.py             (예측이 가장 크게 빗나간 사례 분석)
├─ outputs/day6/                        (그래프·결과 CSV. "day6"=이 프로젝트 6번째 작업 세션이라는 뜻)
├─ docs/
│  ├─ REGRESSION_ANALYSIS_SOP.md              (18차시 — 회귀분석 표준 절차)
│  ├─ hourly_to_daily_aggregation_rules.md    (20차시 — 시간별→일별 변환 규칙, 참고용)
│  ├─ hourly_to_daily_conversion_plan.md      (20차시 — 변환 적용 계획, 참고용)
│  ├─ problem_definition.md                   (문제 정의 v0→v1)
│  └─ analysis_report.md                      (비전문가용 분석 리포트)
├─ claude_code_workflow.md               (이 프로젝트의 작업 흐름 기록, 세션별 상세 로그)
├─ requirements.txt                      (재현에 필요한 패키지 버전)
└─ README.md
```

## 분석 진행 상황

- [x] 회귀분석 가능 여부 판정 — 조건부 가능 (자세한 내용: `docs/problem_definition.md`)
- [x] 문제 정의(v0→v1) 및 가설 수립
- [x] 구조 파악(SOP 2단계) 적용
- [x] 정답 유출(`pIC50`↔`standard_value`↔`class`) 확인 및 제거
- [x] 분자 중복 문제 확인 및 해결 방향(그룹 분할) 결정
- [x] 입력 변수 최종 확정 (SOP 3단계) — `standard_value`/`class` 삭제, `NumHDonors` 등 이상치는 보존
- [x] 정제본 생성 — `data/processed/kinase_features_clean.csv` (21,441행 × 7열)
- [x] 타깃(`pIC50`) 분포 확인 — 왜도 0.02, 치우침 없음
- [x] EDA 질문 3가지 확인 + 타깃-변수 관계 그래프 (`outputs/day6/q1~q3, rel1~rel3`)
- [x] Train/Test 분할 — `GroupShuffleSplit` 기반 (SOP 5단계), train 17,121행/test 4,320행, 분자 중복 0개 검증
- [x] 기준선(baseline) 확정 — RMSE 1.5308 / MAE 1.3040 / R² -0.0002 (`outputs/day6/baseline.csv`)
- [x] 모델 학습 및 비교, 1차 — 기본 특성 4개 (SOP 6~8단계): 랜덤포레스트 최고(MAE 1.0269, R² 0.2704)
- [x] SMILES → Morgan fingerprint(512비트) 추가 후 재학습 — **랜덤포레스트+FP512가 최종 최고 모델**(MAE 0.6644, RMSE 0.8885, R² 0.6631)
- [x] 변수 중요도 확인 (`outputs/day6/feature_importance_top20.png`) — 커닝 컬럼 의심 없음 확인
- [x] 가장 크게 틀린 예측 5개 분석 (`outputs/day6/worst_residuals_top5.csv`) — activity cliff 패턴 확인
- [x] 비전문가용 리포트 작성 (`docs/analysis_report.md`)
- [ ] 신뢰성 검증(다른 분할에서도 성능 재현되는지 등, SOP 10단계) — 미완료

## 타깃 및 변수 (최종 확정)

- **타깃(Y)**: `pIC50`
- **입력(X, 최종 모델 기준)**: `MW`, `LogP`, `NumHDonors`, `NumHAcceptors` + `canonical_smiles` 기반 Morgan fingerprint(radius=2, 512비트) — 총 516개 특성
  - (기본 4개 특성만 쓴 버전도 `outputs/day6/model_comparison.csv`에 별도로 남아있음)
- **제외 컬럼**: `standard_value`, `class`(타깃과 결정론적/파생 관계), `molecule_chembl_id`(식별자, 그룹 분할 용도로만 사용)

## 재현 방법

**환경 준비**
```bash
pip install -r requirements.txt
```
- Python 3.14 기준으로 작업함. 그래프의 한글 폰트는 `Malgun Gothic`(Windows 기본 내장)을 사용하므로, Windows가 아닌 환경에서는 `scripts/02~04, 08` 안의 `plt.rcParams["font.family"]` 값을 해당 OS에 있는 한글 폰트로 바꿔야 함(없으면 한글이 깨져 보임).
- 모든 스크립트는 **프로젝트 루트(`21차시/`) 에서** 실행해야 함(상대경로로 `data/...`, `outputs/...`를 참조하기 때문).

**실행 순서**
```bash
python scripts/01_preprocess.py             # 정답 유출 컬럼 제거 -> data/processed/kinase_features_clean.csv
python scripts/02_target_distribution.py    # 타깃 분포 그래프 (선택, 순서 무관)
python scripts/03_eda_questions.py          # EDA 질문 3가지 그래프 (선택, 순서 무관)
python scripts/04_target_relationships.py   # 숫자/범주/상관관계 그래프 (선택, 순서 무관)
python scripts/05_baseline.py               # GroupShuffleSplit 분할 -> data/processed/train.csv, test.csv + 기준선 계산 (필수, 06 이후 스크립트의 전제조건)
python scripts/06_models.py                 # 기본 특성 4개로 모델 3종 학습·비교
python scripts/07_smiles_fingerprint.py     # fingerprint 추가 후 재학습 (rdkit 필요, 실행 시간 김)
python scripts/08_feature_importance.py     # 최종 모델 변수 중요도
python scripts/09_worst_residuals.py        # 가장 크게 틀린 예측 분석
```
`02`~`04`는 `01`의 결과물만 있으면 되고 서로 독립적이라 순서를 바꿔도 되지만, `06` 이후는 반드시 `05`가 먼저 실행돼 `train.csv`/`test.csv`가 있어야 함.

---

자세한 배경·가설은 [`docs/problem_definition.md`](docs/problem_definition.md), 비전문가용 요약은 [`docs/analysis_report.md`](docs/analysis_report.md), 세션별 작업 이력은 [`claude_code_workflow.md`](claude_code_workflow.md)를 참고하세요.
