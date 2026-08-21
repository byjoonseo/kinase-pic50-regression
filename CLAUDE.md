# Tyrosine Kinase 억제제 활성 예측 프로젝트

`data/raw/Kinase_final_data.csv`(Kaggle — Tyrosine Kinases Ligands with Bioactivity Data)를 이용해, 화합물의 물리화학적 특성으로 키나아제 억제 효능(`pIC50`)을 예측하는 회귀분석 프로젝트입니다.

## 폴더 구조
```
data/raw/                                    원본 데이터 — 직접 수정하지 않음
data/processed/                              전처리·분할된 데이터 (train/test 등)
outputs/                                     분석 산출물(그래프, 결과 CSV)
scripts/                                     분석 코드
docs/REGRESSION_ANALYSIS_SOP.md              회귀분석 표준 절차(18차시 작성)
docs/hourly_to_daily_*.md                    타 프로젝트(20차시) 참고용 변환 규칙서 — 이 프로젝트와 직접 관련 없음
claude_code_workflow.md                      세션별 작업 흐름 기록 — 새 세션 시작 시 "현재 상태" 블록부터 확인
README.md                                    프로젝트 개요, 데이터 출처, 진행 상황
```

## 확정된 분석 방향
- **타깃(Y)**: `pIC50`
- **입력(X)**: `MW`, `LogP`, `NumHDonors`, `NumHAcceptors`
- **feature에서 제외**: `standard_value`, `class` (`pIC50`과 결정론적/파생 관계 — 정답 유출), `molecule_chembl_id`, `canonical_smiles`(원본 형태로는 미사용)
- **train/test 분할**: 단순 랜덤 분할 금지. `molecule_chembl_id` 기준 `GroupShuffleSplit`(또는 `StratifiedGroupKFold`)으로 분할 — 동일 분자가 21,441행 중 6,299행(29.4%)에서 중복 등장하므로, 그룹 분할 없이는 검증 점수가 부풀려짐

## 작업 규칙
- 원본 데이터(`data/raw/Kinase_final_data.csv`)는 직접 수정하지 않습니다.
- 결정 지점(입력변수 확정, 인코딩/결측치 처리, 모델 종류 확정 등)에서는 근거 있는 추천을 먼저 제시하고 사용자 확인 후 진행합니다 (`docs/REGRESSION_ANALYSIS_SOP.md` 0번 핵심 원칙 참고).
- 성능은 항상 숫자로 설명합니다 (타깃 평균·표준편차·범위 대비 오차율 등).
- 세션을 새로 시작할 때는 `claude_code_workflow.md`의 "현재 상태" 블록부터 읽고 이어서 작업합니다.
