# 작업 워크플로우 (21차시 — Kinase 억제제 회귀분석)

이 문서는 `Kinase_final_data.csv`를 대상으로 한 회귀분석 프로젝트를 진행하며 Claude Code와 주고받은 작업 흐름을 시간 순으로 기록합니다. 새 세션을 시작할 때는 이 파일의 마지막 항목부터 이어서 진행합니다.

---

## 2026-08-21

### 1. 프로젝트 문서/폴더 세팅
- 18차시 `REGRESSION_ANALYSIS_SOP.md`, 20차시 변환 규칙서 2종(`hourly_to_daily_aggregation_rules.md`, `hourly_to_daily_conversion_plan.md`)을 21차시 `docs/`로 복사
- `Kinase_final_data.csv`를 `data/raw/`에 배치
- (병행) `claude-lab/my-analysis-2/`에 동일 구조(`data/raw`·`data/processed`·`outputs/day6`·`scripts`·`docs`)의 별도 프로젝트 폴더도 구성 — **21차시와 자동 동기화되지 않는 별개의 사본**임에 유의

### 2. 회귀분석 가능 여부 판정
`Kinase_final_data.csv`(21,441행 × 9열)를 6개 기준으로 점검:

| # | 항목 | 판정 |
|---|---|---|
| 1 | 행 수 (300개 이상) | 통과 |
| 2 | 컬럼 수 (5~30개) | 통과 |
| 3 | 연속 숫자 타깃 후보 | 주의 (`standard_value`, `pIC50`, `MW`, `LogP` 등) |
| 4 | 결측치 비율 | 통과 (전 컬럼 0%) |
| 5 | 정답 유출 여부 | 탈락(구조적, 배제 시 해결) — `pIC50 = 9 − log₁₀(standard_value)`(결정론적), `class`는 그 값의 구간화 |
| 6 | 날짜/시간 컬럼 | 통과 (없음) |

**결론**: 조건부 가능 — 타깃 `pIC50` 확정, `standard_value`·`class`는 feature에서 제외.

### 3. 데이터 배경·문제 정의·가설 정리
- `docs/problem_definition_and_hypotheses.md`로 저장
- 데이터 정체: 화합물의 키나아제 억제 효능(IC50/pIC50) 실험 기록, 21,441개 화합물(고유 분자 17,676개)
- 연구 질문: 물리화학적 특성(`MW`, `LogP`, `NumHDonors`, `NumHAcceptors`)만으로 `pIC50`을 예측할 수 있는가
- 통계적 가설(H0/H1) + 도메인 가설(LogP 비선형성, MW-효능 관계, 수소결합 관련성) + 프로젝트 방향 가설(SMILES 기반 feature 확장 시 설명력 개선 예상) 수립

### 4. 상세 EDA (구조 파악)
전체 원본을 다시 불러와 표로 정리 (원본 미수정):
1. 행·열 수 — 21,441 × 9
2. 컬럼별 자료형 — object 3개, float64 4개, int64 2개
3. 결측치 — 전 컬럼 0건
4. 수치형 기초통계 — `standard_value`는 왜도 139.35로 극단적 치우침(→ `pIC50` 사용 타당성 확인), `NumHDonors`는 max 37로 이상치 존재
5. 범주형 값 종류 — `class`(active 13,062 / inactive 5,182 / intermediate 3,197), `molecule_chembl_id`·`canonical_smiles`(고유값 17,676개로 동일 → 데이터 일관성 양호)

### 5. SOP "구조파악(2단계)" 적용 + 데이터 특이사항 진단
- 18차시 SOP의 "2단계 — 데이터 이해"를 그대로 적용 (위 4번 결과와 동일)
- SOP 전제("전처리된 데이터셋")와 어긋나는 지점 3가지 확인:
  1. 타깃 후보가 3개(`standard_value`/`pIC50`/`class`)로 서로 얽혀 있어 2단계만으로는 안 걸러짐 (3단계에서 처리 필요)
  2. `canonical_smiles`는 일반 범주형이 아니라 구조를 통째로 담은 텍스트라 원-핫 인코딩 불가 — SOP에 없는 화학정보학 전처리(RDKit 등) 필요
  3. `molecule_chembl_id`는 초고카디널리티 식별자 — SOP 기준상 제외 대상이나 원래 예시(penguins/auto-mpg)엔 없던 케이스

### 6. 분자 중복(데이터 유출 위험) 확인
- `molecule_chembl_id` 기준 고유 분자 17,676개 중 2,534개(14.3%)가 2~6회 중복 등장
- 중복 분자가 차지하는 행: 6,299행(전체의 29.4%)
- 문제: 랜덤 train/test 분할 시 같은 분자가 양쪽에 걸쳐 들어가 검증 점수가 부풀려질 위험
- **해결 방향 합의**: `GroupShuffleSplit`/`StratifiedGroupKFold`로 `molecule_chembl_id`를 그룹 기준 삼아 분할 (SOP 5단계를 이 방식으로 대체) — 아직 코드 미작성, 다음 단계에서 진행 예정

### 7. 분석 주제 5개 도출 → 필터링 재검토 → 1개 확정
- 실제 존재하는 숫자 컬럼(`pIC50`, `standard_value`, `MW`, `LogP`, `NumHDonors`, `NumHAcceptors`) 조합으로 분석 주제 5개 후보 제시
- "누구한테 쓸모 있나"를 기준으로 재검토한 결과, `MW`/`LogP`를 타깃으로 삼는 주제들은 **빈 후보로 판정** — 두 값 모두 `canonical_smiles`(구조식)만 있으면 바로 계산되는 값이라 통계적으로 "예측"할 실수요가 없음(계산 가능한 걸 예측하는 문제)
- `standard_value` 예측 주제도 실사용 목적이 아닌 교육/비교용으로만 의미가 있어 제외
- **최종 확정 주제**: `pIC50` 예측 (신약 스크리닝용 효능 예측)
  - 타깃(Y): `pIC50`
  - 입력(X): `MW`, `LogP`, `NumHDonors`, `NumHAcceptors`
  - 쓸모: 제약·바이오텍 초기 신약개발 연구자(계산화학자 등)가 실험 전 화합물 효능을 미리 스크리닝
  - 한계(솔직히 인지): feature 4개만으로는 예측력이 약할 가능성 큼 → SMILES 기반 fingerprint 추가는 추후 검토

### 8. 정답 유출 컬럼 재확인 + 처리 결정 (삭제/채우기/그대로 두기)
- `pIC50`(타깃) 기준으로 원본 9개 컬럼 전체를 세 기준(합계·차액·비율·등급으로 파생 / 타깃 확정 후에만 알 수 있음 / 상관계수 0.95 초과)으로 재점검
- `standard_value`: `log10(standard_value)`와 `pIC50` 상관계수 -0.999999(사실상 역함수) → 세 기준 모두 해당
- `class`: `pIC50`을 구간화한 등급(`inactive`=pIC50≤5 등) → 세 기준 모두 해당
- `NumHDonors` 이상치(max 37, 133행이 10 초과, 42행이 15 초과): 정답 유출 아님, 별개 이슈로 판단
- **사용자 최종 결정**: `standard_value`/`class`는 삭제(feature 제외), `NumHDonors` 등 이상치는 **그대로 둠**(대형 분자의 실제 신호로 판단, 모델 학습 후 잔차/영향력 진단으로 재검토 예정)

### 9. 전처리 스크립트 작성 및 정제본 생성
- `scripts/01_preprocess.py` 작성 — 원본에서 `standard_value`, `class` 컬럼만 제거(행 삭제 없음)
- 출력: `data/processed/kinase_features_clean.csv` (21,441행 × 7열: `molecule_chembl_id`, `canonical_smiles`, `MW`, `LogP`, `NumHDonors`, `NumHAcceptors`, `pIC50`)
- `molecule_chembl_id`/`canonical_smiles`는 그룹 분할용/추후 SMILES 확장용으로 남겨둠(X에는 미사용)
- 원본 md5 비교로 미수정 확인 완료

### 10. 기준선(baseline) 계산
- "모두 평균값으로 예측"했을 때 오차를 기준선으로 정의
- 정제본(21,441행) 기준: `pIC50` 평균 6.4455 / 표준편차 1.5280 / 범위 0.00~17.30
- 기준선 MAE = 1.2963, RMSE = 1.5279 (오차율 약 20%)
- 이후 모델은 이 MAE(1.30)를 뚜렷이 밑돌아야 "쓸모 있다"고 판단하기로 함

### 11. 타깃(`pIC50`) 분포 확인
- `scripts/02_target_distribution.py` 작성 — 정제본 기준 히스토그램 + 기초통계 + 왜도
- 평균 6.45 ≈ 중앙값 6.43, 왜도 0.0214 → **좌우 치우침 거의 없음**(원본 `standard_value`의 왜도 139.35에서 로그 변환으로 대칭에 가깝게 펴진 결과)
- 출력: `outputs/day6/pIC50_distribution.png` (한글 폰트: Malgun Gothic 적용)

### 12. `problem_definition.md` "확인해 볼 것 3가지" 확정 + EDA 그래프 3장
- 사용자가 비워뒀던 항목을, 기존 도메인 가설(LogP 비선형성/MW-효능/수소결합)에 맞춰 가장 적합한 3개로 채워 넣음
- `scripts/03_eda_questions.py` 작성 → `outputs/day6/q1_logp_vs_pic50.png`(LogP 극단에서 pIC50 낮아지는 완만한 역U자형 확인, 상관계수 0.157), `q2_mw_vs_pic50.png`(MW≈500 부근에서 pIC50 정점, 상관계수 0.195), `q3_hbond_vs_pic50.png`(NumHAcceptors는 관련 있음/NumHDonors는 거의 무관)

### 13. 타깃과 관련 변수 관계 3장 (숫자/범주/상관관계)
- `scripts/04_target_relationships.py` 작성
- `rel1_numeric_vs_target.png`: 숫자 변수 4개 vs pIC50 (NumHAcceptors 상관 0.225로 최대)
- `rel2_category_vs_target.png`: 범주형 비교 — `class`는 정답 유출로 이미 제외했으므로 `MW`를 저/중/고분자량 3등분한 파생 범주로 대체 비교
- `rel3_correlation_heatmap.png`: 숫자 변수+타깃 전체 상관관계 히트맵. 참고 — `MW`↔`NumHAcceptors` 상관 0.73으로 높아 추후 모델링 시 다중공선성 참고 필요

### 14. `GroupShuffleSplit` train/test 분할 + 공식 기준선(baseline) 확정
- `scripts/05_baseline.py` 작성 — `molecule_chembl_id` 기준 `GroupShuffleSplit`(test_size=0.2, random_state=42)으로 분할
- train 17,121행(79.9%, 분자 14,140개) / test 4,320행(20.1%, 분자 3,536개), train↔test 분자 중복 0개 검증 통과
- 출력: `data/processed/train.csv`, `data/processed/test.csv`
- **공식 기준선**(test를 전부 "train 평균"으로 예측): RMSE 1.5308 / MAE 1.3040 / R² -0.0002 → `outputs/day6/baseline.csv`
- (참고: 9번 SOP 계산은 분할 전 전체 데이터 기준 근사치였고, 이 14번이 실제 train/test 분할을 반영한 공식 수치. 이후 모델은 전부 이 수치와 비교)

### 15. 성공 기준 확정
- 문제 정의 문장 완성: "Kinase_final_data.csv로 pIC50을 MW/LogP/NumHDonors/NumHAcceptors로 예측한다. 맞으면 초기 신약개발 연구자(계산화학자 등)에게 쓸모 있다."
- RMSE vs MAE 비교 후 **MAE를 성공 기준으로 확정** — 이유: 데이터에 이미 확인된 극단값(대형 분자 등)이 있어 RMSE는 그 소수 값에 과도하게 민감해질 수 있고, MAE가 "평균적으로 몇 pIC50 단위 틀리는지"를 더 직관적으로 보여줌
- **🔴 성공 기준: MAE < 1.30** (정확히는 기준선 MAE 1.3040 미만)

### 16. 모델 학습 및 비교 (선형회귀 / 랜덤포레스트 / XGBoost)
- `scripts/06_models.py` 작성 — `train.csv`/`test.csv` 그대로 사용, 입력 4개(`MW`/`LogP`/`NumHDonors`/`NumHAcceptors`) 그대로, 범주형 변수 없음(`class`는 이미 제외, 인코딩 대상 자체가 없었음)
- 결과 (`outputs/day6/model_comparison.csv`):

  | 모델 | RMSE | MAE | R² |
  |---|---|---|---|
  | 기준선(train 평균) | 1.5308 | 1.3040 | -0.0002 |
  | 선형회귀 | 1.4615 | 1.2322 | 0.0883 |
  | 랜덤포레스트 | 1.3075 | 1.0269 | 0.2704 |
  | XGBoost | 1.3358 | 1.1050 | 0.2384 |

- **셋 다 성공 기준(MAE<1.30) 통과**, 랜덤포레스트가 최고(MAE 1.027, R² 0.270) — 비선형 관계(LogP/MW 역U자형)를 선형회귀보다 잘 잡아낸 것으로 해석
- 다만 최고 모델도 R² 0.27 수준 → "물리화학적 특성 4개만으로는 예측력 제한적"이라는 초기 우려가 실제로 확인됨. SMILES 기반 fingerprint 추가가 유효한 다음 개선 포인트로 남음

### 17. SMILES 기반 Morgan fingerprint(ECFP4) 추가 → 성능 대폭 개선
- `rdkit` 설치, `scripts/07_smiles_fingerprint.py` 작성 — `canonical_smiles`를 Morgan fingerprint(radius=2, nBits=512)로 변환해 기존 4개 특성에 이어붙임(총 516개 특성). 기존 `GroupShuffleSplit` train/test 그대로 재사용(분자 단위 분리라 fingerprint 추가해도 누수 없음)
- SMILES 파싱 실패 0건(train 17,121 / test 4,320 전부 성공)
- 결과 (`outputs/day6/model_comparison_with_fingerprint.csv`):

  | 모델 | 특성 수 | RMSE | MAE | R² | MAE 개선율(기준선 대비) |
  |---|---|---|---|---|---|
  | 랜덤포레스트 (기존 4개) | 4 | 1.3075 | 1.0269 | 0.270 | 21.2% |
  | 선형회귀 + FP512 | 516 | 1.1429 | 0.9166 | 0.442 | 29.7% |
  | **랜덤포레스트 + FP512** | **516** | **0.8885** | **0.6644** | **0.663** | **49.1%** |
  | XGBoost + FP512 | 516 | 0.9611 | 0.7589 | 0.606 | 41.8% |

- **랜덤포레스트+FP512가 최종 최고 모델**: MAE 1.027→0.664, R² 0.27→0.66로 대폭 개선. MAE÷표준편차가 0.67→0.43으로 내려와 "실전에서 어느 정도 참고할 만한 수준"으로 격상
- 결론: 물리화학 특성 4개만으로는 부족했던 예측력이 구조 정보(fingerprint) 추가로 크게 개선됨 — 초기 가설("SMILES 기반 feature 확장 시 설명력 개선 예상")이 실제로 확인됨

### 18. 최종 모델 변수 중요도 확인 (커닝 컬럼 재검증)
- `scripts/08_feature_importance.py` 작성 — 랜덤포레스트+FP512 재학습 후 `feature_importances_` 순위화
- 상위 3위: `MW`(0.1129, 1위), `fp_428`(0.0703, 2위), `LogP`(0.0347, 3위). 기존 4개 특성 전부 전체 516개 중 상위 10위 안(`NumHAcceptors` 7위, `NumHDonors` 10위)
- 출력: `outputs/day6/feature_importance_top20.png`(그래프), `outputs/day6/feature_importance_full.csv`(전체 516개 순위)
- **판단: "상식과 맞다"로 결론** — 1~3위가 전부 화학적으로 말이 되는 특성이고, 애초에 정답 유출 컬럼(`standard_value`/`class`)은 1단계에서 파일 자체에서 삭제돼 있어 커닝이 구조적으로 불가능함. 중요도도 한 컬럼에 몰리지 않고 골고루 분산 → 커닝 의심 없음, 2단계로 돌아갈 필요 없음

### 19. 예측이 가장 크게 빗나간 5개 행 분석
- `scripts/09_worst_residuals.py` 작성 — test에서 절대오차 상위 5개 추출 (`outputs/day6/worst_residuals_top5.csv`)
- 공통점: 5개 전부 `NumHDonors=2`(중앙값 수준, 이상치 아님), `MW`/`LogP`도 데이터 평균권 — 즉 "특이한 값이라 못 맞힌 게" 아니라 "평범해 보이는데 실제 효능이 예외적인" 경우
- 5개 중 4개가 과대예측(실제로는 거의 비활성인데 모델은 효능 좋다고 예측), 이 4개는 SMILES에 흔한 키나아제 억제제 힌지결합 골격(`ncnc`, 아미노피리미딘/퓨린계)을 공유 → **"activity cliff"**(구조는 흔한데 실측 효능만 예외적인 경우)로 판단. 앞서 그대로 두기로 한 `NumHDonors` 이상치(최대 37)는 이 5개 안에 없음 → 8번 판단(이상치 유지)이 맞았음을 재확인

### 20. 비전문가용 분석 리포트 작성
- `docs/problem_definition.md`(v0→v1) 기반으로 `docs/analysis_report.md` 작성 — 데이터 선정 이유, 문제 정의 변화, 발견한 문제와 판단, 3가지 질문에 대한 답(상식과 일치/의외/미확인), 기준선 대비 성능, 다음 단계까지 6개 섹션, 전문용어 최소화 + 실제 판단 근거 위주로 서술

### 21. README 하나만으로 재현 가능한지 자체 판정 + 보완
- "처음 보는 사람" 관점에서 재현성 점검 → **판정: 부분적으로 가능**. 원인 두 가지:
  1. 실행이 막히는 것: `requirements.txt` 없음, `rdkit` 설치 과정 미문서화, 실행 순서 안내 없음(README "재현 방법"이 빈 placeholder), 스크립트가 상대경로 사용이라 실행 위치 조건 누락
  2. README만 읽고 헷갈리는 것: 폴더 구조가 실제와 다름(존재하지 않는 `problem_definition_and_hypotheses.md` 언급), 진행상황 체크리스트에 fingerprint 이후 결과가 전혀 반영 안 돼 최종 모델을 오해할 소지
- **보완 조치**: `requirements.txt` 생성(현재 환경 버전 고정: pandas 3.0.5/numpy 2.5.1/matplotlib 3.11.1/scipy 1.18.0/scikit-learn 1.9.0/xgboost 3.4.0/rdkit 2026.3.5), README 폴더 구조/진행상황/타깃 섹션을 현재 상태로 갱신, "재현 방법"에 실행 순서(01→05→06→07→08→09, 02~04는 선택)와 주의사항(작업 디렉토리, 한글 폰트가 Windows 전용) 명시

---

## 현재 상태 (다음 세션 시작 시 여기부터 확인)

- **완료**: 문제 정의(v0→v1), 가설 수립, 구조파악(SOP 2단계), 정답 유출 진단·처리(삭제 실행), 분자 중복 진단, 분석 주제 확정, 정제본 생성, 타깃 분포 확인, EDA 질문 3가지 확정 및 그래프, 타깃-변수 관계 그래프 3장, `GroupShuffleSplit` train/test 분할 및 공식 기준선 확정, 모델 3종 학습·비교, SMILES fingerprint 추가 및 최종 모델 확정, 변수 중요도·최악의 예측 분석, 비전문가용 리포트 작성, **README 재현성 점검 및 보완(`requirements.txt` 추가, 문서 갱신)**
- **확정된 방향**: 타깃 `pIC50`, 기본 feature `MW`/`LogP`/`NumHDonors`/`NumHAcceptors` + `canonical_smiles` 기반 Morgan fingerprint(512비트)
- **공식 기준선**: RMSE 1.5308 / MAE 1.3040 / R² -0.0002 (`outputs/day6/baseline.csv`)
- **최종 최고 모델**: 랜덤포레스트 + FP512 (MAE 0.6644 / RMSE 0.8885 / R² 0.6631) — 성공 기준(MAE<1.30) 크게 상회 달성, 변수 중요도 검증상 커닝 의심 없음
- **산출물**: `scripts/01_preprocess.py` ~ `scripts/09_worst_residuals.py`, `requirements.txt`, `data/processed/kinase_features_clean.csv`, `data/processed/train.csv`, `data/processed/test.csv`, `outputs/day6/*.png`, `outputs/day6/baseline.csv`, `outputs/day6/model_comparison.csv`, `outputs/day6/model_comparison_with_fingerprint.csv`, `outputs/day6/feature_importance_full.csv`, `outputs/day6/worst_residuals_top5.csv`, `docs/analysis_report.md`
- **성공 기준**: 테스트 MAE < 1.30 — **랜덤포레스트+FP512로 크게 달성(0.664)**
- **재현성**: `requirements.txt` + README "재현 방법" 정비로 실행 가능한 상태로 보완 완료. 단, 아직 다른 컴퓨터에서 실제로 처음부터 끝까지 돌려서 검증(dry-run)해본 적은 없음
- **다음 할 일**:
  1. (선택) 하이퍼파라미터 튜닝으로 랜덤포레스트/XGBoost 성능 추가 개선 여부 검토
  2. (선택) fingerprint 비트 수(512→1024/2048) 또는 radius 조정 시 성능 변화 확인
  3. (선택) "activity cliff" 케이스(19번) 별도 심화 조사
  4. SOP 9~10단계 신뢰성 검증 마무리(다른 분할에서도 비슷한 성능 나오는지 등) — 아직 안 함
