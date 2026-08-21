"""
정제본(train.csv/test.csv)으로 pIC50을 예측하는 모델 3종을 만들고
기준선과 함께 비교표를 만든다: 선형회귀 / 랜덤포레스트 / XGBoost

입력 변수: MW, LogP, NumHDonors, NumHAcceptors
  -> CLAUDE.md에서 이미 확정된 4개. 화합물의 실험 전 계산 가능한
  물리화학적 특성이면서(=쓸모 있는 스크리닝 입력), pIC50과 결정론적/파생
  관계(정답 유출)가 없는 유일한 후보군이라 그대로 사용.

범주형 변수 처리: 없음. 원본의 유일한 범주형 컬럼인 `class`는
pIC50을 구간화한 값이라 정답 유출로 이미 제외했고(scripts/01_preprocess.py),
`molecule_chembl_id`/`canonical_smiles`는 초고카디널리티 식별자/구조식
텍스트라 원-핫 인코딩 대상이 아니라서 인코딩 자체가 필요 없었음.

입력: data/processed/train.csv, data/processed/test.csv
출력: outputs/day6/model_comparison.csv
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
from xgboost import XGBRegressor

TARGET = "pIC50"
FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]
RANDOM_STATE = 42

train_df = pd.read_csv("data/processed/train.csv")
test_df = pd.read_csv("data/processed/test.csv")

X_train, y_train = train_df[FEATURES], train_df[TARGET]
X_test, y_test = test_df[FEATURES], test_df[TARGET]


def evaluate(y_true, y_pred):
    rmse = np.sqrt(mean_squared_error(y_true, y_pred))
    mae = mean_absolute_error(y_true, y_pred)
    r2 = r2_score(y_true, y_pred)
    return rmse, mae, r2


results = []

# --- 기준선: train 평균으로 test 전부 예측 ---
baseline_pred = np.full_like(y_test, fill_value=y_train.mean(), dtype=float)
rmse, mae, r2 = evaluate(y_test, baseline_pred)
results.append({"model": "기준선(train 평균)", "RMSE": rmse, "MAE": mae, "R2": r2})

# --- 선형회귀 ---
lr = LinearRegression()
lr.fit(X_train, y_train)
rmse, mae, r2 = evaluate(y_test, lr.predict(X_test))
results.append({"model": "선형회귀", "RMSE": rmse, "MAE": mae, "R2": r2})

# --- 랜덤포레스트 ---
rf = RandomForestRegressor(n_estimators=300, random_state=RANDOM_STATE, n_jobs=-1)
rf.fit(X_train, y_train)
rmse, mae, r2 = evaluate(y_test, rf.predict(X_test))
results.append({"model": "랜덤포레스트", "RMSE": rmse, "MAE": mae, "R2": r2})

# --- XGBoost ---
xgb = XGBRegressor(
    n_estimators=300, max_depth=5, learning_rate=0.05,
    subsample=0.8, colsample_bytree=0.8, random_state=RANDOM_STATE,
)
xgb.fit(X_train, y_train)
rmse, mae, r2 = evaluate(y_test, xgb.predict(X_test))
results.append({"model": "XGBoost", "RMSE": rmse, "MAE": mae, "R2": r2})

result_df = pd.DataFrame(results)
result_df.to_csv("outputs/day6/model_comparison.csv", index=False)

print(result_df.to_string(index=False))
print()
print("저장 완료: outputs/day6/model_comparison.csv")
