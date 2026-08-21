"""
SMILES(canonical_smiles) 구조를 Morgan fingerprint(ECFP)로 변환해
기존 4개 물리화학 특성에 추가하고, 성능이 개선되는지 확인한다.

fingerprint: radius=2, nBits=512 (표준 ECFP4 설정)
입력 변수: 기존 4개(MW/LogP/NumHDonors/NumHAcceptors) + fingerprint 512비트
  -> 기존 특성을 버리지 않고 "구조 정보를 추가"하는 방식(가장 흔한 QSAR 접근)

train/test는 기존 GroupShuffleSplit 분할(train.csv/test.csv) 그대로 재사용
-> 분자 단위로 이미 분리돼 있어 fingerprint를 추가해도 누수 위험 없음

입력: data/processed/train.csv, data/processed/test.csv
출력: outputs/day6/model_comparison_with_fingerprint.csv
"""
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from sklearn.linear_model import LinearRegression
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
from xgboost import XGBRegressor

TARGET = "pIC50"
BASE_FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]
N_BITS = 512
RADIUS = 2
RANDOM_STATE = 42

train_df = pd.read_csv("data/processed/train.csv")
test_df = pd.read_csv("data/processed/test.csv")


def smiles_to_fp(smiles_series):
    fps = []
    n_invalid = 0
    for smi in smiles_series:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            fps.append(np.zeros(N_BITS, dtype=int))
            n_invalid += 1
            continue
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, RADIUS, nBits=N_BITS)
        fps.append(np.array(fp))
    return np.array(fps), n_invalid


fp_train, n_invalid_train = smiles_to_fp(train_df["canonical_smiles"])
fp_test, n_invalid_test = smiles_to_fp(test_df["canonical_smiles"])
print(f"train SMILES 파싱 실패: {n_invalid_train}/{len(train_df)}")
print(f"test SMILES 파싱 실패: {n_invalid_test}/{len(test_df)}")

fp_cols = [f"fp_{i}" for i in range(N_BITS)]
fp_train_df = pd.DataFrame(fp_train, columns=fp_cols, index=train_df.index)
fp_test_df = pd.DataFrame(fp_test, columns=fp_cols, index=test_df.index)

X_train = pd.concat([train_df[BASE_FEATURES], fp_train_df], axis=1)
X_test = pd.concat([test_df[BASE_FEATURES], fp_test_df], axis=1)
y_train, y_test = train_df[TARGET], test_df[TARGET]


def evaluate(y_true, y_pred):
    rmse = np.sqrt(mean_squared_error(y_true, y_pred))
    mae = mean_absolute_error(y_true, y_pred)
    r2 = r2_score(y_true, y_pred)
    return rmse, mae, r2


results = []

baseline_pred = np.full_like(y_test, fill_value=y_train.mean(), dtype=float)
rmse, mae, r2 = evaluate(y_test, baseline_pred)
results.append({"model": "기준선(train 평균)", "n_features": 0, "RMSE": rmse, "MAE": mae, "R2": r2})

lr = LinearRegression()
lr.fit(X_train, y_train)
rmse, mae, r2 = evaluate(y_test, lr.predict(X_test))
results.append({"model": "선형회귀 + FP512", "n_features": X_train.shape[1], "RMSE": rmse, "MAE": mae, "R2": r2})

rf = RandomForestRegressor(n_estimators=300, random_state=RANDOM_STATE, n_jobs=-1)
rf.fit(X_train, y_train)
rmse, mae, r2 = evaluate(y_test, rf.predict(X_test))
results.append({"model": "랜덤포레스트 + FP512", "n_features": X_train.shape[1], "RMSE": rmse, "MAE": mae, "R2": r2})

xgb = XGBRegressor(
    n_estimators=300, max_depth=5, learning_rate=0.05,
    subsample=0.8, colsample_bytree=0.8, random_state=RANDOM_STATE,
)
xgb.fit(X_train, y_train)
rmse, mae, r2 = evaluate(y_test, xgb.predict(X_test))
results.append({"model": "XGBoost + FP512", "n_features": X_train.shape[1], "RMSE": rmse, "MAE": mae, "R2": r2})

# 기존(FP 없는) 모델 결과와 나란히 비교하기 위해 이전 결과 불러와서 합침
prev = pd.read_csv("outputs/day6/model_comparison.csv")[["model", "RMSE", "MAE", "R2"]]
prev["n_features"] = 4
prev.loc[prev["model"] == "기준선(train 평균)", "n_features"] = 0
combined = pd.concat([prev, pd.DataFrame(results)[["model", "n_features", "RMSE", "MAE", "R2"]]], ignore_index=True)
combined = combined.drop_duplicates(subset="model", keep="last")
baseline_row = combined[combined["model"] == "기준선(train 평균)"].iloc[0]
combined["MAE_개선율(%)"] = (1 - combined["MAE"] / baseline_row["MAE"]) * 100
combined["RMSE_개선율(%)"] = (1 - combined["RMSE"] / baseline_row["RMSE"]) * 100

combined.to_csv("outputs/day6/model_comparison_with_fingerprint.csv", index=False)

print()
print(combined.to_string(index=False))
print()
print("저장 완료: outputs/day6/model_comparison_with_fingerprint.csv")
