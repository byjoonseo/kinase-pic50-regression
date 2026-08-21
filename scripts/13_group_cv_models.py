"""
검증 항목 2 — Group 기반 5-fold 교차검증으로 3개 모델 동일 조건 비교

동일 molecule이 train/validation에 동시에 들어가지 않도록 GroupKFold
사용(molecule_chembl_id 기준). 특성 세트는 최종 모델과 동일(기본
descriptor 4개 + Morgan fingerprint 512비트). 하이퍼파라미터는 기존
스크립트(06, 07번)에서 쓴 값 그대로 유지 — 튜닝하지 않음.

GroupKFold는 random_state를 받지 않고 group 배열만으로 fold를 결정하는
결정론적 분할이라, 이 스크립트가 만드는 fold는 이미 실행된
scripts/10_cross_validation.py(랜덤포레스트 단독 버전)와 동일한 fold가
된다 — 두 결과의 랜덤포레스트 수치가 같은지로 교차 검증도 가능하다.

입력: data/processed/kinase_features_clean.csv, data/processed/fingerprints_512.npy
출력: outputs/day6/group_cv_model_comparison.csv
"""
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import LinearRegression
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
from xgboost import XGBRegressor

TARGET = "pIC50"
BASE_FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]
GROUP_COL = "molecule_chembl_id"
RANDOM_STATE = 42
N_SPLITS = 5

df = pd.read_csv("data/processed/kinase_features_clean.csv")
fp = np.load("data/processed/fingerprints_512.npy")
fp_cols = [f"fp_{i}" for i in range(fp.shape[1])]
X_all = pd.concat([df[BASE_FEATURES], pd.DataFrame(fp, columns=fp_cols, index=df.index)], axis=1)
y_all = df[TARGET]
groups = df[GROUP_COL]

MODELS = {
    "선형회귀": lambda: LinearRegression(),
    "랜덤포레스트": lambda: RandomForestRegressor(n_estimators=300, random_state=RANDOM_STATE, n_jobs=-1),
    "XGBoost": lambda: XGBRegressor(
        n_estimators=300, max_depth=5, learning_rate=0.05,
        subsample=0.8, colsample_bytree=0.8, random_state=RANDOM_STATE,
    ),
}

# 단일 분할(05~07번 단계) 결과 - 비교 참고용, 재계산 아님
SINGLE_SPLIT = {
    "선형회귀": {"RMSE": 1.1429, "MAE": 0.9166, "R2": 0.4425},
    "랜덤포레스트": {"RMSE": 0.8885, "MAE": 0.6644, "R2": 0.6631},
    "XGBoost": {"RMSE": 0.9611, "MAE": 0.7589, "R2": 0.6058},
}

gkf = GroupKFold(n_splits=N_SPLITS)
folds = list(gkf.split(X_all, y_all, groups=groups))

all_rows = []
for model_name, model_fn in MODELS.items():
    fold_metrics = []
    for fold_i, (train_idx, test_idx) in enumerate(folds, start=1):
        X_train, X_test = X_all.iloc[train_idx], X_all.iloc[test_idx]
        y_train, y_test = y_all.iloc[train_idx], y_all.iloc[test_idx]

        overlap = set(groups.iloc[train_idx]) & set(groups.iloc[test_idx])
        assert len(overlap) == 0, f"{model_name} fold {fold_i}: 분자 중복 {len(overlap)}개"

        model = model_fn()
        model.fit(X_train, y_train)
        pred = model.predict(X_test)

        rmse = np.sqrt(mean_squared_error(y_test, pred))
        mae = mean_absolute_error(y_test, pred)
        r2 = r2_score(y_test, pred)
        fold_metrics.append({"RMSE": rmse, "MAE": mae, "R2": r2})
        print(f"[{model_name}] fold {fold_i}: RMSE={rmse:.4f} MAE={mae:.4f} R2={r2:.4f}")

    fm = pd.DataFrame(fold_metrics)
    single = SINGLE_SPLIT[model_name]
    all_rows.append({
        "model": model_name,
        "CV_RMSE_mean": fm["RMSE"].mean(), "CV_RMSE_std": fm["RMSE"].std(),
        "CV_MAE_mean": fm["MAE"].mean(), "CV_MAE_std": fm["MAE"].std(),
        "CV_R2_mean": fm["R2"].mean(), "CV_R2_std": fm["R2"].std(),
        "single_split_RMSE": single["RMSE"], "single_split_MAE": single["MAE"], "single_split_R2": single["R2"],
    })

result = pd.DataFrame(all_rows)
result.to_csv("outputs/day6/group_cv_model_comparison.csv", index=False)

print()
print(result.to_string(index=False))
print()
print("저장 완료: outputs/day6/group_cv_model_comparison.csv")
