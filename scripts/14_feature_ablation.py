"""
검증 항목 3 — descriptor-only vs fingerprint-only vs descriptor+fingerprint 비교

구조 정보(fingerprint)가 실제로 성능에 얼마나 기여하는지 정량적으로
확인한다. 범위는 랜덤포레스트(최종 모델)로 한정 — 3개 특성 조합 x 5-fold
= 15회 학습(사용자 확인 후 결정한 범위. 3모델 전부 돌리면 45회로 훨씬
오래 걸림). 하이퍼파라미터는 기존과 동일(n_estimators=300), 튜닝하지 않음.

입력: data/processed/kinase_features_clean.csv, data/processed/fingerprints_512.npy
출력: outputs/day6/feature_ablation.csv
"""
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score

TARGET = "pIC50"
BASE_FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]
GROUP_COL = "molecule_chembl_id"
RANDOM_STATE = 42
N_SPLITS = 5

df = pd.read_csv("data/processed/kinase_features_clean.csv")
fp = np.load("data/processed/fingerprints_512.npy")
fp_cols = [f"fp_{i}" for i in range(fp.shape[1])]
fp_df = pd.DataFrame(fp, columns=fp_cols, index=df.index)
y_all = df[TARGET]
groups = df[GROUP_COL]

FEATURE_SETS = {
    "descriptor-only (4개)": df[BASE_FEATURES],
    "fingerprint-only (512개)": fp_df,
    "descriptor+fingerprint (516개)": pd.concat([df[BASE_FEATURES], fp_df], axis=1),
}

gkf = GroupKFold(n_splits=N_SPLITS)
folds = list(gkf.split(df, y_all, groups=groups))

results = []
for set_name, X_all in FEATURE_SETS.items():
    fold_metrics = []
    for fold_i, (train_idx, test_idx) in enumerate(folds, start=1):
        X_train, X_test = X_all.iloc[train_idx], X_all.iloc[test_idx]
        y_train, y_test = y_all.iloc[train_idx], y_all.iloc[test_idx]

        rf = RandomForestRegressor(n_estimators=300, random_state=RANDOM_STATE, n_jobs=-1)
        rf.fit(X_train, y_train)
        pred = rf.predict(X_test)

        rmse = np.sqrt(mean_squared_error(y_test, pred))
        mae = mean_absolute_error(y_test, pred)
        r2 = r2_score(y_test, pred)
        fold_metrics.append({"RMSE": rmse, "MAE": mae, "R2": r2})
        print(f"[{set_name}] fold {fold_i}: RMSE={rmse:.4f} MAE={mae:.4f} R2={r2:.4f}")

    fm = pd.DataFrame(fold_metrics)
    results.append({
        "feature_set": set_name,
        "n_features": X_all.shape[1],
        "CV_RMSE_mean": fm["RMSE"].mean(), "CV_RMSE_std": fm["RMSE"].std(),
        "CV_MAE_mean": fm["MAE"].mean(), "CV_MAE_std": fm["MAE"].std(),
        "CV_R2_mean": fm["R2"].mean(), "CV_R2_std": fm["R2"].std(),
    })

result_df = pd.DataFrame(results)
result_df.to_csv("outputs/day6/feature_ablation.csv", index=False)

print()
print(result_df.to_string(index=False))
print()
print("저장 완료: outputs/day6/feature_ablation.csv")
