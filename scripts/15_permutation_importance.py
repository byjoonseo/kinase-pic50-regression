"""
검증 항목 4 — Feature importance 재검토 (permutation importance 추가)

랜덤포레스트 기본 feature_importances_(불순도 감소량 기반)만 보면 다중공선성이
있는 특성끼리 중요도가 왜곡될 수 있다. permutation importance(테스트셋에서
한 특성을 무작위로 섞었을 때 MAE가 얼마나 나빠지는지)를 추가로 계산해서
비교한다.

train/test는 scripts/05_baseline.py와 동일한 GroupShuffleSplit(test_size=0.2,
random_state=42)을 kinase_features_clean.csv + 캐시된 fingerprint에 다시
적용해서 재현한다(결정론적이라 완전히 같은 분할이 나옴).

입력: data/processed/kinase_features_clean.csv, data/processed/fingerprints_512.npy
출력: outputs/day6/permutation_importance_top20.csv
"""
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupShuffleSplit
from sklearn.ensemble import RandomForestRegressor
from sklearn.inspection import permutation_importance

TARGET = "pIC50"
BASE_FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]
GROUP_COL = "molecule_chembl_id"
RANDOM_STATE = 42
N_REPEATS = 5
TOP_N = 20

df = pd.read_csv("data/processed/kinase_features_clean.csv")
fp = np.load("data/processed/fingerprints_512.npy")
fp_cols = [f"fp_{i}" for i in range(fp.shape[1])]
X_all = pd.concat([df[BASE_FEATURES], pd.DataFrame(fp, columns=fp_cols, index=df.index)], axis=1)
y_all = df[TARGET]

splitter = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=RANDOM_STATE)
train_idx, test_idx = next(splitter.split(df, groups=df[GROUP_COL]))
X_train, X_test = X_all.iloc[train_idx], X_all.iloc[test_idx]
y_train, y_test = y_all.iloc[train_idx], y_all.iloc[test_idx]

rf = RandomForestRegressor(n_estimators=300, random_state=RANDOM_STATE, n_jobs=-1)
rf.fit(X_train, y_train)

impurity_importance = pd.Series(rf.feature_importances_, index=X_train.columns, name="impurity_importance")

perm = permutation_importance(
    rf, X_test, y_test, n_repeats=N_REPEATS, random_state=RANDOM_STATE,
    n_jobs=-1, scoring="neg_mean_absolute_error",
)
perm_importance = pd.Series(perm.importances_mean, index=X_train.columns, name="permutation_importance_MAE증가량")
perm_std = pd.Series(perm.importances_std, index=X_train.columns, name="permutation_importance_std")

combined = pd.concat([impurity_importance, perm_importance, perm_std], axis=1)
combined = combined.sort_values("permutation_importance_MAE증가량", ascending=False)
combined.to_csv("outputs/day6/permutation_importance_top20.csv")

print("=== permutation importance 상위 20개 (테스트 MAE 증가량 기준) ===")
print(combined.head(TOP_N).to_string())

print("\n=== 기존 4개 descriptor의 두 방식 순위 비교 ===")
combined_ranked = combined.reset_index().rename(columns={"index": "feature"})
combined_ranked["perm_rank"] = combined_ranked["permutation_importance_MAE증가량"].rank(ascending=False).astype(int)
combined_ranked["impurity_rank"] = combined_ranked["impurity_importance"].rank(ascending=False).astype(int)
for f in BASE_FEATURES:
    row = combined_ranked[combined_ranked["feature"] == f].iloc[0]
    print(f"  {f}: impurity 기준 {int(row['impurity_rank'])}위 / permutation 기준 {int(row['perm_rank'])}위 "
          f"(permutation MAE 증가량={row['permutation_importance_MAE증가량']:.4f})")

print("\n저장 완료: outputs/day6/permutation_importance_top20.csv")
