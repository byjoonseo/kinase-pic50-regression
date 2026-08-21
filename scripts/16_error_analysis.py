"""
검증 항목 5 — 모델 오차 분석

1) 절대오차(absolute error) 상위 화합물 확인 (09번 스크립트의 top5를 top20으로 확장)
2) 예측 오차와 MW/LogP/NumHDonors/NumHAcceptors의 상관관계 확인
3) 반복 측정 편차(12번 스크립트)가 큰 화합물이 예측 오차도 큰지 확인
   -> group 분할 특성상 한 화합물의 반복 측정 행은 전부 train 아니면
      전부 test 한쪽에만 들어간다. 그래서 test에 들어간 반복측정 화합물만
      대상으로, "화합물 내부 pIC50 표준편차(실험 잡음)" vs
      "그 화합물 예측들의 평균 절대오차"를 화합물 단위로 상관분석한다.

입력: data/processed/kinase_features_clean.csv, data/processed/fingerprints_512.npy
출력: outputs/day6/error_analysis_top20.csv
      outputs/day6/error_vs_variability.csv
"""
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupShuffleSplit
from sklearn.ensemble import RandomForestRegressor

TARGET = "pIC50"
BASE_FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]
GROUP_COL = "molecule_chembl_id"
RANDOM_STATE = 42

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
pred = rf.predict(X_test)

test_result = df.loc[test_idx, ["molecule_chembl_id"] + BASE_FEATURES].copy()
test_result["실제값"] = y_test.values
test_result["예측값"] = pred
test_result["오차"] = test_result["예측값"] - test_result["실제값"]
test_result["절대오차"] = test_result["오차"].abs()

# --- 1) 절대오차 상위 20개 ---
top20 = test_result.sort_values("절대오차", ascending=False).head(20)
top20.to_csv("outputs/day6/error_analysis_top20.csv", index=False)
print("=== 절대오차 상위 20개 ===")
print(top20[["molecule_chembl_id", "MW", "LogP", "NumHDonors", "NumHAcceptors", "실제값", "예측값", "절대오차"]].to_string(index=False))

# --- 2) 오차와 descriptor의 상관관계 ---
print("\n=== 절대오차와 descriptor의 상관계수 ===")
for col in BASE_FEATURES:
    corr = test_result[col].corr(test_result["절대오차"])
    print(f"  절대오차 vs {col}: {corr:.4f}")

# --- 3) 반복측정 편차 vs 예측오차 (화합물 단위) ---
counts = test_result.groupby("molecule_chembl_id").size()
repeated_in_test = counts[counts >= 2].index
print(f"\ntest에 반복측정 화합물(2회 이상): {len(repeated_in_test)}개")

if len(repeated_in_test) > 0:
    rep_test = test_result[test_result["molecule_chembl_id"].isin(repeated_in_test)]
    agg = rep_test.groupby("molecule_chembl_id").agg(
        실측_표준편차=("실제값", "std"),
        평균_절대오차=("절대오차", "mean"),
        n=("실제값", "count"),
    )
    agg.to_csv("outputs/day6/error_vs_variability.csv")
    corr = agg["실측_표준편차"].corr(agg["평균_절대오차"])
    print(f"화합물 내부 실측 표준편차 vs 평균 절대오차, 상관계수: {corr:.4f}")
    print(agg.sort_values("실측_표준편차", ascending=False).head(10).to_string())
else:
    print("test 안에 반복측정 화합물이 없어 이 비교는 생략")

print("\n저장 완료: outputs/day6/error_analysis_top20.csv, outputs/day6/error_vs_variability.csv")
