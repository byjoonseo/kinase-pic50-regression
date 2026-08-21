"""
모델링 전 기준선(baseline)을 잡는다.

train/test는 단순 랜덤 8:2가 아니라 molecule_chembl_id 기준
GroupShuffleSplit으로 나눈다 (동일 분자가 최대 6번 중복 등장 ->
그룹 없이 나누면 같은 분자가 양쪽에 걸쳐 들어가 점수가 부풀려짐).

기준선 = 평가용(test) 전부를 "훈련용(train)의 pIC50 평균값"으로 찍었을 때의
RMSE / MAE / R^2. 앞으로 만드는 모든 모델은 이 숫자와 비교한다.

입력: data/processed/kinase_features_clean.csv
출력: data/processed/train.csv, data/processed/test.csv
      outputs/day6/baseline.csv
"""
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score

IN_PATH = "data/processed/kinase_features_clean.csv"
TRAIN_PATH = "data/processed/train.csv"
TEST_PATH = "data/processed/test.csv"
OUT_PATH = "outputs/day6/baseline.csv"
TARGET = "pIC50"
GROUP_COL = "molecule_chembl_id"
RANDOM_STATE = 42

df = pd.read_csv(IN_PATH)

splitter = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=RANDOM_STATE)
train_idx, test_idx = next(splitter.split(df, groups=df[GROUP_COL]))
train_df = df.iloc[train_idx]
test_df = df.iloc[test_idx]

# 그룹 분할 검증: 동일 분자가 양쪽에 동시에 들어가지 않았는지 확인
overlap = set(train_df[GROUP_COL]) & set(test_df[GROUP_COL])
assert len(overlap) == 0, f"train/test에 겹치는 분자 {len(overlap)}개 발견"

train_df.to_csv(TRAIN_PATH, index=False)
test_df.to_csv(TEST_PATH, index=False)

y_train = train_df[TARGET]
y_test = test_df[TARGET]

train_mean = y_train.mean()
y_pred = np.full_like(y_test, fill_value=train_mean, dtype=float)

rmse = np.sqrt(mean_squared_error(y_test, y_pred))
mae = mean_absolute_error(y_test, y_pred)
r2 = r2_score(y_test, y_pred)

result = pd.DataFrame([{
    "n_train": len(train_df),
    "n_test": len(test_df),
    "train_pIC50_mean": train_mean,
    "RMSE": rmse,
    "MAE": mae,
    "R2": r2,
}])
result.to_csv(OUT_PATH, index=False)

print(f"train: {len(train_df)}행 ({len(train_df)/len(df)*100:.1f}%), 고유 분자 {train_df[GROUP_COL].nunique()}개")
print(f"test:  {len(test_df)}행 ({len(test_df)/len(df)*100:.1f}%), 고유 분자 {test_df[GROUP_COL].nunique()}개")
print(f"train/test 분자 중복: {len(overlap)}개 (0이어야 정상)")
print()
print(f"train pIC50 평균: {train_mean:.4f}")
print(f"test pIC50 평균:  {y_test.mean():.4f}")
print()
print(f"기준선 RMSE: {rmse:.4f}")
print(f"기준선 MAE:  {mae:.4f}")
print(f"기준선 R^2:  {r2:.4f}")
print()
print(f"저장 완료: {TRAIN_PATH}, {TEST_PATH}, {OUT_PATH}")
