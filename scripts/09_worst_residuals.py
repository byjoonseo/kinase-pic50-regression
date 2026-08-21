"""
최종 모델(랜덤포레스트+FP512)의 test 예측 중 실제값과 가장 크게
빗나간 상위 5개 행을 뽑아 공통점을 살펴본다.

입력: data/processed/train.csv, data/processed/test.csv
출력: outputs/day6/worst_residuals_top5.csv
"""
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from sklearn.ensemble import RandomForestRegressor

RDLogger.DisableLog("rdApp.*")

TARGET = "pIC50"
BASE_FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]
N_BITS = 512
RADIUS = 2
RANDOM_STATE = 42

train_df = pd.read_csv("data/processed/train.csv")
test_df = pd.read_csv("data/processed/test.csv")

gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=N_BITS)


def smiles_to_fp(smiles_series):
    fps = []
    for smi in smiles_series:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            fps.append(np.zeros(N_BITS, dtype=int))
            continue
        fps.append(np.array(gen.GetFingerprint(mol)))
    return np.array(fps)


fp_train = smiles_to_fp(train_df["canonical_smiles"])
fp_test = smiles_to_fp(test_df["canonical_smiles"])

fp_cols = [f"fp_{i}" for i in range(N_BITS)]
X_train = pd.concat(
    [train_df[BASE_FEATURES], pd.DataFrame(fp_train, columns=fp_cols, index=train_df.index)],
    axis=1,
)
X_test = pd.concat(
    [test_df[BASE_FEATURES], pd.DataFrame(fp_test, columns=fp_cols, index=test_df.index)],
    axis=1,
)
y_train = train_df[TARGET]
y_test = test_df[TARGET]

rf = RandomForestRegressor(n_estimators=300, random_state=RANDOM_STATE, n_jobs=-1)
rf.fit(X_train, y_train)
pred = rf.predict(X_test)

result = test_df[["molecule_chembl_id", "canonical_smiles"] + BASE_FEATURES + [TARGET]].copy()
result["예측값"] = pred
result["오차(예측-실제)"] = result["예측값"] - result[TARGET]
result["절대오차"] = result["오차(예측-실제)"].abs()
result = result.sort_values("절대오차", ascending=False)

worst5 = result.head(5)
worst5.to_csv("outputs/day6/worst_residuals_top5.csv", index=False)

print(worst5.to_string(index=False))
print()
print("=== 참고: test 전체 통계 ===")
print(f"test 전체 MW 평균: {test_df['MW'].mean():.1f}, 중앙값: {test_df['MW'].median():.1f}")
print(f"test 전체 pIC50 평균: {test_df[TARGET].mean():.2f}, 범위: {test_df[TARGET].min():.2f}~{test_df[TARGET].max():.2f}")
print()
print("저장 완료: outputs/day6/worst_residuals_top5.csv")
