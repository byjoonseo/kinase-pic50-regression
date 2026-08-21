"""
SOP 10단계 신뢰성 검증: 5-fold 교차검증으로 단일 분할 결과가 우연이 아닌지 재확인.

주의: SOP 원문은 단순 KFold를 쓰라고 되어 있지만, 이 데이터는 동일 분자가
최대 6번 중복 등장한다(molecule_chembl_id 기준). 단순 KFold를 쓰면 05번
단계에서 GroupShuffleSplit으로 애써 막았던 데이터 누수가 재발한다. 그래서
분자 단위로 묶어서 나누는 GroupKFold를 대신 쓴다.

대상 모델: 최종 최고 모델(랜덤포레스트 + FP512)
입력: data/processed/kinase_features_clean.csv (train+test 합친 전체 데이터)
출력: outputs/day6/cv_5fold_results.csv
"""
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score

RDLogger.DisableLog("rdApp.*")

TARGET = "pIC50"
BASE_FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]
GROUP_COL = "molecule_chembl_id"
N_BITS = 512
RADIUS = 2
RANDOM_STATE = 42
N_SPLITS = 5

df = pd.read_csv("data/processed/kinase_features_clean.csv")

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


fp_cols = [f"fp_{i}" for i in range(N_BITS)]
fp_all = smiles_to_fp(df["canonical_smiles"])
X_all = pd.concat([df[BASE_FEATURES], pd.DataFrame(fp_all, columns=fp_cols, index=df.index)], axis=1)
y_all = df[TARGET]
groups = df[GROUP_COL]

gkf = GroupKFold(n_splits=N_SPLITS)
fold_results = []

for fold_i, (train_idx, test_idx) in enumerate(gkf.split(X_all, y_all, groups=groups), start=1):
    X_train, X_test = X_all.iloc[train_idx], X_all.iloc[test_idx]
    y_train, y_test = y_all.iloc[train_idx], y_all.iloc[test_idx]

    overlap = set(groups.iloc[train_idx]) & set(groups.iloc[test_idx])
    assert len(overlap) == 0, f"fold {fold_i}: train/test 분자 중복 {len(overlap)}개"

    rf = RandomForestRegressor(n_estimators=300, random_state=RANDOM_STATE, n_jobs=-1)
    rf.fit(X_train, y_train)
    pred = rf.predict(X_test)

    rmse = np.sqrt(mean_squared_error(y_test, pred))
    mae = mean_absolute_error(y_test, pred)
    r2 = r2_score(y_test, pred)
    fold_results.append({"fold": fold_i, "n_train": len(train_idx), "n_test": len(test_idx),
                          "RMSE": rmse, "MAE": mae, "R2": r2})
    print(f"fold {fold_i}: n_test={len(test_idx)}, RMSE={rmse:.4f}, MAE={mae:.4f}, R2={r2:.4f}")

result_df = pd.DataFrame(fold_results)
summary = pd.DataFrame([{
    "fold": "평균±표준편차",
    "n_train": "-", "n_test": "-",
    "RMSE": f"{result_df['RMSE'].mean():.4f} ± {result_df['RMSE'].std():.4f}",
    "MAE": f"{result_df['MAE'].mean():.4f} ± {result_df['MAE'].std():.4f}",
    "R2": f"{result_df['R2'].mean():.4f} ± {result_df['R2'].std():.4f}",
}])
final = pd.concat([result_df, summary], ignore_index=True)
final.to_csv("outputs/day6/cv_5fold_results.csv", index=False)

print()
print(final.to_string(index=False))
print()
print(f"단일 분할(05~07번 단계) 결과: RMSE 0.8885 / MAE 0.6644 / R2 0.6631")
print(f"5-fold 평균: RMSE {result_df['RMSE'].mean():.4f} / MAE {result_df['MAE'].mean():.4f} / R2 {result_df['R2'].mean():.4f}")
print()
print("저장 완료: outputs/day6/cv_5fold_results.csv")
