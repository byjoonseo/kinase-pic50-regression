"""
최종 최적 모델(랜덤포레스트 + FP512)을 다시 학습해서 변수 중요도 순위를
그래프로 그린다.

fingerprint 비트 하나하나는 사람이 읽을 수 없는 구조 조각이라, "fp_123"처럼
그대로 라벨링하되 상위 20개만 보여준다. 기존 4개 물리화학 특성은 원래
이름 그대로 표시해 눈에 띄게 한다.

입력: data/processed/train.csv, data/processed/test.csv
출력: outputs/day6/feature_importance_top20.png
      outputs/day6/feature_importance_full.csv (전체 516개 순위)
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from sklearn.ensemble import RandomForestRegressor

RDLogger.DisableLog("rdApp.*")

plt.rcParams["font.family"] = "Malgun Gothic"
plt.rcParams["axes.unicode_minus"] = False

TARGET = "pIC50"
BASE_FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]
N_BITS = 512
RADIUS = 2
RANDOM_STATE = 42
TOP_N = 20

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
y_train = train_df[TARGET]

rf = RandomForestRegressor(n_estimators=300, random_state=RANDOM_STATE, n_jobs=-1)
rf.fit(X_train, y_train)

importance = pd.DataFrame({
    "feature": X_train.columns,
    "importance": rf.feature_importances_,
}).sort_values("importance", ascending=False).reset_index(drop=True)
importance.to_csv("outputs/day6/feature_importance_full.csv", index=False)

top = importance.head(TOP_N).iloc[::-1]  # 가로 막대는 아래->위로 그려지므로 뒤집음
colors = ["#C44E52" if f in BASE_FEATURES else "#4C72B0" for f in top["feature"]]

fig, ax = plt.subplots(figsize=(8, 8))
ax.barh(top["feature"], top["importance"], color=colors)
ax.set_xlabel("중요도 (feature_importances_)")
ax.set_title(f"랜덤포레스트+FP512 변수 중요도 상위 {TOP_N}개\n(빨강=기존 물리화학 특성, 파랑=SMILES fingerprint 비트)")
fig.tight_layout()
fig.savefig("outputs/day6/feature_importance_top20.png", dpi=150)

print(f"기존 4개 특성의 중요도 순위:")
for f in BASE_FEATURES:
    rank = importance.index[importance["feature"] == f][0] + 1
    val = importance.loc[importance["feature"] == f, "importance"].values[0]
    print(f"  {f}: 전체 {len(importance)}개 중 {rank}위 (중요도={val:.4f})")
print()
print("상위 10개:")
print(importance.head(10).to_string(index=False))
print()
print("저장 완료: outputs/day6/feature_importance_top20.png, outputs/day6/feature_importance_full.csv")
