"""
정제본(data/processed/kinase_features_clean.csv)에서 타깃 pIC50의 분포를
확인한다: 히스토그램 저장 + 기초통계(평균/중앙값/최소/최대/표준편차) +
치우침(왜도) 진단.

입력: data/processed/kinase_features_clean.csv
출력: outputs/day6/pIC50_distribution.png
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import skew

plt.rcParams["font.family"] = "Malgun Gothic"
plt.rcParams["axes.unicode_minus"] = False

TARGET = "pIC50"
IN_PATH = "data/processed/kinase_features_clean.csv"
OUT_PATH = "outputs/day6/pIC50_distribution.png"

df = pd.read_csv(IN_PATH)
y = df[TARGET]

stats = {
    "평균(mean)": y.mean(),
    "중앙값(median)": y.median(),
    "최소(min)": y.min(),
    "최대(max)": y.max(),
    "표준편차(std)": y.std(),
    "왜도(skewness)": skew(y),
}

print(f"=== {TARGET} 기초통계 (n={len(y)}) ===")
for k, v in stats.items():
    print(f"{k}: {v:.4f}")

fig, ax = plt.subplots(figsize=(8, 5))
ax.hist(y, bins=60, color="#4C72B0", edgecolor="white")
ax.axvline(stats["평균(mean)"], color="red", linestyle="--", label=f"평균 = {stats['평균(mean)']:.2f}")
ax.axvline(stats["중앙값(median)"], color="green", linestyle="--", label=f"중앙값 = {stats['중앙값(median)']:.2f}")
ax.set_title(f"pIC50 분포 (n={len(y)}, 왜도={stats['왜도(skewness)']:.2f})")
ax.set_xlabel("pIC50")
ax.set_ylabel("빈도")
ax.legend()
fig.tight_layout()
fig.savefig(OUT_PATH, dpi=150)

print(f"\n저장 완료: {OUT_PATH}")
