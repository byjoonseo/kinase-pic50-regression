"""
정제본(kinase_features_clean.csv)에서 pIC50(타깃)과 관련 있어 보이는
변수들의 관계를 3장으로 정리한다.

주의: 원본의 `class` 컬럼은 pIC50을 구간화한 값이라 이미 정답 유출로
판정되어 정제본에서 제외했다(scripts/01_preprocess.py). 그래서 "범주 변수"
파트는 `class`를 다시 끌어오지 않고, 유출 없는 숫자 변수(MW)를 3구간으로
나눠 만든 파생 카테고리(저/중/고분자량)를 사용한다.

입력: data/processed/kinase_features_clean.csv
출력: outputs/day6/rel1_numeric_vs_target.png   (숫자 변수 4개 vs pIC50)
      outputs/day6/rel2_category_vs_target.png  (MW 3구간 범주별 pIC50 차이)
      outputs/day6/rel3_correlation_heatmap.png (전체 상관관계 히트맵)
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams["font.family"] = "Malgun Gothic"
plt.rcParams["axes.unicode_minus"] = False

IN_PATH = "data/processed/kinase_features_clean.csv"
OUT_DIR = "outputs/day6"
TARGET = "pIC50"
NUMERIC_FEATURES = ["MW", "LogP", "NumHDonors", "NumHAcceptors"]

df = pd.read_csv(IN_PATH)

# --- 1장: 숫자 변수와의 관계 (4개 feature vs pIC50, 산점도 + 구간별 평균선) ---
fig, axes = plt.subplots(2, 2, figsize=(11, 9))
for ax, col in zip(axes.ravel(), NUMERIC_FEATURES):
    ax.scatter(df[col], df[TARGET], s=3, alpha=0.06, color="#4C72B0")
    cut = pd.cut(df[col], bins=20)
    grp = df.groupby(cut, observed=True)[TARGET].mean()
    centers = df.groupby(cut, observed=True)[col].mean()
    ax.plot(centers, grp, color="red", linewidth=2)
    corr = df[col].corr(df[TARGET])
    ax.set_title(f"{col} vs pIC50 (상관계수={corr:.3f})")
    ax.set_xlabel(col)
    ax.set_ylabel("pIC50")
fig.suptitle("숫자 변수 4개와 pIC50의 관계 (빨간선=구간별 평균)")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/rel1_numeric_vs_target.png", dpi=150)
plt.close(fig)

# --- 2장: 범주 변수별 차이 (MW를 3구간으로 나눈 파생 카테고리) ---
mw_group = pd.qcut(df["MW"], q=3, labels=["저분자량", "중분자량", "고분자량"])
fig, ax = plt.subplots(figsize=(7, 5))
groups = [df.loc[mw_group == g, TARGET] for g in ["저분자량", "중분자량", "고분자량"]]
ax.boxplot(groups, tick_labels=["저분자량", "중분자량", "고분자량"], showmeans=True)
means = [g.mean() for g in groups]
ax.set_title("MW 3구간(저/중/고분자량)별 pIC50 분포\n(class 컬럼은 정답 유출이라 제외 — MW를 3등분해 대체)")
ax.set_xlabel("MW 구간 (개수 동일하게 3등분)")
ax.set_ylabel("pIC50")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/rel2_category_vs_target.png", dpi=150)
plt.close(fig)

# --- 3장: 전체 상관관계 히트맵 ---
corr_cols = NUMERIC_FEATURES + [TARGET]
corr_matrix = df[corr_cols].corr()
fig, ax = plt.subplots(figsize=(6.5, 5.5))
im = ax.imshow(corr_matrix, cmap="coolwarm", vmin=-1, vmax=1)
ax.set_xticks(range(len(corr_cols)))
ax.set_yticks(range(len(corr_cols)))
ax.set_xticklabels(corr_cols, rotation=45, ha="right")
ax.set_yticklabels(corr_cols)
for i in range(len(corr_cols)):
    for j in range(len(corr_cols)):
        ax.text(j, i, f"{corr_matrix.iloc[i, j]:.2f}", ha="center", va="center",
                 color="white" if abs(corr_matrix.iloc[i, j]) > 0.5 else "black")
ax.set_title("숫자 변수 + pIC50 전체 상관관계")
fig.colorbar(im, ax=ax, label="상관계수")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/rel3_correlation_heatmap.png", dpi=150)
plt.close(fig)

print("MW 구간별 pIC50 평균:")
for g, m in zip(["저분자량", "중분자량", "고분자량"], means):
    print(f"  {g}: {m:.4f}")
print()
print("저장 완료:")
print(f"  {OUT_DIR}/rel1_numeric_vs_target.png")
print(f"  {OUT_DIR}/rel2_category_vs_target.png")
print(f"  {OUT_DIR}/rel3_correlation_heatmap.png")
