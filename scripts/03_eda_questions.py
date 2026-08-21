"""
docs/problem_definition.md "3. 확인해 볼 것 3가지"에 대한 답을 그래프로 그린다.

Q1: LogP가 너무 낮거나 높으면 pIC50이 떨어지는 비선형(최적 구간) 관계가 있는가?
Q2: MW가 클수록 pIC50이 높아지는 경향이 있는가?
Q3: NumHDonors/NumHAcceptors가 pIC50과 관련 있는가?

입력: data/processed/kinase_features_clean.csv
출력: outputs/day6/q1_logp_vs_pic50.png
      outputs/day6/q2_mw_vs_pic50.png
      outputs/day6/q3_hbond_vs_pic50.png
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

df = pd.read_csv(IN_PATH)


def binned_mean_line(ax, x, y, bins=25, color="red"):
    """구간별 평균 pIC50을 선으로 그려 추세(비선형 여부 포함)를 보여준다."""
    cut = pd.cut(x, bins=bins)
    grp = pd.DataFrame({"x": x, "y": y}).groupby(cut, observed=True)
    centers = grp["x"].mean()
    means = grp["y"].mean()
    ax.plot(centers, means, color=color, linewidth=2, marker="o", markersize=3, label="구간별 평균")


# --- Q1: LogP vs pIC50 ---
fig, ax = plt.subplots(figsize=(8, 5))
ax.scatter(df["LogP"], df["pIC50"], s=4, alpha=0.08, color="#4C72B0")
binned_mean_line(ax, df["LogP"], df["pIC50"])
corr = df["LogP"].corr(df["pIC50"])
ax.set_title(f"[질문 1] LogP가 극단이면 pIC50이 낮아지는 비선형 관계가 있는가? (상관계수={corr:.3f})")
ax.set_xlabel("LogP")
ax.set_ylabel("pIC50")
ax.legend()
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/q1_logp_vs_pic50.png", dpi=150)
plt.close(fig)

# --- Q2: MW vs pIC50 ---
fig, ax = plt.subplots(figsize=(8, 5))
ax.scatter(df["MW"], df["pIC50"], s=4, alpha=0.08, color="#55A868")
binned_mean_line(ax, df["MW"], df["pIC50"], color="darkorange")
corr = df["MW"].corr(df["pIC50"])
ax.set_title(f"[질문 2] MW가 클수록 pIC50이 높아지는가? (상관계수={corr:.3f})")
ax.set_xlabel("MW")
ax.set_ylabel("pIC50")
ax.legend()
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/q2_mw_vs_pic50.png", dpi=150)
plt.close(fig)

# --- Q3: NumHDonors / NumHAcceptors vs pIC50 (박스플롯, 표본 적은 큰 값은 묶음 처리) ---
fig, axes = plt.subplots(1, 2, figsize=(12, 5))

for ax, col, title in [
    (axes[0], "NumHDonors", "수소결합 주개 수(NumHDonors)"),
    (axes[1], "NumHAcceptors", "수소결합 받개 수(NumHAcceptors)"),
]:
    capped = df[col].clip(upper=8)
    label = capped.astype(int).astype(str)
    label = label.where(df[col] < 8, "8+")
    order = [str(i) for i in range(9)] + ["8+"]
    groups = [df.loc[label == g, "pIC50"] for g in order if (label == g).any()]
    used_order = [g for g in order if (label == g).any()]
    ax.boxplot(groups, tick_labels=used_order, showfliers=False)
    corr = df[col].corr(df["pIC50"])
    ax.set_title(f"{title} (상관계수={corr:.3f})")
    ax.set_xlabel(col + " (8 이상은 '8+'로 묶음)")
    ax.set_ylabel("pIC50")

fig.suptitle("[질문 3] 수소결합 주개/받개 수가 pIC50과 관련 있는가?")
fig.tight_layout()
fig.savefig(f"{OUT_DIR}/q3_hbond_vs_pic50.png", dpi=150)
plt.close(fig)

print("저장 완료:")
print(f"  {OUT_DIR}/q1_logp_vs_pic50.png")
print(f"  {OUT_DIR}/q2_mw_vs_pic50.png")
print(f"  {OUT_DIR}/q3_hbond_vs_pic50.png")
