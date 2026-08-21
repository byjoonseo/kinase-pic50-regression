"""
검증 항목 1 — 동일 화합물 반복 측정 분석 (assay variability)

molecule_chembl_id별 측정 횟수 분포, 반복 측정된 화합물의 pIC50
평균/표준편차/range를 계산하고, 편차가 큰 화합물 예시를 확인한다.
이건 train/test 분할과 무관하게 "데이터 자체의 실험 잡음"을 보는
작업이라 전체 정제본(21,441행)을 그대로 쓴다.

입력: data/processed/kinase_features_clean.csv
출력: outputs/day6/replicate_variability_summary.csv
      outputs/day6/replicate_variability_top10.csv
"""
import pandas as pd

df = pd.read_csv("data/processed/kinase_features_clean.csv")

# --- 1. molecule_chembl_id별 측정 횟수 분포 ---
counts = df.groupby("molecule_chembl_id").size()
print("=== 화합물별 측정 횟수 분포 ===")
print(counts.value_counts().sort_index())
print(f"\n총 고유 화합물: {counts.shape[0]}개")
print(f"2번 이상 측정된 화합물: {(counts >= 2).sum()}개 ({(counts >= 2).sum()/counts.shape[0]*100:.1f}%)")

# --- 2. 반복 측정 화합물의 pIC50 평균/표준편차/range ---
repeated_ids = counts[counts >= 2].index
rep_df = df[df["molecule_chembl_id"].isin(repeated_ids)]

stats = rep_df.groupby("molecule_chembl_id")["pIC50"].agg(
    n="count", mean="mean", std="std", min="min", max="max"
)
stats["range"] = stats["max"] - stats["min"]
stats = stats.sort_values("std", ascending=False)
stats.to_csv("outputs/day6/replicate_variability_summary.csv")

print(f"\n=== 반복 측정 화합물({len(stats)}개)의 pIC50 편차 요약 ===")
print(f"화합물 내 표준편차(std)의 평균: {stats['std'].mean():.4f}")
print(f"화합물 내 표준편차(std)의 중앙값: {stats['std'].median():.4f}")
print(f"화합물 내 range(max-min)의 평균: {stats['range'].mean():.4f}")
print(f"화합물 내 range(max-min)의 중앙값: {stats['range'].median():.4f}")

# --- 3. 편차가 큰 화합물 예시 상위 10개 ---
top10 = stats.head(10)
top10.to_csv("outputs/day6/replicate_variability_top10.csv")
print("\n=== 반복 측정 편차(std)가 가장 큰 화합물 10개 ===")
print(top10.to_string())

# --- 4. 전체 요약: assay variability를 모델 성능(MAE)과 비교 ---
overall_target_std = df["pIC50"].std()
print(f"\n=== 요약 ===")
print(f"전체 pIC50 표준편차(모든 화합물 간 차이 포함): {overall_target_std:.4f}")
print(f"반복 측정 화합물 내부 표준편차(같은 화합물, 실험 잡음만): 평균 {stats['std'].mean():.4f}, 중앙값 {stats['std'].median():.4f}")
print(f"-> 실험 자체의 잡음(같은 화합물을 다시 측정해도 이 정도 흔들림)이 최종 모델 MAE(0.6644)와 비교해 어느 정도인지 참고용")
