"""
원본 데이터에서 정답 유출 컬럼(standard_value, class)을 제외하고
모델링용 데이터셋을 만든다. 이상치(NumHDonors 등)는 제거하지 않고
그대로 둔다 — 큰 분자군의 실제 신호로 판단, 모델 학습 후 잔차/영향력
진단(Cook's distance 등)으로 재검토 예정.

입력: data/raw/Kinase_final_data.csv (수정하지 않음)
출력: data/processed/kinase_features_clean.csv
"""
import pandas as pd

RAW_PATH = "data/raw/Kinase_final_data.csv"
OUT_PATH = "data/processed/kinase_features_clean.csv"

DROP_COLS = ["standard_value", "class"]  # pIC50과 결정론적/파생 관계 -> 정답 유출

df_raw = pd.read_csv(RAW_PATH)
df_clean = df_raw.drop(columns=DROP_COLS)

df_clean.to_csv(OUT_PATH, index=False)

print(f"raw shape:   {df_raw.shape}")
print(f"clean shape: {df_clean.shape}")
print(f"dropped columns: {DROP_COLS}")
print(f"saved to: {OUT_PATH}")
