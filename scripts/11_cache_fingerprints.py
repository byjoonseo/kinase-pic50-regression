"""
Morgan fingerprint(ECFP4, 512비트)를 전체 정제본에 대해 한 번만 계산해서
캐시한다. 이후 스크립트(12~16)들이 SMILES를 매번 다시 파싱하지 않고
이 캐시를 불러다 쓴다 (반복 계산 낭비 방지, 재현성 보장).

행 순서는 data/processed/kinase_features_clean.csv와 동일하게 유지한다.

입력: data/processed/kinase_features_clean.csv
출력: data/processed/fingerprints_512.npy  (21441 x 512 배열)
"""
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

N_BITS = 512
RADIUS = 2

df = pd.read_csv("data/processed/kinase_features_clean.csv")
gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=N_BITS)

fps = []
n_invalid = 0
for smi in df["canonical_smiles"]:
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        fps.append(np.zeros(N_BITS, dtype=np.uint8))
        n_invalid += 1
        continue
    fps.append(np.array(gen.GetFingerprint(mol), dtype=np.uint8))

fp_array = np.array(fps, dtype=np.uint8)
np.save("data/processed/fingerprints_512.npy", fp_array)

print(f"전체 {len(df)}행, SMILES 파싱 실패 {n_invalid}건")
print(f"fingerprint 배열 shape: {fp_array.shape}")
print("저장 완료: data/processed/fingerprints_512.npy")
