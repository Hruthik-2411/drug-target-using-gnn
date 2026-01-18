import os
import numpy as np
import pandas as pd

# ====== Paths to your dataset ======
DATA_DIR = "data/davis"  # folder where your Davis files are stored
AFFINITY_FILE = os.path.join(DATA_DIR, "a.txt")
DRUG_FILE = os.path.join(DATA_DIR, "ligands_can.txt")
PROTEIN_FILE = os.path.join(DATA_DIR, "proteins.txt")

# ====== Output folder ======
OUTPUT_DIR = "data"
os.makedirs(OUTPUT_DIR, exist_ok=True)

print("🔹 Reading Davis dataset...")

# --- Read drugs (SMILES strings) ---
with open(DRUG_FILE) as f:
    drug_smiles = [line.strip() for line in f]

# --- Read proteins (amino acid sequences) ---
with open(PROTEIN_FILE) as f:
    protein_sequences = [line.strip() for line in f]

# --- Read binding affinities (Kd matrix) ---
affinity_matrix = np.loadtxt(AFFINITY_FILE)

num_drugs, num_proteins = affinity_matrix.shape
print(f"✅ Loaded {num_drugs} drugs × {num_proteins} proteins")

# --- Convert to tidy format ---
records = []
for i, smi in enumerate(drug_smiles):
    for j, seq in enumerate(protein_sequences):
        kd_value = affinity_matrix[i][j]
        # Convert to pKd = -log10(Kd / 1e9)  (nanomolar to molar)
        pkd = -np.log10(kd_value / 1e9)
        records.append({
            "Drug_ID": f"D{i+1}",
            "Target_ID": f"T{j+1}",
            "SMILES": smi,
            "Sequence": seq,
            "Kd": kd_value,
            "pKd": pkd
        })

df = pd.DataFrame(records)
output_path = os.path.join(OUTPUT_DIR, "interactions.csv")
df.to_csv(output_path, index=False)

print(f"💾 Saved {len(df)} interactions → {output_path}")
print("\n🔍 Preview:")
print(df.head())
