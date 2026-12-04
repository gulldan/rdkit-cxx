"""First 50,000 SMILES of ZINC250k, one per line."""
import csv

with open("data/zinc250k.csv", newline="") as f, open("data/smiles.txt", "w") as out:
    rows = csv.DictReader(f)
    for i, row in enumerate(rows):
        if i == 50_000:
            break
        out.write(row["smiles"].strip() + "\n")
