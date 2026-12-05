from pathlib import Path
import requests
from Bio.PDB import PDBParser

data_dir = Path(__file__).resolve().parent / "data"
data_dir.mkdir(exist_ok=True)
structures = {
    "1SPY": "Calcium-free",
    "1AP4": "Calcium-bound",
    "1MXL": "Calcium-bound with troponin I",
}

parser = PDBParser(QUIET=True)
for pdb_id, condition in structures.items():
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    output_file = data_dir / f"{pdb_id}.pdb"
    response = requests.get(url, timeout=60)
    response.raise_for_status()
    output_file.write_bytes(response.content)
    structure = parser.get_structure(pdb_id, output_file)
    num_models = len(list(structure.get_models()))
    print(f"\nPDB ID: {pdb_id}")
    print(f"Condition: {condition}")
    print(f"NMR models: {num_models}")
    print(f"Saved to: {output_file.name}")

    if num_models != 40:
        print("WARNING: Unexpected number of models")

print("\nDownload complete.")
