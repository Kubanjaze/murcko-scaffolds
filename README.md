# murcko-scaffolds — Phase 06

Extract Murcko scaffolds from a compound CSV, rank by frequency, and visualise the distribution.

## What it does

A Murcko scaffold strips all side-chain substituents and retains only the ring systems and their linkers. Two compounds sharing a Murcko scaffold belong to the same scaffold class — the foundation of scaffold-based SAR tables and scaffold-hopping strategies.

## Inputs / Outputs

Input CSV (required columns):
- `compound_name` — display label
- `smiles` — SMILES string (empty/invalid rows skipped with a warning)

Outputs:
- `output/scaffolds.csv` — compound_name, smiles, murcko_smiles, generic_smiles
- `output/scaffold_frequency.png` — horizontal bar chart of scaffold counts

## Setup

### RDKit (recommended via conda)
```bash
conda create -n murcko python=3.11 rdkit -c conda-forge
conda activate murcko
pip install -r requirements.txt
```

### pip only
```bash
pip install rdkit
pip install -r requirements.txt
```

## Run

```bash
python main.py --input data/kras_g12c_inhibitors.csv
python main.py --help
```

## Populate SMILES

JDQ443 ships with a blank SMILES. Use the Phase 05 PubChem fetch script to populate it, then copy the `canonical_smiles` value into this CSV.

## Notes

- Empty or invalid SMILES are skipped without crashing
- Molecules with no ring system yield `murcko_smiles = "no_scaffold"`
- Generic scaffold replaces heteroatoms with C for broader grouping
- O(N) complexity — fast for any practical library size
