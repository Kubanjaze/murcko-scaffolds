# Phase 06 — Murcko Scaffold Extraction + Frequency Ranking

**Version:** 1.1 (final as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-25
**Track:** Track 1 — Cheminformatics Core
**Tier:** Micro (2–3 hrs)
**API Cost:** $0.00 — pure RDKit + pandas + matplotlib
**Status:** ✅ Complete
**Repo:** `murcko-scaffolds/` → [github](https://github.com/Kubanjaze/murcko-scaffolds)

## As-Built Results

| Compound | Murcko Scaffold |
|---|---|
| sotorasib | `O=c1nc(N2CCNCC2)c2ccc(-c3ccccc3)nc2n1-c1cccnc1` |
| adagrasib | `c1ccc2c(N3CCc4c(nc(OC...)nc4N4CCNCC4)C3)cccc2c1` |
| divarasib | `c1ccc(-c2ccc3c(N4CCNCC4)nc(OC...)nc3c2)nc1` |
| olomorasib | `O=C1c2ccc(-c3cccc4sccc34)cc2OCC[C@H]2CNCCN12` |

4 compounds → 4 distinct Murcko scaffolds. No shared ring frameworks.

**Key insight:** Every approved/Phase III KRAS G12C agent has a unique scaffold — chemists converged on the same covalent pocket via completely different ring systems. Olomorasib (thienopyrimidine fused system) is most structurally distinct; divarasib and adagrasib share pyrimidine-piperazine topology at the generic scaffold level.

**Deviation from plan:** `scaffold_structures.png` added (grid image of scaffold structures via `Draw.MolsToGridImage`) beyond original spec.

---

---

## 1. Project Overview

### Goal

Extract Murcko scaffolds from a compound CSV, rank by frequency, and visualise
scaffold structures. Answers: what ring systems underlie these compounds, and do
any share a common framework?

```bash
python main.py --input data/kras_g12c_inhibitors.csv
```

Outputs:
- `output/scaffolds.csv` — compound → scaffold SMILES + generic scaffold
- `output/scaffold_frequency.png` — bar chart of scaffold counts

### What This Phase Teaches

| Concept | Detail |
|---|---|
| Murcko decomposition | `MurckoDecompose` strips side chains, returns ring+linker framework |
| Generic scaffold | `MakeScaffoldGeneric` replaces atoms/bonds with wildcards for broader grouping |
| Scaffold frequency | Group compounds by scaffold SMILES, count, rank |
| SMILES canonicalisation | `Chem.MolToSmiles(mol)` normalises scaffold representation for grouping |
| SVG/PNG mol drawing | `Draw.MolToImage` renders scaffold structures inline |

### Domain Context

Murcko scaffolds strip all substituents and retain the ring systems + linkers.
Two compounds sharing a Murcko scaffold are in the same scaffold class — a
fundamental concept in lead optimisation (scaffold hopping, SAR tables).

For KRAS G12C inhibitors, we expect each approved agent to have a distinct
Murcko scaffold — confirming what Phase 05 showed (max Tanimoto 0.336).

---

## 2. Architecture

```
murcko-scaffolds/
├── main.py
├── requirements.txt
├── data/
│   └── kras_g12c_inhibitors.csv   (copied from Phase 05)
└── output/
    ├── scaffolds.csv
    └── scaffold_frequency.png
```

---

## Key Concepts

- **Murcko decomposition** strips all side-chain substituents from a molecule, retaining only the ring systems and the linker atoms that connect them -- the minimal "framework" of a drug
- **Generic scaffolds** go one step further by replacing all heteroatoms with carbon and all bond orders with single bonds, enabling grouping of compounds that share topology but differ in atom types
- **SMILES canonicalization** is essential after decomposition: RDKit's `Chem.MolToSmiles` normalizes scaffold representations so that identical frameworks produce identical strings for grouping and counting
- **Frequency ranking** reveals which scaffolds are over-represented in a compound set, guiding scaffold-hopping campaigns toward under-explored chemical space
- **Edge-case handling** is required because acyclic molecules or very small fragments return empty Murcko scaffolds -- guarding with `mol.GetNumAtoms() > 0` prevents downstream failures

---

## 3. Module Specification

### `load_compounds(path)` → pd.DataFrame
- Same pattern as Phase 05: validate SMILES, drop invalid, warn

### `extract_scaffolds(df)` → pd.DataFrame
- `MurckoDecompose(mol)` → Murcko scaffold mol
- `MakeScaffoldGeneric(scaffold_mol)` → generic scaffold mol
- `Chem.MolToSmiles()` on both for canonical string representation
- Handle edge case: if `MurckoDecompose` returns None or empty mol, record `"no_scaffold"`

### `rank_scaffolds(df)` → pd.DataFrame
- Group by `murcko_smiles`, count compounds per scaffold
- Sort descending by count
- Return ranked DataFrame with: scaffold_smiles, count, compound_names

### `plot_frequency(ranked_df, output_path)`
- Horizontal bar chart: scaffold_smiles (truncated) vs count
- Label each bar with compound names that share that scaffold

### `main()`
- `--input` (required)
- `--output-dir` (default: `output`)
- Save `scaffolds.csv` + `scaffold_frequency.png`
- Print: each compound → its Murcko scaffold SMILES

---

## 4. Verification Checklist

```bash
python main.py --input data/kras_g12c_inhibitors.csv

# Expected:
# - 4 valid compounds
# - 4 distinct Murcko scaffolds (each inhibitor has a unique framework)
# - scaffolds.csv: compound_name, murcko_smiles, generic_smiles columns
# - scaffold_frequency.png: bar chart with 4 bars of height 1
```

---

## 5. Risks / Assumptions / Next Step

**Risks:**
- `MurckoDecompose` on very small or acyclic molecules returns empty mol — guard with `mol.GetNumAtoms() > 0`
- Generic scaffold may collapse distinct scaffolds into same generic form — report both

**Next step:** Phase 07 — Activity cliff detection (SALI score). Uses Tanimoto matrix from Phase 05 + activity values to find pairs where small structural change causes large potency jump.
