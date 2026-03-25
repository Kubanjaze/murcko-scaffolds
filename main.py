import sys
if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import argparse
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem import Draw


# ── Data loading ──────────────────────────────────────────────────────────────

def load_compounds(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    for col in ("compound_name", "smiles"):
        if col not in df.columns:
            sys.exit(f"ERROR: CSV must contain a '{col}' column.")

    total = len(df)
    mols, valid_mask = [], []
    for _, row in df.iterrows():
        smi = str(row["smiles"]).strip() if pd.notna(row["smiles"]) else ""
        mol = Chem.MolFromSmiles(smi) if smi else None
        mols.append(mol)
        valid_mask.append(mol is not None)

    df["mol"] = mols
    df = df[valid_mask][["compound_name", "smiles", "mol"]].reset_index(drop=True)
    n_invalid = total - len(df)
    print(f"Loaded {total} rows, {len(df)} valid, {n_invalid} invalid skipped.")
    return df


# ── Scaffold extraction ───────────────────────────────────────────────────────

def extract_scaffolds(df: pd.DataFrame) -> pd.DataFrame:
    """
    Extract Murcko scaffold and generic scaffold for each compound.
    Generic scaffold replaces all atoms with C and all bonds with single bonds
    — useful for grouping structurally analogous but heteroatom-varied scaffolds.
    """
    murcko_smiles, generic_smiles = [], []

    for _, row in df.iterrows():
        mol = row["mol"]
        try:
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            if scaffold is None or scaffold.GetNumAtoms() == 0:
                murcko_smiles.append("no_scaffold")
                generic_smiles.append("no_scaffold")
                continue
            msmi = Chem.MolToSmiles(scaffold)
            generic = MurckoScaffold.MakeScaffoldGeneric(scaffold)
            gsmi = Chem.MolToSmiles(generic) if generic and generic.GetNumAtoms() > 0 else "no_generic"
        except Exception as e:
            print(f"  WARNING: scaffold extraction failed for '{row['compound_name']}': {e}",
                  file=sys.stderr)
            msmi, gsmi = "error", "error"

        murcko_smiles.append(msmi)
        generic_smiles.append(gsmi)

    df = df.copy()
    df["murcko_smiles"] = murcko_smiles
    df["generic_smiles"] = generic_smiles
    return df


# ── Frequency ranking ─────────────────────────────────────────────────────────

def rank_scaffolds(df: pd.DataFrame) -> pd.DataFrame:
    """Group compounds by Murcko scaffold, count, sort descending."""
    grouped = (
        df.groupby("murcko_smiles")
        .agg(
            count=("compound_name", "count"),
            compounds=("compound_name", lambda x: ", ".join(x)),
            generic_smiles=("generic_smiles", "first"),
        )
        .reset_index()
        .sort_values("count", ascending=False)
        .reset_index(drop=True)
    )
    grouped.index += 1  # 1-based rank
    grouped.index.name = "rank"
    return grouped


# ── Visualisation ─────────────────────────────────────────────────────────────

def plot_frequency(ranked: pd.DataFrame, output_path: Path) -> None:
    """Horizontal bar chart: scaffold (truncated label) vs compound count."""
    n = len(ranked)
    labels = [
        f"#{i} {smi[:40]}{'...' if len(smi) > 40 else ''}"
        for i, smi in zip(ranked.index, ranked["murcko_smiles"])
    ]
    counts = ranked["count"].tolist()
    compounds = ranked["compounds"].tolist()

    fig, ax = plt.subplots(figsize=(10, max(3, n * 0.8)))
    bars = ax.barh(range(n), counts, color="steelblue", edgecolor="white")
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Number of compounds")
    ax.set_title("Murcko Scaffold Frequency", fontsize=13)
    ax.invert_yaxis()

    # Annotate bars with compound names
    for i, (bar, cmpds) in enumerate(zip(bars, compounds)):
        ax.text(
            bar.get_width() + 0.02, bar.get_y() + bar.get_height() / 2,
            cmpds, va="center", fontsize=7, color="dimgray",
        )

    ax.set_xlim(0, max(counts) + 1.5)
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


def draw_scaffolds(ranked: pd.DataFrame, output_path: Path) -> None:
    """Draw each unique scaffold as a grid image."""
    mols, legends = [], []
    for _, row in ranked.iterrows():
        smi = row["murcko_smiles"]
        if smi in ("no_scaffold", "error"):
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol:
            mols.append(mol)
            cmpds = row["compounds"]
            legends.append(f"{cmpds}\n({smi[:30]}{'...' if len(smi)>30 else ''})")

    if not mols:
        print("  No valid scaffolds to draw.")
        return

    img = Draw.MolsToGridImage(
        mols, molsPerRow=min(4, len(mols)),
        subImgSize=(300, 250), legends=legends,
    )
    img.save(str(output_path))
    print(f"  Saved: {output_path}")


# ── CLI ───────────────────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Murcko scaffold extraction + frequency ranking.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", required=True, help="CSV with compound_name + smiles")
    parser.add_argument("--output-dir", default="output", help="Directory for output artifacts")
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Load + extract
    df = load_compounds(Path(args.input))
    df = extract_scaffolds(df)

    # Print per-compound scaffold
    print("\nCompound → Murcko scaffold:")
    for _, row in df.iterrows():
        print(f"  {row['compound_name']:<30} {row['murcko_smiles']}")

    # Rank
    ranked = rank_scaffolds(df)
    print(f"\nScaffold ranking ({len(ranked)} unique scaffolds from {len(df)} compounds):")
    for rank, row in ranked.iterrows():
        print(f"  #{rank} count={row['count']}  {row['compounds']}")
        print(f"      Murcko:  {row['murcko_smiles']}")
        print(f"      Generic: {row['generic_smiles']}")

    # Save CSV
    csv_path = output_dir / "scaffolds.csv"
    df[["compound_name", "smiles", "murcko_smiles", "generic_smiles"]].to_csv(
        csv_path, index=False
    )
    print(f"\n  Saved: {csv_path}")

    # Plots
    plot_frequency(ranked, output_dir / "scaffold_frequency.png")
    draw_scaffolds(ranked, output_dir / "scaffold_structures.png")


if __name__ == "__main__":
    main()
