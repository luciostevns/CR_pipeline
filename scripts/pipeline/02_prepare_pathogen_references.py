"""Prepare proteome reference tables from UniProt and NCBI exports.

An assembly match indicates database membership. It does not establish human pathogenicity.
"""

import pandas as pd

from crossreactivity.paths import NCBI_RAW_DIR, PROTEOME_SNAPSHOT, PROTEOMES_DIR, UNIPROT_RAW_DIR


def load_input_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read the three TSV exports and validate each header before combining tables."""
    isolates_path = NCBI_RAW_DIR / "isolates.tsv"
    reference_path = UNIPROT_RAW_DIR / "Uniprot_raw_refferenced_bacterial_proteomes.tsv"
    other_path = UNIPROT_RAW_DIR / "Uniprot_raw_unrefferenced_bacterial_proteomes.tsv"

    pathogen_ref = pd.read_csv(isolates_path, sep="\t", dtype=str)
    referenced_proteome = pd.read_csv(reference_path, sep="\t", dtype=str)
    other_proteome = pd.read_csv(other_path, sep="\t", dtype=str)

    proteome_columns = {"Proteome Id", "Genome assembly ID", "Protein count"}
    for path, table, required in [
        (isolates_path, pathogen_ref, {"Assembly"}),
        (reference_path, referenced_proteome, proteome_columns),
        (other_path, other_proteome, proteome_columns),
    ]:
        missing = required.difference(table.columns)
        if missing:
            raise ValueError(f"{path.name} is missing columns: {', '.join(sorted(missing))}")

    proteome = pd.concat([referenced_proteome, other_proteome], ignore_index=True)

    return pathogen_ref, proteome


def clean_merge_ids(
    pathogen_ref: pd.DataFrame, proteome: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Drop rows with missing keys and standardize assembly identifiers."""
    proteome = proteome.dropna(subset=["Proteome Id", "Genome assembly ID"]).copy()

    pathogen_ref = pathogen_ref.dropna(subset=["Assembly"]).copy()

    proteome["Genome assembly ID"] = (
        proteome["Genome assembly ID"].astype(str).str.strip().str.upper()
    )

    pathogen_ref["Assembly"] = pathogen_ref["Assembly"].astype(str).str.strip().str.upper()

    return pathogen_ref, proteome


def filter_pathogenic_proteomes(pathogen_ref: pd.DataFrame, proteome: pd.DataFrame) -> pd.DataFrame:
    """Keep UniProt entries whose assembly ID occurs in the NCBI export."""
    valid_assemblies = set(pathogen_ref["Assembly"])

    return proteome[proteome["Genome assembly ID"].isin(valid_assemblies)].copy()


def make_base_proteome_metadata(pathogenic_proteomes: pd.DataFrame) -> pd.DataFrame:
    """Select the three source fields and assign their output column names."""
    proteome_metadata = pathogenic_proteomes[
        ["Proteome Id", "Genome assembly ID", "Protein count"]
    ].copy()

    return proteome_metadata.rename(
        columns={
            "Proteome Id": "Proteome_ID",
            "Genome assembly ID": "Genome_Assembly_ID",
            "Protein count": "Protein_Count",
        }
    )


def load_metadata_snapshot() -> pd.DataFrame:
    """Read the archived metadata and check that each ID is present and unique."""
    columns = ["Proteome_ID", "Scientific_name", "Genus_species", "Strain"]
    snapshot = pd.read_csv(
        PROTEOME_SNAPSHOT, usecols=columns, dtype=str, keep_default_na=False, na_values=[""]
    )
    if snapshot["Proteome_ID"].isna().any() or snapshot["Proteome_ID"].duplicated().any():
        raise ValueError("Archived proteome IDs must be present and unique.")
    return snapshot


def main() -> None:
    """Prepare both CSV files and summarize row counts and missing metadata."""
    snapshot = load_metadata_snapshot()
    pathogen_ref, proteome = load_input_data()
    input_rows = len(proteome)
    pathogen_ref, proteome = clean_merge_ids(pathogen_ref, proteome)
    pathogenic_proteomes = filter_pathogenic_proteomes(pathogen_ref, proteome)

    print(f"{'UniProt stage':<26} {'Rows':>10} {'Removed':>10}")
    previous = input_rows
    for label, count in [
        ("Combined input", input_rows),
        ("Required IDs present", len(proteome)),
        ("NCBI assembly match", len(pathogenic_proteomes)),
    ]:
        print(f"{label:<26} {count:>10,} {previous - count:>10,}")
        previous = count

    if pathogenic_proteomes.empty:
        raise ValueError("No matching assemblies remain. No output files were written.")

    proteome_metadata = make_base_proteome_metadata(pathogenic_proteomes)

    missing = set(proteome_metadata["Proteome_ID"]) - set(snapshot["Proteome_ID"])
    if missing:
        raise ValueError(
            f"{len(missing)} IDs missing from {PROTEOME_SNAPSHOT}. No output files were written."
        )
    proteome_metadata = proteome_metadata.merge(
        snapshot, how="left", on="Proteome_ID", validate="many_to_one"
    )

    proteome_metadata = proteome_metadata[
        [
            "Proteome_ID",
            "Genome_Assembly_ID",
            "Protein_Count",
            "Scientific_name",
            "Genus_species",
            "Strain",
        ]
    ]

    pathogenic_output = PROTEOMES_DIR / "pathogenic_bacteria_proteome.csv"

    proteome_ids_output = PROTEOMES_DIR / "proteome_ids.csv"

    PROTEOMES_DIR.mkdir(parents=True, exist_ok=True)
    proteome_metadata.to_csv(pathogenic_output, index=False)

    proteome_metadata[["Proteome_ID"]].to_csv(proteome_ids_output, index=False)

    total_protein_count = pd.to_numeric(proteome_metadata["Protein_Count"], errors="coerce").sum()

    print(f"Output rows: {len(proteome_metadata):,}")
    print(f"Unique matching assemblies: {pathogenic_proteomes['Genome assembly ID'].nunique():,}")
    print(f"Total annotated protein count: {total_protein_count:,}")

    print(f"\n{'Metadata field':<26} {'Missing':>10}")
    for column in ["Scientific_name", "Genus_species", "Strain"]:
        print(f"{column:<26} {proteome_metadata[column].isna().sum():>10,}")

    print("\nSaved:")
    print(f"- {pathogenic_output}")
    print(f"- {proteome_ids_output}")


if __name__ == "__main__":
    main()
