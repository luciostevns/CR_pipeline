"""Prepare the IEDB export and report how many records remain after each step."""

import pandas as pd

from crossreactivity.config import config
from crossreactivity.paths import IEDB_DIR, IEDB_RAW_DIR


def standardize_iedb_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Select export columns and give them consistent names in output order."""
    rename_dict = {
        "Assay ID - IEDB IRI": "Assay_ID",
        "Epitope - Name": "Sequence",
        "Epitope - Molecule Parent": "Protein_source",
        "Epitope - Molecule Parent IRI": "Protein_ID",
        "1st in vivo Process - Disease": "Disease",
        "1st in vivo Process - Process Type": "Disease_info",
        "1st in vivo Process - Disease Stage": "Disease_stage",
        "Epitope - Starting Position": "epitope_start_pos",
        "Epitope - Ending Position": "epitope_end_pos",
        "Epitope - Modified residues": "Modified_residues",
        "Assay - Response measured": "Response_measured",
        "Effector Cell - Name": "Effector_cell",
        "MHC Restriction - Name": "MHC_restriction",
    }

    required = {
        "Assay_ID",
        "Disease",
        "Sequence",
        "Protein_ID",
        "Disease_info",
        "Modified_residues",
    }
    missing = [name for name, alias in rename_dict.items() if alias in required and name not in df]
    if missing:
        raise ValueError(f"Missing required IEDB columns: {', '.join(missing)}")

    return df.rename(columns=rename_dict).filter(items=list(rename_dict.values()))


def clean_iedb_data(df: pd.DataFrame) -> pd.DataFrame:
    """Clean disease labels and sequences and extract protein IDs from URLs."""
    df = df.copy()

    df["Disease"] = df["Disease"].fillna("").astype(str).str.strip()

    df["Sequence"] = (
        df["Sequence"].fillna("").astype(str).str.replace(r"\+.*", "", regex=True).str.strip()
    )

    df["Protein_ID"] = (
        df["Protein_ID"].fillna("").astype(str).str.extract(r"([^/]+$)", expand=False)
    )

    return df


def remove_nested_epitopes(df: pd.DataFrame) -> pd.DataFrame:
    """Remove sequences contained in longer sequences from the same protein."""
    grouped_results = []

    for _, group in df.groupby("Protein_ID", sort=False):
        group = group.copy()
        seqs = group["Sequence"].tolist()

        is_nested = []

        for seq in seqs:
            nested = any((len(other) > len(seq)) and (seq in other) for other in seqs)

            is_nested.append(nested)

        group["Is_nested"] = is_nested
        grouped_results.append(group)

    if not grouped_results:
        raise ValueError("No rows with a protein ID remain for nested sequence filtering.")

    df = pd.concat(grouped_results, ignore_index=True)

    return df[~df["Is_nested"]].drop(columns=["Is_nested"])


def main() -> None:
    """Read the export, summarize each filtering stage and save the retained records."""
    iedb_df = pd.read_csv(IEDB_RAW_DIR / "tcell_table_export_1781203145.csv")
    iedb_df = clean_iedb_data(standardize_iedb_columns(iedb_df))

    autoimmune = (
        iedb_df[iedb_df["Disease_info"] == "Occurrence of autoimmune disease"]
        .copy()
        .drop(columns=["Disease_info"])
    )

    unique_epitopes = autoimmune.drop_duplicates(
        subset=["Protein_ID", "Sequence", "Modified_residues"], keep="first"
    ).copy()

    unmodified = unique_epitopes[unique_epitopes["Modified_residues"].isna()].copy()

    min_len = config["filtering"]["min_epitope_length"]
    max_len = config["filtering"]["max_epitope_length"]
    length_filtered = unmodified[
        unmodified["Sequence"].str.len().between(min_len, max_len, inclusive="both")
    ].copy()
    filtered_sequences = remove_nested_epitopes(length_filtered)

    stages = [
        ("Input", iedb_df),
        ("Autoimmune only", autoimmune),
        ("Duplicates removed", unique_epitopes),
        ("Unmodified only", unmodified),
        (f"Length {min_len}–{max_len}", length_filtered),
        ("Nested sequences removed", filtered_sequences),
    ]
    print(f"{'Stage':<26} {'Rows':>10} {'Removed':>10} {'Unique assays':>15}")
    previous = len(iedb_df)
    for label, frame in stages:
        count = len(frame)
        removed = previous - count
        print(f"{label:<26} {count:>10,} {removed:>10,} {frame['Assay_ID'].nunique():>15,}")
        previous = count

    pairs = filtered_sequences[["Protein_ID", "Sequence"]].drop_duplicates()
    print(f"Unique source proteins: {filtered_sequences['Protein_ID'].nunique():,}")
    print(f"Unique protein-sequence pairs: {len(pairs):,}")

    output_path = IEDB_DIR / "wrangled_IEDB.csv"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    filtered_sequences.to_csv(output_path, index=False)

    print(f"Saved: {output_path}")


if __name__ == "__main__":
    main()
