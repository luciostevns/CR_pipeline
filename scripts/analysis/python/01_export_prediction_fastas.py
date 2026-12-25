"""Export prediction inputs from matched proteins and retrieve IEDB sources from UniProt."""

import time
import warnings
from io import StringIO

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from tqdm import tqdm

from crossreactivity.paths import (
    MATCHING_DIR,
    PREDICTIONS_DIR,
    PROTEOMES_DIR,
    REPORTS_DIR,
)
from crossreactivity.uniprot import fetch_uniprot_fasta
from crossreactivity.utils import clean_id, get_gram_status

PATHOGEN_FASTA_BATCH_SIZE = 500


def load_input_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load the pipeline match table and protein sequences as text."""
    match_file = MATCHING_DIR / "iedb_match_regions_long.csv"
    protein_sequences_file = PROTEOMES_DIR / "protein_sequences.csv"

    print("Loading data files...")
    match_df = pd.read_csv(match_file, dtype=str)
    protein_sequences = pd.read_csv(protein_sequences_file, dtype=str)

    return match_df, protein_sequences


def validate_export_inputs(
    match_df: pd.DataFrame, protein_sequences: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Check required columns and return copies with normalized bacterial protein IDs."""
    match_cols = {"IEDB_Protein_ID", "Pathogen_Protein_ID", "Pathogen_Organism"}
    sequence_cols = {"Protein_ID", "Sequence", "Annotation"}

    for name, df, required in [
        ("iedb_match_regions_long.csv", match_df, match_cols),
        ("protein_sequences.csv", protein_sequences, sequence_cols),
    ]:
        missing = required - set(df.columns)
        if missing:
            raise ValueError(f"{name} is missing columns: {sorted(missing)}")

    match_df = match_df.copy()
    protein_sequences = protein_sequences.copy()
    match_df["Protein_ID"] = match_df["Pathogen_Protein_ID"].map(clean_id)
    protein_sequences["Protein_ID"] = protein_sequences["Protein_ID"].map(clean_id)

    if match_df["Protein_ID"].isna().any():
        raise ValueError("Matched pathogen rows contain missing Protein_IDs.")
    if protein_sequences["Protein_ID"].isna().any():
        raise ValueError("protein_sequences.csv contains missing Protein_IDs.")
    if protein_sequences["Protein_ID"].duplicated().any():
        examples = protein_sequences.loc[
            protein_sequences["Protein_ID"].duplicated(keep=False), "Protein_ID"
        ].unique()[:10]
        raise ValueError(
            "protein_sequences.csv must contain one row per Protein_ID. "
            f"Duplicate examples: {', '.join(examples)}"
        )

    return match_df, protein_sequences


def prepare_pathogen_exports(
    match_df: pd.DataFrame,
    protein_sequences: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Prepare NetSurfP inputs by protein and DeepLocPro inputs by protein and Gram class.

    The optional Gram lookup limits DeepLocPro exports to mapped organisms.
    The manifest links each GP or GN prediction ID to its protein and Gram class.
    """
    match_df, protein_sequences = validate_export_inputs(match_df, protein_sequences)
    matched_ids = match_df[["Protein_ID"]].drop_duplicates()
    netsurfp_inputs = matched_ids.merge(
        protein_sequences[["Protein_ID", "Sequence", "Annotation"]],
        on="Protein_ID",
        how="left",
        validate="one_to_one",
        indicator=True,
    )
    missing_sequences = netsurfp_inputs.loc[netsurfp_inputs["_merge"].eq("left_only"), "Protein_ID"]
    if not missing_sequences.empty:
        raise ValueError(
            "Matched proteins missing from protein_sequences.csv: "
            + ", ".join(missing_sequences.head(10))
        )
    netsurfp_inputs = netsurfp_inputs.drop(columns="_merge")
    blank_sequences = netsurfp_inputs["Sequence"].isna() | netsurfp_inputs["Sequence"].astype(
        str
    ).str.strip().eq("")
    if blank_sequences.any():
        raise ValueError(
            "Matched proteins with missing sequences: "
            + ", ".join(netsurfp_inputs.loc[blank_sequences, "Protein_ID"].head(10))
        )

    gram_membership = match_df[["Protein_ID", "Pathogen_Organism"]].drop_duplicates()
    gram_membership["Gram_status"] = get_gram_status(gram_membership["Pathogen_Organism"])
    gram_membership = gram_membership[["Protein_ID", "Gram_status"]].dropna().drop_duplicates()

    deeplocpro_inputs = gram_membership.merge(
        netsurfp_inputs,
        on="Protein_ID",
        how="left",
        validate="many_to_one",
    )
    suffix = deeplocpro_inputs["Gram_status"].map({"positive": "GP", "negative": "GN"})
    deeplocpro_inputs["Prediction_ID"] = deeplocpro_inputs["Protein_ID"] + "_" + suffix
    prediction_manifest = deeplocpro_inputs[["Prediction_ID", "Protein_ID", "Gram_status"]].copy()

    cross_gram_count = gram_membership.groupby("Protein_ID")["Gram_status"].nunique().gt(1).sum()
    print(f"Unique matched pathogen proteins for NetSurfP: {len(netsurfp_inputs):,}")
    print("DeepLocPro inputs by Gram status:")
    print(gram_membership["Gram_status"].value_counts().to_string())
    print(f"Proteins represented in both Gram classes: {cross_gram_count:,}")

    return netsurfp_inputs, deeplocpro_inputs, prediction_manifest


def export_fasta_batches(
    df: pd.DataFrame, prefix: str, id_column: str, batch_size: int = PATHOGEN_FASTA_BATCH_SIZE
) -> None:
    """Write numbered FASTA batches and flag older batches left outside this run."""
    previous = set(PREDICTIONS_DIR.glob(f"{prefix}_part_*.fasta"))
    total_records = len(df)
    batch_count = (total_records + batch_size - 1) // batch_size

    print(f"{prefix}: {total_records:,} records in {batch_count:,} batches")

    for batch_idx in range(batch_count):
        start = batch_idx * batch_size
        end = min(start + batch_size, total_records)
        batch_df = df.iloc[start:end]

        batch_file = PREDICTIONS_DIR / f"{prefix}_part_{batch_idx + 1:03d}.fasta"

        with open(batch_file, "w", encoding="utf-8") as out:
            for row in batch_df.itertuples(index=False):
                prediction_id = str(getattr(row, id_column)).strip()
                annotation = getattr(row, "Annotation", None)
                annotation = (
                    str(annotation).strip() if pd.notna(annotation) and annotation else "NA"
                )

                record = SeqRecord(
                    Seq(str(row.Sequence).strip()),
                    id=prediction_id,
                    description=f"annotation={annotation}",
                )
                SeqIO.write(record, out, "fasta")

        previous.discard(batch_file)

    if previous:
        names = ", ".join(sorted(path.name for path in previous))
        warnings.warn(f"Older batches left unchanged. Exclude from this run: {names}", stacklevel=2)


def export_pathogen_fastas(
    netsurfp_inputs: pd.DataFrame,
    deeplocpro_inputs: pd.DataFrame,
) -> None:
    """Write NetSurfP batches and separate DeepLocPro batches for each Gram class."""
    export_fasta_batches(
        netsurfp_inputs,
        prefix="matched_pathogen_proteins_netsurfp",
        id_column="Protein_ID",
    )

    export_fasta_batches(
        deeplocpro_inputs[deeplocpro_inputs["Gram_status"].eq("positive")],
        prefix="matched_pathogen_proteins_deeploc_gram_positive",
        id_column="Prediction_ID",
    )

    export_fasta_batches(
        deeplocpro_inputs[deeplocpro_inputs["Gram_status"].eq("negative")],
        prefix="matched_pathogen_proteins_deeploc_gram_negative",
        id_column="Prediction_ID",
    )


def export_iedb_source_fastas(match_df: pd.DataFrame) -> None:
    """Fetch each distinct source ID on every run and report unresolved IDs."""
    iedb_fasta_out = PREDICTIONS_DIR / "matched_iedb_source_proteins.fasta"
    unresolved_out = REPORTS_DIR / "unresolved_iedb_protein_ids.csv"

    print("Preparing matched IEDB source proteins...")

    matched_iedb_ids = match_df["IEDB_Protein_ID"].map(clean_id).dropna().unique().tolist()

    print(f"Unique matched IEDB source protein IDs: {len(matched_iedb_ids):,}")

    resolved = 0
    unresolved = []

    with open(iedb_fasta_out, "w", encoding="utf-8") as out:
        for protein_id in tqdm(matched_iedb_ids, desc="Fetching IEDB proteins", unit="protein"):
            fasta_text = fetch_uniprot_fasta(protein_id)
            try:
                record = SeqIO.read(StringIO(fasta_text), "fasta") if fasta_text else None
            except ValueError:
                # A lookup should return exactly one record.
                record = None

            if record is None or not record.seq:
                unresolved.append({"IEDB_Protein_ID": protein_id})
                continue

            SeqIO.write(record, out, "fasta")
            resolved += 1
            time.sleep(0.2)

    print(f"Saved IEDB source protein FASTA to: {iedb_fasta_out}")
    print(f"Resolved IEDB source proteins: {resolved:,}")
    print(f"Unresolved IEDB source proteins: {len(unresolved):,}")

    unresolved_out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(unresolved, columns=["IEDB_Protein_ID"]).to_csv(unresolved_out, index=False)
    print(f"Saved unresolved IDs report: {unresolved_out}")


def main() -> None:
    """Prepare prediction files and the optional DeepLocPro manifest."""
    match_df, protein_sequences = load_input_data()
    netsurfp_inputs, deeplocpro_inputs, prediction_manifest = prepare_pathogen_exports(
        match_df=match_df,
        protein_sequences=protein_sequences,
    )
    PREDICTIONS_DIR.mkdir(parents=True, exist_ok=True)
    export_pathogen_fastas(netsurfp_inputs, deeplocpro_inputs)
    manifest_out = PREDICTIONS_DIR / "pathogen_deeploc_prediction_manifest.csv"
    if not prediction_manifest.empty:
        prediction_manifest.to_csv(manifest_out, index=False)
        print(f"Saved DeepLocPro prediction manifest to: {manifest_out}")
    else:
        print("No Gram-specific exports. Any older DeepLocPro files are unchanged.")

    export_iedb_source_fastas(match_df)

    print(f"Prediction inputs directory: {PREDICTIONS_DIR}")


if __name__ == "__main__":
    main()
