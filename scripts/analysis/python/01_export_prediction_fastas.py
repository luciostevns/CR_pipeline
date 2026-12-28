"""Export prediction inputs from matched proteins and retrieve IEDB sources from UniProt."""

import time
import warnings
from io import StringIO

import pandas as pd
import requests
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
from crossreactivity.uniprot import fetch_uniprot_fasta, make_uniprot_session
from crossreactivity.utils import clean_id, get_gram_status, require_columns

PATHOGEN_FASTA_BATCH_SIZE = 500
IEDB_REQUEST_DELAY_SECONDS = 0.2
MATCH_COLUMNS = {"IEDB_Protein_ID", "Pathogen_Protein_ID", "Pathogen_Organism"}
SEQUENCE_COLUMNS = {"Protein_ID", "Sequence", "Annotation"}


def load_input_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    print("Loading data files...")
    return (
        pd.read_csv(
            MATCHING_DIR / "iedb_match_regions_long.csv",
            dtype=str,
            usecols=lambda name: name in MATCH_COLUMNS,
        ),
        pd.read_csv(
            PROTEOMES_DIR / "protein_sequences.csv",
            dtype=str,
            usecols=lambda name: name in SEQUENCE_COLUMNS,
        ),
    )


def validate_export_inputs(
    matches: pd.DataFrame, sequences: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Normalize IDs in the two freshly loaded tables."""
    require_columns(matches, MATCH_COLUMNS, "iedb_match_regions_long.csv")
    require_columns(sequences, SEQUENCE_COLUMNS, "protein_sequences.csv")
    matches["Protein_ID"] = clean_id(matches["Pathogen_Protein_ID"])
    ids = clean_id(sequences["Protein_ID"])
    sequences["Protein_ID"] = ids
    if matches["Protein_ID"].isna().any():
        raise ValueError("Matched pathogen rows contain missing Protein_IDs.")
    if ids.isna().any():
        raise ValueError("protein_sequences.csv contains missing Protein_IDs.")
    duplicates = ids.duplicated(keep=False)
    if duplicates.any():
        examples = ids[duplicates].unique()[:10]
        raise ValueError(
            "protein_sequences.csv must contain one row per Protein_ID. "
            f"Duplicate examples: {', '.join(examples)}"
        )

    return matches, sequences


def prepare_netsurfp_inputs(
    match_df: pd.DataFrame, protein_sequences: pd.DataFrame
) -> pd.DataFrame:
    """Require one nonempty sequence for each matched protein."""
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
    blank_sequences = netsurfp_inputs["Sequence"].fillna("").str.strip().eq("")
    if blank_sequences.any():
        raise ValueError(
            "Matched proteins with missing sequences: "
            + ", ".join(netsurfp_inputs.loc[blank_sequences, "Protein_ID"].head(10))
        )

    print(f"Unique matched pathogen proteins for NetSurfP: {len(netsurfp_inputs):,}")
    return netsurfp_inputs


def prepare_deeplocpro_inputs(
    match_df: pd.DataFrame, netsurfp_inputs: pd.DataFrame
) -> pd.DataFrame:
    """Create one prediction ID per protein and known Gram class."""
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

    cross_gram_count = gram_membership.groupby("Protein_ID")["Gram_status"].nunique().gt(1).sum()
    print("DeepLocPro inputs by Gram status:")
    print(gram_membership["Gram_status"].value_counts().to_string())
    print(f"Proteins represented in both Gram classes: {cross_gram_count:,}")

    return deeplocpro_inputs


def export_fasta_batches(
    df: pd.DataFrame, prefix: str, id_column: str, batch_size: int = PATHOGEN_FASTA_BATCH_SIZE
) -> None:
    """Write numbered FASTA batches and flag older batches left outside this run."""
    previous = set(PREDICTIONS_DIR.glob(f"{prefix}_part_*.fasta"))
    total_records = len(df)
    batch_count = (total_records + batch_size - 1) // batch_size

    print(f"{prefix}: {total_records:,} records in {batch_count:,} batches")

    for batch_number, start in enumerate(range(0, total_records, batch_size), start=1):
        batch_df = df.iloc[start : start + batch_size]
        batch_file = PREDICTIONS_DIR / f"{prefix}_part_{batch_number:03d}.fasta"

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

    for gram in ("positive", "negative"):
        export_fasta_batches(
            deeplocpro_inputs[deeplocpro_inputs["Gram_status"].eq(gram)],
            prefix=f"matched_pathogen_proteins_deeploc_gram_{gram}",
            id_column="Prediction_ID",
        )


def export_iedb_source_fastas(match_df: pd.DataFrame) -> None:
    """Fetch each distinct source ID on every run and report unresolved IDs."""
    iedb_fasta_out = PREDICTIONS_DIR / "matched_iedb_source_proteins.fasta"
    unresolved_out = REPORTS_DIR / "unresolved_iedb_protein_ids.csv"

    print("Preparing matched IEDB source proteins...")

    matched_iedb_ids = clean_id(match_df["IEDB_Protein_ID"]).dropna().unique().tolist()

    print(f"Unique matched IEDB source protein IDs: {len(matched_iedb_ids):,}")

    unresolved = []

    with (
        make_uniprot_session(user_agent="CR_pipeline/IEDB-export") as session,
        iedb_fasta_out.open("w", encoding="utf-8") as out,
    ):
        for protein_id in tqdm(matched_iedb_ids, desc="Fetching IEDB proteins", unit="protein"):
            try:
                fasta_text = fetch_uniprot_fasta(session, protein_id)
                record = SeqIO.read(StringIO(fasta_text), "fasta")
                if not record.seq:
                    raise ValueError("Empty FASTA sequence")
            except (requests.RequestException, ValueError) as exc:
                warnings.warn(f"{protein_id}: {type(exc).__name__}: {exc}", stacklevel=2)
                unresolved.append(protein_id)
                continue

            SeqIO.write(record, out, "fasta")
            time.sleep(IEDB_REQUEST_DELAY_SECONDS)

    resolved = len(matched_iedb_ids) - len(unresolved)
    print(f"Saved IEDB source protein FASTA to: {iedb_fasta_out}")
    print(f"Resolved IEDB source proteins: {resolved:,}")
    print(f"Unresolved IEDB source proteins: {len(unresolved):,}")

    unresolved_out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"IEDB_Protein_ID": unresolved}).to_csv(unresolved_out, index=False)
    print(f"Saved unresolved IDs report: {unresolved_out}")


def main() -> None:
    """Prepare prediction files and the optional DeepLocPro manifest."""
    matches, sequences = validate_export_inputs(*load_input_data())
    netsurfp_inputs = prepare_netsurfp_inputs(matches, sequences)
    deeplocpro_inputs = prepare_deeplocpro_inputs(matches, netsurfp_inputs)
    PREDICTIONS_DIR.mkdir(parents=True, exist_ok=True)
    export_pathogen_fastas(netsurfp_inputs, deeplocpro_inputs)
    manifest_out = PREDICTIONS_DIR / "pathogen_deeploc_prediction_manifest.csv"
    prediction_manifest = deeplocpro_inputs[["Prediction_ID", "Protein_ID", "Gram_status"]]
    if not prediction_manifest.empty:
        prediction_manifest.to_csv(manifest_out, index=False)
        print(f"Saved DeepLocPro prediction manifest to: {manifest_out}")
    else:
        print("No Gram-specific exports. Any older DeepLocPro files are unchanged.")

    export_iedb_source_fastas(matches)

    print(f"Prediction inputs directory: {PREDICTIONS_DIR}")


if __name__ == "__main__":
    main()
