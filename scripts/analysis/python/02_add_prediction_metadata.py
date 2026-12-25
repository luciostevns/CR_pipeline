from operator import itemgetter

import pandas as pd

from crossreactivity.paths import (
    DEEPLOC_DIR,
    IEDB_DIR,
    MATCHING_DIR,
    NETSURFP_DIR,
    PREDICTIONS_DIR,
    PROTEOMES_DIR,
    REPORTS_DIR,
)
from crossreactivity.utils import get_gram_status


def read_netsurfp_file(path) -> pd.DataFrame:
    """Read only the fields used for RSA, preserving unquoted commas in the first field."""
    columns = ["id", "n", "rsa"]
    rows = []
    with open(path, encoding="utf-8-sig") as file:
        header = [name.strip() for name in file.readline().split(",")]
        if header[0] != "id" or any(header.count(name) != 1 for name in columns):
            raise ValueError(f"{path.name}: expected id first and unique id, n and rsa columns")
        select = itemgetter(*(header.index(name) for name in columns))
        for line_number, line in enumerate(file, start=2):
            if not line.strip():
                continue
            fields = line.strip().rsplit(",", len(header) - 1)
            if len(fields) != len(header):
                print(
                    f"Skipping malformed line {path.name}, line {line_number}: found {len(fields)} fields"
                )
                continue
            rows.append(select(fields))

    return pd.DataFrame(rows, columns=columns)


def read_text_csv(path) -> pd.DataFrame:
    """Preserve identifiers such as those with leading zeros."""
    table = pd.read_csv(path, dtype=str)
    table.columns = table.columns.str.strip()
    return table.drop(columns=table.columns[table.columns.str.startswith("Unnamed")])


def concat_csv_files(files, description: str, *, reader=read_text_csv) -> pd.DataFrame:
    """Combine batches in the supplied order using the appropriate file reader."""
    if not files:
        raise FileNotFoundError(f"No files found for: {description}")
    return pd.concat([reader(path) for path in files], ignore_index=True)


def normalize_ids(values: pd.Series) -> pd.Series:
    """Normalize join keys without converting missing IDs to text."""
    return values.astype("string").str.strip().str.upper()


def prepare_manifest(manifest: pd.DataFrame) -> None:
    """Normalize the newly loaded manifest in place and check its join keys."""
    required_manifest_cols = {"Prediction_ID", "Protein_ID", "Gram_status"}
    missing_manifest_cols = required_manifest_cols - set(manifest.columns)
    if missing_manifest_cols:
        raise ValueError(
            "DeepLoc manifest is missing columns: " + ", ".join(sorted(missing_manifest_cols))
        )

    manifest["Prediction_ID_clean"] = normalize_ids(manifest["Prediction_ID"])
    manifest["Protein_ID_clean"] = normalize_ids(manifest["Protein_ID"])
    manifest["Gram_status"] = manifest["Gram_status"].astype("string").str.strip().str.lower()

    manifest_keys = ["Protein_ID_clean", "Gram_status"]
    if manifest[manifest_keys].isna().any(axis=None):
        raise ValueError("DeepLoc manifest contains missing protein or Gram keys.")
    if manifest.duplicated(manifest_keys).any():
        raise ValueError("DeepLoc manifest has duplicate Protein_ID + Gram_status rows.")
    if manifest["Prediction_ID_clean"].duplicated().any():
        raise ValueError("DeepLoc manifest contains duplicate Prediction_IDs.")


def load_prediction_inputs():
    """Load match and prediction tables, including DeepLocPro only for mapped organisms."""
    print("Loading matches and protein metadata...")
    match_df = read_text_csv(MATCHING_DIR / "iedb_match_regions_long.csv")
    protein_sequences = read_text_csv(PROTEOMES_DIR / "protein_sequences.csv")
    iedb_data = read_text_csv(IEDB_DIR / "wrangled_IEDB.csv")

    match_df["Gram_status"] = get_gram_status(match_df["Pathogen_Organism"])
    for column in ("Pathogen_Protein_ID", "IEDB_Protein_ID"):
        match_df[f"{column}_clean"] = normalize_ids(match_df[column])
    for table in (protein_sequences, iedb_data):
        table["Protein_ID_clean"] = normalize_ids(table["Protein_ID"])
    for table in (match_df, iedb_data):
        table["Assay_ID"] = table["Assay_ID"].astype("string").str.strip()

    if protein_sequences["Protein_ID_clean"].isna().any():
        raise ValueError("protein_sequences.csv contains missing Protein_IDs.")

    if protein_sequences["Protein_ID_clean"].duplicated().any():
        raise ValueError("protein_sequences.csv must contain one row per Protein_ID.")

    print("Loading NetSurfP predictions...")
    netsurfp_iedb = concat_csv_files(
        sorted(NETSURFP_DIR.glob("netsurfp_IEDB_prediction_*.csv")),
        "NetSurfP IEDB predictions",
        reader=read_netsurfp_file,
    )
    netsurfp_pathogen = concat_csv_files(
        sorted(NETSURFP_DIR.glob("netsurfp_pathogen_prediction_*.csv")),
        "NetSurfP pathogen predictions",
        reader=read_netsurfp_file,
    )

    print("Loading localization predictions...")
    deeploc_iedb = read_text_csv(DEEPLOC_DIR / "deeploc_IEDB_prediction.csv")
    if match_df["Gram_status"].notna().any():
        deeploc_manifest = read_text_csv(
            PREDICTIONS_DIR / "pathogen_deeploc_prediction_manifest.csv"
        )
        deeploc_pathogen = concat_csv_files(
            sorted(DEEPLOC_DIR.glob("deeplocpro_prediction_*.csv")),
            "DeepLocPro pathogen predictions",
        )
    else:
        deeploc_manifest = pd.DataFrame(columns=["Prediction_ID", "Protein_ID", "Gram_status"])
        deeploc_pathogen = pd.DataFrame(columns=["ACC", "Localization"])

    prepare_manifest(deeploc_manifest)
    deeploc_pathogen["Prediction_ID_clean"] = normalize_ids(deeploc_pathogen["ACC"])

    # Each predictor formats the original FASTA identifier differently.
    netsurfp_iedb["Protein_ID_clean"] = (
        netsurfp_iedb["id"]
        .astype("string")
        .str.extract(r">(?:sp|tr)_([^_]+)_", expand=False)
        .str.upper()
    )

    netsurfp_pathogen["Protein_ID_clean"] = (
        netsurfp_pathogen["id"]
        .astype(str)
        .str.extract(r"^>?([A-Za-z0-9]+)", expand=False)
        .str.upper()
    )

    deeploc_iedb["Protein_ID_clean"] = (
        deeploc_iedb["Protein_ID"]
        .astype(str)
        .str.extract(r"(?:sp|tr)_([^_]+)_", expand=False)
        .str.upper()
    )

    return (
        match_df,
        protein_sequences,
        deeploc_manifest,
        iedb_data,
        netsurfp_iedb,
        netsurfp_pathogen,
        deeploc_iedb,
        deeploc_pathogen,
    )


def add_input_metadata(
    match_df: pd.DataFrame,
    protein_sequences: pd.DataFrame,
    iedb_data: pd.DataFrame,
) -> pd.DataFrame:
    """Add protein lengths and the first recorded MHC restriction per assay."""
    sequences = protein_sequences["Sequence"].set_axis(protein_sequences["Protein_ID_clean"])
    if not sequences.index.is_unique:
        raise ValueError("protein_sequences.csv must contain one row per Protein_ID.")
    lengths = match_df["Pathogen_Protein_ID_clean"].map(sequences.astype("string").str.len())
    if lengths.isna().any():
        missing = match_df.loc[lengths.isna(), "Pathogen_Protein_ID_clean"].dropna().unique()[:10]
        raise ValueError(
            "Matched pathogen proteins missing from protein_sequences.csv: " + ", ".join(missing)
        )

    restrictions = iedb_data.drop_duplicates("Assay_ID").set_index("Assay_ID")["MHC_restriction"]
    return match_df.assign(
        Pathogen_Protein_Length=lengths,
        MHC_restriction=match_df["Assay_ID"].map(restrictions),
    )


def check_prediction_coverage(
    match_df: pd.DataFrame,
    netsurfp_iedb: pd.DataFrame,
    netsurfp_pathogen: pd.DataFrame,
    deeploc_iedb: pd.DataFrame,
    deeploc_pathogen: pd.DataFrame,
) -> None:
    """Report missing predictions once per expected ID, including Gram class for DeepLocPro."""
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    iedb_ids = set(match_df["IEDB_Protein_ID_clean"].dropna())
    pathogen_ids = set(match_df["Pathogen_Protein_ID_clean"].dropna())
    prediction_ids = set(match_df["Prediction_ID_clean"].dropna())

    print("Expected matched IEDB proteins:", len(iedb_ids))
    print("Expected matched pathogen proteins:", len(pathogen_ids))
    print("Expected Gram-specific pathogen DeepLoc predictions:", len(prediction_ids))

    for name, expected, predictions, column in [
        ("netsurfp_iedb", iedb_ids, netsurfp_iedb, "IEDB_Protein_ID"),
        ("netsurfp_pathogen", pathogen_ids, netsurfp_pathogen, "Pathogen_Protein_ID"),
        ("deeploc_iedb", iedb_ids, deeploc_iedb, "IEDB_Protein_ID"),
    ]:
        missing = expected - set(predictions["Protein_ID_clean"].dropna())
        print(f"Missing from {name}: {len(missing)}")
        pd.DataFrame({column: sorted(missing)}).to_csv(
            REPORTS_DIR / f"missing_{name}_ids.csv", index=False
        )

    missing = prediction_ids - set(deeploc_pathogen["Prediction_ID_clean"].dropna())
    print("Missing from DeepLocPro pathogen:", len(missing))
    columns = ["Prediction_ID_clean", "Pathogen_Protein_ID_clean", "Gram_status"]
    report = match_df.loc[match_df["Prediction_ID_clean"].isin(missing), columns].drop_duplicates()
    report.columns = ["Prediction_ID", "Protein_ID", "Gram_status"]
    report.sort_values("Prediction_ID").to_csv(
        REPORTS_DIR / "missing_deeploc_pathogen_ids.csv", index=False
    )


def add_pathogen_prediction_ids(
    match_df: pd.DataFrame,
    deeploc_manifest: pd.DataFrame,
) -> pd.DataFrame:
    """Attach the manifest ID for each mapped protein and Gram class."""
    keys = ["Pathogen_Protein_ID_clean", "Gram_status"]
    manifest = deeploc_manifest.rename(columns={"Protein_ID_clean": keys[0]})
    match_df = match_df.merge(
        manifest[[*keys, "Prediction_ID_clean"]], on=keys, how="left", validate="many_to_one"
    )
    missing = match_df["Gram_status"].notna() & match_df["Prediction_ID_clean"].isna()
    if missing.any():
        pairs = match_df.loc[missing, keys].drop_duplicates().head(10)
        examples = (f"{protein} ({gram})" for protein, gram in pairs.itertuples(index=False))
        raise ValueError(
            "Matched protein/Gram pairs missing from the DeepLoc manifest: " + ", ".join(examples)
        )
    return match_df


def unique_prediction_metadata(
    df: pd.DataFrame,
    key: str,
    value: str,
    description: str,
) -> pd.DataFrame:
    """Ignore missing keys and collapse identical predictions, rejecting conflicts."""
    metadata = df[[key, value]].dropna(subset=[key]).drop_duplicates()
    conflicts = metadata.groupby(key, dropna=False)[value].nunique(dropna=False)
    conflicts = conflicts[conflicts > 1]

    if not conflicts.empty:
        examples = ", ".join(conflicts.index.astype(str)[:10])
        raise ValueError(f"Conflicting {description} predictions for: {examples}")

    return metadata.drop_duplicates(key)


def add_deeploc_metadata(
    match_df: pd.DataFrame,
    deeploc_iedb: pd.DataFrame,
    deeploc_pathogen: pd.DataFrame,
) -> pd.DataFrame:
    """Look up localization by source protein ID or Gram-specific prediction ID."""
    iedb = unique_prediction_metadata(
        deeploc_iedb, "Protein_ID_clean", "Localizations", "IEDB DeepLoc"
    ).set_index("Protein_ID_clean")["Localizations"]
    pathogen = unique_prediction_metadata(
        deeploc_pathogen, "Prediction_ID_clean", "Localization", "pathogen DeepLoc"
    ).set_index("Prediction_ID_clean")["Localization"]

    return match_df.drop(columns=["Gram_status", "Prediction_ID_clean"]).assign(
        pathogen_prot_location=match_df["Prediction_ID_clean"].map(pathogen),
        IEDB_prot_location=match_df["IEDB_Protein_ID_clean"].map(iedb),
    )


def prepare_numeric_columns(
    match_df_meta: pd.DataFrame, netsurfp_iedb: pd.DataFrame, netsurfp_pathogen: pd.DataFrame
) -> None:
    """Convert numeric fields in place, treating invalid values as missing."""
    for table in (netsurfp_iedb, netsurfp_pathogen):
        for column in ("n", "rsa"):
            table[column] = pd.to_numeric(table[column], errors="coerce")

    columns = [
        "Pathogen_Protein_Length",
        "Pathogen_Start",
        "Pathogen_End",
        "Epitope_Start",
        "Epitope_End",
        "IEDB_Match_Start",
        "IEDB_Match_End",
    ]
    for column in columns:
        if column in match_df_meta:
            match_df_meta[column] = pd.to_numeric(match_df_meta[column], errors="coerce")


def build_rsa_lookup(netsurfp_df: pd.DataFrame) -> dict:
    """Group available residue measurements by protein without expanding the match table."""
    valid = netsurfp_df.dropna(subset=["Protein_ID_clean", "n", "rsa"])
    return {
        protein_id: group[["n", "rsa"]].sort_values("n").reset_index(drop=True)
        for protein_id, group in valid.groupby("Protein_ID_clean")
    }


def mean_rsa_for_region(rsa_lookup: dict, protein_id, start, end) -> float | None:
    """Return the arithmetic mean of residue RSA values between one-based endpoints.

    Both endpoints are included, in either order. Missing observations are
    omitted, repeated observations count separately, and an empty region
    returns None.
    """
    if pd.isna(protein_id) or pd.isna(start) or pd.isna(end):
        return None

    protein_id = str(protein_id).strip().upper()

    if protein_id not in rsa_lookup:
        return None

    try:
        start = int(start)
        end = int(end)
    except ValueError:
        return None

    if start > end:
        start, end = end, start

    rsa_df = rsa_lookup[protein_id]

    region_rsa = rsa_df.loc[rsa_df["n"].between(start, end), "rsa"]

    return None if region_rsa.empty else region_rsa.mean()


def add_rsa_metadata(
    match_df_meta: pd.DataFrame,
    netsurfp_iedb: pd.DataFrame,
    netsurfp_pathogen: pd.DataFrame,
) -> pd.DataFrame:
    """Add mean RSA for both matched regions and the full IEDB epitope."""
    pathogen = build_rsa_lookup(netsurfp_pathogen)
    iedb = build_rsa_lookup(netsurfp_iedb)

    def region_means(lookup, id_column, start_column, end_column):
        regions = zip(
            match_df_meta[id_column], match_df_meta[start_column], match_df_meta[end_column]
        )
        return [mean_rsa_for_region(lookup, protein, start, end) for protein, start, end in regions]

    return match_df_meta.assign(
        rsa_pathogen_peptide_mean=region_means(
            pathogen, "Pathogen_Protein_ID_clean", "Pathogen_Start", "Pathogen_End"
        ),
        rsa_iedb_matched_region_mean=region_means(
            iedb, "IEDB_Protein_ID_clean", "IEDB_Match_Start", "IEDB_Match_End"
        ),
        rsa_epitope_mean=region_means(
            iedb, "IEDB_Protein_ID_clean", "Epitope_Start", "Epitope_End"
        ),
    )


def print_final_diagnostics(matches: pd.DataFrame) -> None:
    """Summarize distinct identifiers and missing values in the enriched table."""
    identifiers = {
        "Pathogen_Protein_ID_clean": "pathogen proteins",
        "IEDB_Protein_ID_clean": "IEDB proteins",
        "Assay_ID": "assays",
        "Match_ID": "core matches",
    }
    fields = {
        "Pathogen_Organism": "Pathogen organism",
        "Pathogen_Protein_Length": "Pathogen protein length",
        "MHC_restriction": "IEDB MHC restriction",
        "pathogen_prot_location": "Pathogen location",
        "IEDB_prot_location": "IEDB location",
        "rsa_pathogen_peptide_mean": "Pathogen matched peptide RSA",
        "rsa_iedb_matched_region_mean": "IEDB matched region RSA",
        "rsa_epitope_mean": "IEDB full epitope RSA",
    }
    print(f"Rows: {len(matches):,}")
    for column, label in identifiers.items():
        if column in matches:
            print(f"Unique {label}: {matches[column].nunique():,}")
    for column, label in fields.items():
        if column in matches:
            print(f"{label} missing: {matches[column].isna().sum():,}")


def main() -> None:
    (
        match_df,
        protein_sequences,
        deeploc_manifest,
        iedb_data,
        netsurfp_iedb,
        netsurfp_pathogen,
        deeploc_iedb,
        deeploc_pathogen,
    ) = load_prediction_inputs()

    match_df = add_input_metadata(match_df, protein_sequences, iedb_data)
    match_df = add_pathogen_prediction_ids(match_df, deeploc_manifest)
    check_prediction_coverage(
        match_df, netsurfp_iedb, netsurfp_pathogen, deeploc_iedb, deeploc_pathogen
    )

    match_df_meta = add_deeploc_metadata(match_df, deeploc_iedb, deeploc_pathogen)
    prepare_numeric_columns(match_df_meta, netsurfp_iedb, netsurfp_pathogen)
    match_df_meta = add_rsa_metadata(match_df_meta, netsurfp_iedb, netsurfp_pathogen)
    print_final_diagnostics(match_df_meta)

    output_path = MATCHING_DIR / "iedb_match_regions_long_metadata.csv"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    match_df_meta.to_csv(output_path, index=False)

    print(f"Saved: {output_path}")


if __name__ == "__main__":
    main()
