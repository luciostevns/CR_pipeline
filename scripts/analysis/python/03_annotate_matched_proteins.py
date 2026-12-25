"""Annotate matched proteins while retaining the original protein identifiers.

The lookup stores one result per UniParc protein and proteome pair. Multiple
match rows can refer to the same occurrence.
"""

import time

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from tqdm import tqdm
from urllib3.util.retry import Retry

from crossreactivity.paths import MATCHING_DIR, PROCESSED_DIR

INPUT_PATH = MATCHING_DIR / "iedb_match_regions_long_metadata.csv"
LOOKUP_PATH = MATCHING_DIR / "matched_uniparc_to_uniprotkb_occurrence_lookup.csv"
OUTPUT_PATH = PROCESSED_DIR / "iedb_match_regions_long_metadata_annotated.csv"

UNIPARC_URL = "https://rest.uniprot.org/uniparc/{protein_id}/databases"

REQUEST_TIMEOUT = 120
REQUEST_DELAY = 0.2
CHECKPOINT_EVERY = 25


MISSING_TEXT_VALUES = {"", "na", "nan", "none", "null"}
KEY_COLS = ["Pathogen_Protein_ID", "Proteome_ID"]
TARGET_CONTEXT_COLS = ["Pathogen_Scientific_name", "Pathogen_Organism", "Pathogen_Strain"]
TARGET_COLS = KEY_COLS + TARGET_CONTEXT_COLS

LOOKUP_COLS = KEY_COLS + [
    "UniProtKB_ID",
    "Retrieved_Annotation",
    "Resolution_Status",
    "Candidate_Count",
    "Resolution_Method",
    "Error_Message",
]

TERMINAL_STATUSES = {
    "resolved_unique",
    "ambiguous_multiple",
    "no_active_mapping",
    "no_occurrence_match",
}

ALL_STATUSES = TERMINAL_STATUSES | {"api_error"}


def clean_text(value) -> str:
    """Return a stripped string, or an empty string for missing values."""
    text = "" if pd.isna(value) else str(value).strip()
    return "" if text.casefold() in MISSING_TEXT_VALUES else text


def missing_text(series: pd.Series) -> pd.Series:
    """Identify missing values using the same rules as clean_text."""
    return series.fillna("").astype(str).str.strip().str.casefold().isin(MISSING_TEXT_VALUES)


def normalize_identifier(value) -> str:
    """Normalize a protein or proteome identifier for matching."""
    return clean_text(value).upper()


def normalize_name(value) -> str:
    """Normalize an organism or annotation name for comparison."""
    return " ".join(clean_text(value).casefold().split())


def candidate_organism(candidate: dict) -> str:
    """Return the scientific name from a UniParc cross-reference."""
    organism = candidate.get("organism") or {}
    return clean_text(organism.get("scientificName"))


def candidate_proteome_ids(candidate: dict) -> set[str]:
    """Return all proteome IDs exposed by a UniParc cross-reference."""
    values = []

    for key in ("proteomeId", "proteomeID", "proteomeIds", "proteomeIDs"):
        value = candidate.get(key)

        if isinstance(value, (list, tuple, set)):
            values.extend(value)
        elif value is not None:
            values.append(value)

    proteome = candidate.get("proteome")

    if isinstance(proteome, dict):
        values.extend([proteome.get("id"), proteome.get("proteomeId")])
    elif proteome is not None:
        values.append(proteome)

    return set(map(normalize_identifier, values)) - {""}


def same_species(candidate: dict, species: str) -> bool:
    """Match a species name to a possibly strain-specific organism name."""
    candidate_name = normalize_name(candidate_organism(candidate))
    species_name = normalize_name(species)

    if not candidate_name or not species_name:
        return False

    return candidate_name == species_name or candidate_name.startswith(species_name + " ")


def consensus_annotation(candidates: list[dict]) -> str | None:
    """Return a protein name only when all available names agree."""
    annotations = {}

    for candidate in candidates:
        annotation = clean_text(candidate.get("proteinName"))

        if annotation:
            annotations.setdefault(normalize_name(annotation), annotation)

    if len(annotations) == 1:
        return next(iter(annotations.values()))

    return None


def make_session() -> requests.Session:
    """Create a session that retries temporary UniProt API failures."""
    session = requests.Session()

    retry = Retry(
        total=5,
        connect=5,
        read=5,
        backoff_factor=2,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"],
        respect_retry_after_header=True,
        raise_on_status=False,
    )

    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.mount("http://", adapter)

    session.headers.update(
        {
            "Accept": "application/json",
            "User-Agent": "crossreactivity-uniparc-lookup/2.0",
        }
    )

    return session


def extract_targets(match_df: pd.DataFrame) -> pd.DataFrame:
    """Return one row per normalized UniParc protein and proteome pair.

    Require a scientific or species name. Strain is optional. Reject conflicting
    non-null context values and keep the first row for each valid pair.
    """
    missing_cols = set(TARGET_COLS) - set(match_df.columns)
    if missing_cols:
        raise KeyError("Missing required columns: " + ", ".join(sorted(missing_cols)))

    targets = match_df[TARGET_COLS].copy()
    for column in KEY_COLS:
        targets[column] = targets[column].map(normalize_identifier)
    targets = targets.loc[targets["Pathogen_Protein_ID"].str.startswith("UPI")].drop_duplicates()

    missing_proteome = targets["Proteome_ID"].eq("")
    if missing_proteome.any():
        examples = targets.loc[missing_proteome, "Pathogen_Protein_ID"].unique()[:20]
        raise ValueError(
            "Matched UniParc rows are missing Proteome_ID. Examples: " + ", ".join(examples)
        )

    missing_names = missing_text(targets["Pathogen_Scientific_name"]) & missing_text(
        targets["Pathogen_Organism"]
    )
    if missing_names.any():
        examples = (
            targets.loc[missing_names, KEY_COLS].drop_duplicates().head(20).to_dict("records")
        )
        raise ValueError(
            f"Matched UniParc occurrences lack both scientific and species names. Examples: {examples}"
        )

    counts = targets.groupby(KEY_COLS)[TARGET_CONTEXT_COLS].nunique()
    conflicts = counts[counts.gt(1).any(axis=1)]
    if not conflicts.empty:
        raise ValueError(
            "Conflicting occurrence metadata were found for the same "
            f"Pathogen_Protein_ID + Proteome_ID key. Examples: {conflicts.index.tolist()[:20]}"
        )

    return targets.sort_values(KEY_COLS).drop_duplicates(KEY_COLS, ignore_index=True)


def fetch_uniprotkb_cross_references(
    session: requests.Session,
    protein_id: str,
) -> list[dict]:
    """Retrieve all UniProtKB cross-references for one UniParc ID."""
    url = UNIPARC_URL.format(protein_id=protein_id)

    params = {
        "dbTypes": "UniProtKB/Swiss-Prot,UniProtKB/TrEMBL",
        "size": 500,
    }

    cross_references = []

    while url:
        response = session.get(url, params=params, timeout=REQUEST_TIMEOUT)
        response.raise_for_status()

        cross_references.extend(response.json().get("results", []))

        url = response.links.get("next", {}).get("url")
        params = None

    return cross_references


def active_accession_candidates(
    cross_references: list[dict],
) -> list[dict]:
    """Return active cross-references with a usable UniProtKB accession."""
    return [
        candidate
        for candidate in cross_references
        if (candidate.get("active") is True and clean_text(candidate.get("id")))
    ]


def resolution_result(
    status: str, *, accession=None, annotation=None, count=0, method=None, error=None
) -> dict:
    """Format the six outcome fields shared by all checkpoint rows."""
    return {
        "UniProtKB_ID": accession,
        "Retrieved_Annotation": annotation,
        "Resolution_Status": status,
        "Candidate_Count": count,
        "Resolution_Method": method,
        "Error_Message": error,
    }


def resolve_for_occurrence(target: pd.Series | dict, cross_references: list[dict]) -> dict:
    """Use the first matching level: proteome, scientific name, then species.

    An ambiguous accession can still have a consensus annotation.
    """
    active_candidates = active_accession_candidates(cross_references)
    if not active_candidates:
        return resolution_result("no_active_mapping")

    target_proteome = normalize_identifier(target["Proteome_ID"])
    target_scientific_name = normalize_name(target["Pathogen_Scientific_name"])
    target_species = clean_text(target["Pathogen_Organism"])

    method = "exact_proteome"
    candidates = [
        candidate
        for candidate in active_candidates
        if target_proteome in candidate_proteome_ids(candidate)
    ]
    if not candidates and target_scientific_name:
        method = "exact_scientific_name"
        candidates = [
            candidate
            for candidate in active_candidates
            if normalize_name(candidate_organism(candidate)) == target_scientific_name
        ]
    if not candidates:
        method = "unique_species"
        candidates = [c for c in active_candidates if same_species(c, target_species)]
    if not candidates:
        return resolution_result("no_occurrence_match")

    accessions = {normalize_identifier(c.get("id")) for c in candidates}
    unique = len(accessions) == 1
    return resolution_result(
        "resolved_unique" if unique else "ambiguous_multiple",
        accession=next(iter(accessions)) if unique else None,
        annotation=consensus_annotation(candidates),
        count=len(accessions),
        method=method,
    )


def format_lookup(lookup: pd.DataFrame) -> pd.DataFrame:
    """Keep the last result for each normalized occurrence and sort checkpoint rows."""
    lookup = lookup.reindex(columns=LOOKUP_COLS, fill_value=pd.NA)
    for key in KEY_COLS:
        lookup[key] = lookup[key].map(normalize_identifier)
    return lookup.drop_duplicates(KEY_COLS, keep="last").sort_values(KEY_COLS, ignore_index=True)


def load_existing_lookup() -> pd.DataFrame:
    """Load and validate an occurrence-level checkpoint if it exists."""
    if not LOOKUP_PATH.exists():
        return pd.DataFrame(columns=LOOKUP_COLS)

    lookup = pd.read_csv(LOOKUP_PATH, dtype=str)
    missing_cols = set(LOOKUP_COLS) - set(lookup.columns)

    if missing_cols:
        raise ValueError(
            f"Existing lookup has an incompatible schema: {LOOKUP_PATH}. "
            "Move or remove it before rerunning. Missing columns: "
            + ", ".join(sorted(missing_cols))
        )

    unknown_statuses = set(lookup["Resolution_Status"].dropna().astype(str)) - ALL_STATUSES

    if unknown_statuses:
        raise ValueError(
            "Existing lookup contains unknown Resolution_Status values: "
            + ", ".join(sorted(unknown_statuses))
        )

    return format_lookup(lookup)


def save_checkpoint(existing: pd.DataFrame, new_rows: list[dict]) -> pd.DataFrame:
    """Append new outcomes before deduplication so retries replace older results."""
    if new_rows:
        existing = pd.concat([existing, pd.DataFrame(new_rows)], ignore_index=True)
    lookup = format_lookup(existing)
    LOOKUP_PATH.parent.mkdir(parents=True, exist_ok=True)
    lookup.to_csv(LOOKUP_PATH, index=False)
    return lookup


def retrieve_mappings(targets: pd.DataFrame) -> pd.DataFrame:
    """Skip completed occurrences and checkpoint new results by UniParc ID group."""
    existing = load_existing_lookup()
    completed = existing["Resolution_Status"].isin(TERMINAL_STATUSES)
    completed_keys = set(existing.loc[completed, KEY_COLS].itertuples(index=False, name=None))
    keys = targets[KEY_COLS].itertuples(index=False, name=None)
    pending = targets.loc[[key not in completed_keys for key in keys]]

    print(
        f"UniParc occurrences: {len(targets):,} total, {len(targets) - len(pending):,} completed, "
        f"{len(pending):,} pending or retryable"
    )
    if pending.empty:
        return save_checkpoint(existing, [])

    new_rows = []
    grouped = pending.groupby("Pathogen_Protein_ID", sort=False, dropna=False)
    progress = tqdm(grouped, total=grouped.ngroups, desc="Looking up UniParc IDs", unit="ID")
    with make_session() as session:
        for index, (protein_id, group) in enumerate(progress, start=1):
            protein_id = normalize_identifier(protein_id)
            try:
                references = fetch_uniprotkb_cross_references(session, protein_id)
                failure = None
            except requests.RequestException as exc:
                references = []
                message = clean_text(exc)[:500] or exc.__class__.__name__
                failure = resolution_result("api_error", count=pd.NA, error=message)

            for _, target in group.iterrows():
                result = failure or resolve_for_occurrence(target, references)
                new_rows.append(
                    {
                        "Pathogen_Protein_ID": protein_id,
                        "Proteome_ID": normalize_identifier(target["Proteome_ID"]),
                        **result,
                    }
                )

            if index % CHECKPOINT_EVERY == 0:
                existing = save_checkpoint(existing, new_rows)
                new_rows = []
            time.sleep(REQUEST_DELAY)

    return save_checkpoint(existing, new_rows)


def add_mappings_to_matches(
    match_df: pd.DataFrame,
    lookup: pd.DataFrame,
) -> pd.DataFrame:
    """Add occurrence-specific IDs while preserving canonical UniParc IDs."""
    missing_cols = {*KEY_COLS, "Pathogen_Annotation"} - set(match_df.columns)
    if missing_cols:
        raise KeyError("Missing required match-table columns: " + ", ".join(sorted(missing_cols)))

    # Join on temporary keys so the original identifiers retain their spelling.
    annotated = match_df.copy()
    retrieved_id = "_Retrieved_UniProtKB_ID"
    retrieved = lookup[KEY_COLS + ["UniProtKB_ID", "Retrieved_Annotation"]].rename(
        columns={"UniProtKB_ID": retrieved_id}
    )
    join_keys = []
    for key in KEY_COLS:
        temp = f"_{key}_key"
        join_keys.append(temp)
        annotated[temp] = annotated[key].map(normalize_identifier)
        retrieved[temp] = retrieved.pop(key).map(normalize_identifier)
    annotated = annotated.merge(retrieved, how="left", on=join_keys, validate="many_to_one")

    if "UniProtKB_ID" not in annotated:
        insert_at = annotated.columns.get_loc("Pathogen_Protein_ID") + 1
        annotated.insert(insert_at, "UniProtKB_ID", pd.NA)

    current = annotated["UniProtKB_ID"].map(normalize_identifier)
    incoming = annotated[retrieved_id].map(normalize_identifier)
    conflicts = current.ne("") & incoming.ne("") & current.ne(incoming)
    if conflicts.any():
        examples = annotated.loc[conflicts, KEY_COLS + ["UniProtKB_ID", retrieved_id]].head(20)
        raise ValueError(
            "Existing and retrieved UniProtKB IDs disagree. Examples:\n"
            + examples.to_string(index=False)
        )

    fill_id_mask = current.eq("") & incoming.ne("")
    annotated.loc[fill_id_mask, "UniProtKB_ID"] = annotated.loc[fill_id_mask, retrieved_id]

    annotations = annotated["Retrieved_Annotation"]
    fill_annotation_mask = missing_text(annotated["Pathogen_Annotation"]) & ~missing_text(
        annotations
    )
    annotated.loc[fill_annotation_mask, "Pathogen_Annotation"] = annotations[fill_annotation_mask]

    # Older tables may include a redundant copy of the canonical protein ID.
    annotated = annotated.drop(
        columns=[*join_keys, retrieved_id, "Retrieved_Annotation", "UniParc_ID"], errors="ignore"
    )

    print(f"Match rows receiving a unique UniProtKB ID: {fill_id_mask.sum():,}")
    print(f"Match rows receiving a consensus annotation: {fill_annotation_mask.sum():,}")
    print(
        "Match rows still lacking annotation: "
        f"{missing_text(annotated['Pathogen_Annotation']).sum():,}"
    )

    return annotated


def print_resolution_summary(lookup: pd.DataFrame) -> None:
    """Print occurrence-level resolution counts."""
    print("\nResolution status counts:")
    print(lookup["Resolution_Status"].value_counts(dropna=False).to_string())


def main() -> None:
    print(f"Loading match table: {INPUT_PATH}")
    match_df = pd.read_csv(INPUT_PATH, dtype=str)

    targets = extract_targets(match_df)
    lookup = retrieve_mappings(targets)

    print(f"Saved occurrence-level lookup table: {LOOKUP_PATH}")
    print_resolution_summary(lookup)

    annotated = add_mappings_to_matches(match_df, lookup)
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    annotated.to_csv(OUTPUT_PATH, index=False)

    print(f"Saved annotated match table: {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
