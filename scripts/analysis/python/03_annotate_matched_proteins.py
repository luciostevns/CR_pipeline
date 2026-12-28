"""Annotate matched proteins while retaining the original protein identifiers.

The lookup stores one result per UniParc protein and proteome pair. Multiple
match rows can refer to the same occurrence.
"""

import time
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

import pandas as pd
import requests
from tqdm import tqdm

from crossreactivity.paths import MATCHING_DIR, PROCESSED_DIR
from crossreactivity.uniprot import (
    UNIPROT_BASE_URL,
    get_uniprot_response,
    get_uniprot_stream,
    make_uniprot_session,
    result_count,
)
from crossreactivity.utils import MISSING_TEXT_VALUES, clean_id, require_columns

INPUT_PATH = MATCHING_DIR / "iedb_match_regions_long_metadata.csv"
LOOKUP_PATH = MATCHING_DIR / "matched_uniparc_to_uniprotkb_occurrence_lookup.csv"
OUTPUT_PATH = PROCESSED_DIR / "iedb_match_regions_long_metadata_annotated.csv"


REQUEST_TIMEOUT = 120
REQUEST_DELAY_SECONDS = 0.2
CHECKPOINT_EVERY = 25
PAGE_SIZE = 500
PROTEOME_FIELDS = (
    "proteomes",
    "proteome",
    "proteomeId",
    "proteomeID",
    "proteomeIds",
    "proteomeIDs",
)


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


def clean_text(value: object) -> str:
    """Return a stripped string, or an empty string for missing values."""
    text = "" if pd.isna(value) else str(value).strip()
    return "" if text.casefold() in MISSING_TEXT_VALUES else text


def missing_text(series: pd.Series) -> pd.Series:
    """Identify missing values using the same rules as clean_text."""
    return series.astype("string").fillna("").str.strip().str.casefold().isin(MISSING_TEXT_VALUES)


def normalize_name(value: object) -> str:
    """Normalize an organism or annotation name for comparison."""
    return " ".join(clean_text(value).casefold().split())


def candidate_proteome_ids(candidate: dict) -> set[str]:
    """Return all proteome IDs exposed by a UniParc cross-reference."""
    # UniParc returns proteomes as a list of {id, component} objects.
    # Older inputs also use singular fields or lists of plain identifiers.
    ids = set()
    for key in PROTEOME_FIELDS:
        values = candidate.get(key, ())
        if not isinstance(values, (list, tuple, set)):
            values = [values]
        for value in values:
            fields = (
                (value.get("id"), value.get("proteomeId")) if isinstance(value, dict) else (value,)
            )
            for field in fields:
                if isinstance(field, str) and (identifier := clean_id(field)):
                    ids.add(identifier)
    return ids


class Candidate(NamedTuple):
    accession: str
    proteomes: set[str]
    organism: str
    annotation: str


def prepare_candidates(references: list[dict]) -> list[Candidate]:
    """Normalize active references once per UniParc ID, retaining their order."""
    candidates = []
    for ref in references:
        if ref.get("active") is not True:
            continue
        accession = clean_id(clean_text(ref.get("id")))
        if not accession:
            continue
        organism = ref.get("organism") or {}
        if not isinstance(organism, dict):
            raise ValueError("Invalid UniParc organism")
        candidates.append(
            Candidate(
                accession,
                candidate_proteome_ids(ref),
                normalize_name(organism.get("scientificName")),
                clean_text(ref.get("proteinName")),
            )
        )
    return candidates


def consensus_annotation(candidates: list[Candidate]) -> str | None:
    """Preserve the first spelling when all available names agree."""
    annotations = {}
    for candidate in candidates:
        if name := candidate.annotation:
            annotations.setdefault(normalize_name(name), name)
    return next(iter(annotations.values())) if len(annotations) == 1 else None


def extract_targets(match_df: pd.DataFrame) -> pd.DataFrame:
    """Return one row per normalized UniParc protein and proteome pair.

    Require a scientific or species name. Strain is optional. Reject conflicting
    non-null context values and keep the first row for each valid pair.
    """
    require_columns(match_df, TARGET_COLS, "Match table", error_type=KeyError)

    targets = match_df[TARGET_COLS].copy()
    for column in KEY_COLS:
        targets[column] = clean_id(targets[column])
    targets = targets.loc[targets["Pathogen_Protein_ID"].str.startswith("UPI", na=False)]

    missing_proteome = targets["Proteome_ID"].isna()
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
            f"Pathogen_Protein_ID + Proteome_ID key. Examples: {conflicts.index[:20].tolist()}"
        )

    return targets.drop_duplicates(KEY_COLS).sort_values(KEY_COLS, ignore_index=True)


def fetch_uniprotkb_cross_references(
    session: requests.Session,
    protein_id: str,
) -> list[dict]:
    """Retrieve all UniProtKB cross-references for one UniParc ID."""
    url = f"{UNIPROT_BASE_URL}/uniparc/{protein_id}/databases"

    filters = {"dbTypes": "UniProtKB/Swiss-Prot,UniProtKB/TrEMBL"}
    probe = get_uniprot_response(
        session, url, {**filters, "size": PAGE_SIZE}, timeout=REQUEST_TIMEOUT
    )
    expected = result_count(probe)
    # Reuse a complete first page. A stream replaces the first page in full.
    response = probe
    if expected > PAGE_SIZE or "next" in probe.links:
        response = get_uniprot_stream(
            session, f"{url}/stream", filters, probe, timeout=REQUEST_TIMEOUT
        )
    payload = response.json()
    refs = payload.get("results") if isinstance(payload, dict) else None
    if not isinstance(refs, list) or not all(isinstance(item, dict) for item in refs):
        raise ValueError("Invalid UniParc cross-reference results")
    if len(refs) != expected:
        raise ValueError(f"Expected {expected} cross-references, got {len(refs)}")
    return refs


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


def resolve_for_occurrence(target: dict, active: list[Candidate]) -> dict:
    """Prefer proteome, then scientific name, then species. Stop at the first matching level."""
    if not active:
        return resolution_result("no_active_mapping")

    proteome = clean_id(target["Proteome_ID"])
    scientific = normalize_name(target["Pathogen_Scientific_name"])
    species = normalize_name(target["Pathogen_Organism"])

    method = "exact_proteome"
    candidates = [c for c in active if proteome in c.proteomes]
    if not candidates and scientific:
        method = "exact_scientific_name"
        candidates = [c for c in active if c.organism == scientific]
    if not candidates and species:
        method = "unique_species"
        candidates = [
            c for c in active if c.organism == species or c.organism.startswith(species + " ")
        ]
    if not candidates:
        return resolution_result("no_occurrence_match")

    accessions = {c.accession for c in candidates}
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
        lookup[key] = clean_id(lookup[key])
    return lookup.drop_duplicates(KEY_COLS, keep="last").sort_values(KEY_COLS, ignore_index=True)


def load_existing_lookup() -> pd.DataFrame:
    """Load and validate an occurrence-level checkpoint if it exists."""
    if not LOOKUP_PATH.exists():
        return pd.DataFrame(columns=LOOKUP_COLS)

    lookup = pd.read_csv(LOOKUP_PATH, dtype=str)
    require_columns(lookup, LOOKUP_COLS, str(LOOKUP_PATH))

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
    with TemporaryDirectory(dir=LOOKUP_PATH.parent) as tmp:
        staged = Path(tmp) / LOOKUP_PATH.name
        lookup.to_csv(staged, index=False)
        staged.replace(LOOKUP_PATH)
    return lookup


def get_pending_targets(targets: pd.DataFrame, lookup: pd.DataFrame) -> pd.DataFrame:
    """Retry errors and skip completed protein/proteome pairs."""
    completed = lookup.loc[lookup["Resolution_Status"].isin(TERMINAL_STATUSES), KEY_COLS]
    keys = pd.MultiIndex.from_frame(targets[KEY_COLS])
    return targets.loc[~keys.isin(pd.MultiIndex.from_frame(completed))]


def retrieve_mappings(targets: pd.DataFrame) -> pd.DataFrame:
    """Skip completed occurrences and checkpoint new results by UniParc ID group."""
    existing = load_existing_lookup()
    pending = get_pending_targets(targets, existing)

    print(
        f"UniParc occurrences: {len(targets):,} total, {len(targets) - len(pending):,} completed, "
        f"{len(pending):,} pending or retryable"
    )
    if pending.empty:
        return existing if LOOKUP_PATH.exists() else save_checkpoint(existing, [])

    new_rows = []
    grouped = pending.groupby("Pathogen_Protein_ID", sort=False, dropna=False)
    progress = tqdm(grouped, total=grouped.ngroups, desc="Looking up UniParc IDs", unit="ID")
    with make_uniprot_session(
        user_agent="crossreactivity-uniparc-lookup/2.0", accept="application/json"
    ) as session:
        for index, (protein_id, group) in enumerate(progress, start=1):
            protein_id = clean_id(protein_id)
            try:
                references = fetch_uniprotkb_cross_references(session, protein_id)
                candidates = prepare_candidates(references)
                failure = None
            except (requests.RequestException, ValueError) as exc:
                message = f"{type(exc).__name__}: {clean_text(exc)}"[:500]
                failure = resolution_result("api_error", count=pd.NA, error=message)

            for target in group.to_dict("records"):
                result = failure or resolve_for_occurrence(target, candidates)
                new_rows.append(
                    {
                        "Pathogen_Protein_ID": protein_id,
                        "Proteome_ID": clean_id(target["Proteome_ID"]),
                        **result,
                    }
                )

            if index % CHECKPOINT_EVERY == 0:
                existing = save_checkpoint(existing, new_rows)
                new_rows = []
            time.sleep(REQUEST_DELAY_SECONDS)

    return save_checkpoint(existing, new_rows) if new_rows else existing


def add_mappings_to_matches(
    match_df: pd.DataFrame,
    lookup: pd.DataFrame,
) -> pd.DataFrame:
    """Add occurrence-specific IDs while preserving canonical UniParc IDs."""
    require_columns(
        match_df, [*KEY_COLS, "Pathogen_Annotation"], "Match table", error_type=KeyError
    )

    # Join on temporary keys so the original identifiers retain their spelling.
    annotated = match_df.copy()
    retrieved_id = "_Retrieved_UniProtKB_ID"
    retrieved = lookup[KEY_COLS + ["UniProtKB_ID", "Retrieved_Annotation"]].rename(
        columns={"UniProtKB_ID": retrieved_id}
    )
    join_keys = [f"_{key}_key" for key in KEY_COLS]
    for key, temp in zip(KEY_COLS, join_keys, strict=True):
        annotated[temp] = clean_id(annotated[key])
        retrieved[temp] = clean_id(retrieved.pop(key))
    annotated = annotated.merge(retrieved, how="left", on=join_keys, validate="many_to_one")

    if "UniProtKB_ID" not in annotated:
        insert_at = annotated.columns.get_loc("Pathogen_Protein_ID") + 1
        annotated.insert(insert_at, "UniProtKB_ID", pd.NA)

    current = clean_id(annotated["UniProtKB_ID"])
    incoming = clean_id(annotated[retrieved_id])
    conflicts = current.notna() & incoming.notna() & current.ne(incoming)
    if conflicts.any():
        examples = annotated.loc[conflicts, KEY_COLS + ["UniProtKB_ID", retrieved_id]].head(20)
        raise ValueError(
            "Existing and retrieved UniProtKB IDs disagree. Examples:\n"
            + examples.to_string(index=False)
        )

    fill_id_mask = current.isna() & incoming.notna()
    annotated.loc[fill_id_mask, "UniProtKB_ID"] = annotated[retrieved_id]

    annotations = annotated["Retrieved_Annotation"]
    fill_annotation_mask = missing_text(annotated["Pathogen_Annotation"]) & ~missing_text(
        annotations
    )
    annotated.loc[fill_annotation_mask, "Pathogen_Annotation"] = annotations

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


def main() -> None:
    print(f"Loading match table: {INPUT_PATH}")
    match_df = pd.read_csv(INPUT_PATH, dtype=str)

    targets = extract_targets(match_df)
    lookup = retrieve_mappings(targets)

    print(f"Saved occurrence-level lookup table: {LOOKUP_PATH}")
    current = targets[KEY_COLS].merge(lookup, on=KEY_COLS, how="left", validate="one_to_one")
    print("\nResolution status counts:")
    print(current["Resolution_Status"].value_counts(dropna=False).to_string())

    annotated = add_mappings_to_matches(match_df, lookup)
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    annotated.to_csv(OUTPUT_PATH, index=False)

    print(f"Saved annotated match table: {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
