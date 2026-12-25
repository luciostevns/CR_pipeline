"""Store one sequence per protein ID while retaining its occurrences across proteomes."""

import re

import pandas as pd
from Bio import SeqIO
from tqdm import tqdm

from crossreactivity.paths import PROTEOMES_DIR, UNIPROT_RAW_DIR


def header_value(header: str, field: str) -> str | None:
    """Read a space-delimited FIELD=value tag from a FASTA header."""
    match = re.search(rf"(?:^| ){field}=([^ ]+)", header)
    return match.group(1) if match else None


def parse_annotation(header: str) -> str | None:
    """Extract the description between the identifier and the first known metadata tag."""
    parts = header.split(maxsplit=1)
    if len(parts) < 2:
        return None
    annotation = re.split(
        r"(?:^| )(?:OS|OX|GN|PE|SV|PROTEOME|SOURCE_DB|status)=",
        parts[1],
        maxsplit=1,
    )[0].strip()
    return annotation or None


def parse_fasta() -> pd.DataFrame:
    """Read FASTA records with the PROTEOME and SOURCE_DB tags added by step 03."""
    rows = []
    records = SeqIO.parse(UNIPROT_RAW_DIR / "all_proteomes.fasta", "fasta")
    for record in tqdm(records, desc="Parsing proteins", unit="seq"):
        header = record.description
        match = re.match(r"(?:sp|tr)\|([^|]+)\|", header)
        proteome_id = header_value(header, "PROTEOME")
        source = header_value(header, "SOURCE_DB")
        if not proteome_id:
            raise ValueError(f"Missing PROTEOME in FASTA record {record.id}")
        if not source:
            raise ValueError(f"Missing SOURCE_DB in FASTA record {record.id}")
        rows.append(
            (
                match.group(1) if match else record.id,
                proteome_id,
                parse_annotation(header),
                header_value(header, "GN"),
                str(record.seq),
                source,
            )
        )
    return pd.DataFrame(
        rows,
        columns=[
            "Protein_ID",
            "Proteome_ID",
            "Annotation",
            "Gene_name",
            "Sequence",
            "Source_database",
        ],
    )


def print_audit(proteins: pd.DataFrame, occurrences: pd.DataFrame) -> None:
    """Summarize raw records before removing duplicate occurrences."""
    print(f"Total raw FASTA rows: {len(proteins):,}")
    for source in ["UniProtKB", "UniParc"]:
        rows = proteins[proteins["Source_database"].eq(source)]
        print(
            f"{source} rows: {len(rows):,} (unique Protein_IDs: {rows['Protein_ID'].nunique():,})"
        )

    known_species = occurrences[["Protein_ID", "Genus_species", "Strain"]].dropna(
        subset=["Protein_ID", "Genus_species"]
    )
    known_species = known_species[known_species["Genus_species"].astype(str).str.strip().ne("")]
    known_strain = known_species.dropna(subset=["Strain"])
    known_strain = known_strain[known_strain["Strain"].astype(str).str.strip().ne("")]
    multi_strain = (
        known_strain.groupby(["Protein_ID", "Genus_species"])["Strain"].transform("nunique").gt(1)
    )
    print(
        "Same Protein_ID and Genus_species, different strains: "
        f"{multi_strain.sum():,} rows "
        f"({known_strain.loc[multi_strain, 'Protein_ID'].nunique():,} unique Protein_IDs)"
    )

    cross_species = known_species.groupby("Protein_ID")["Genus_species"].transform("nunique").gt(1)
    print(
        "Same Protein_ID, different genus and/or species: "
        f"{cross_species.sum():,} rows "
        f"({known_species.loc[cross_species, 'Protein_ID'].nunique():,} unique Protein_IDs)"
    )


def build_occurrences(proteins: pd.DataFrame, proteomes: pd.DataFrame) -> pd.DataFrame:
    """Attach one metadata row per proteome, retaining duplicate records for the audit."""
    missing = proteins.loc[~proteins["Proteome_ID"].isin(proteomes["Proteome_ID"]), "Proteome_ID"]
    if not missing.empty:
        examples = ", ".join(missing.unique()[:10])
        raise ValueError(f"Proteome IDs missing from metadata: {examples}")

    organism_cols = ["Proteome_ID", "Scientific_name", "Genus_species", "Strain"]

    return proteins[["Protein_ID", "Proteome_ID"]].merge(
        proteomes[organism_cols], on="Proteome_ID", how="left", validate="many_to_one"
    )


def build_sequences(proteins: pd.DataFrame) -> pd.DataFrame:
    """Keep distinct protein IDs even when they share a sequence.

    Each ID must have a single sequence. For duplicate rows, take the first
    nonmissing annotation and gene name independently, in FASTA order.
    """
    sequences = proteins.groupby(["Protein_ID", "Sequence"], as_index=False, sort=False)[
        ["Annotation", "Gene_name"]
    ].first()
    conflicts = sequences["Protein_ID"].duplicated(keep=False)
    if conflicts.any():
        examples = ", ".join(sequences.loc[conflicts, "Protein_ID"].unique()[:10])
        raise ValueError(f"Protein IDs with multiple sequences: {examples}")

    return sequences[["Protein_ID", "Sequence", "Annotation", "Gene_name"]]


def main() -> None:
    """Audit the raw records and write the sequence and occurrence tables."""
    proteins = parse_fasta()
    proteomes = pd.read_csv(
        PROTEOMES_DIR / "pathogenic_bacteria_proteome.csv",
        dtype=str,
    )
    raw_occurrences = build_occurrences(proteins, proteomes)
    print_audit(proteins, raw_occurrences)
    occurrences = raw_occurrences.drop_duplicates()

    sequences = build_sequences(proteins)
    sequences.to_csv(PROTEOMES_DIR / "protein_sequences.csv", index=False)
    occurrences.to_csv(PROTEOMES_DIR / "protein_occurrences.csv", index=False)

    print(f"Unique protein IDs: {len(sequences):,}")
    print(f"Protein occurrences: {len(occurrences):,}")


if __name__ == "__main__":
    main()
