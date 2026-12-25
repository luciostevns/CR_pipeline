"""Summarize global protein alignments per IEDB source and generate Figure 4."""

import matplotlib.pyplot as plt
import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from matplotlib.colors import LogNorm
from tqdm import tqdm

from crossreactivity.paths import (
    MAIN_FIGURES_DIR,
    MATCHING_DIR,
    PREDICTIONS_DIR,
    PROTEOMES_DIR,
    TABLES_DIR,
)
from crossreactivity.utils import clean_id


def load_input_data() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Normalize identifiers and keep the first FASTA record for each IEDB ID."""
    matches = pd.read_csv(MATCHING_DIR / "iedb_match_regions_long.csv", dtype=str)
    pathogens = pd.read_csv(PROTEOMES_DIR / "protein_sequences.csv", dtype=str)
    fasta_path = PREDICTIONS_DIR / "matched_iedb_source_proteins.fasta"

    matches["IEDB_Protein_ID"] = clean_id(matches["IEDB_Protein_ID"])
    matches["Pathogen_Protein_ID"] = clean_id(matches["Pathogen_Protein_ID"])
    pathogens["Protein_ID"] = clean_id(pathogens["Protein_ID"])

    matches = matches.dropna(subset=["IEDB_Protein_ID", "Pathogen_Protein_ID"])

    iedb_sequences = pd.DataFrame(
        [
            {
                "IEDB_Protein_ID": clean_id(
                    record.id.split("|")[1] if "|" in record.id else record.id.split()[0]
                ),
                "IEDB_Sequence": str(record.seq),
            }
            for record in SeqIO.parse(fasta_path, "fasta")
        ]
    ).drop_duplicates("IEDB_Protein_ID")

    missing = set(matches["IEDB_Protein_ID"]) - set(iedb_sequences["IEDB_Protein_ID"])
    if missing:
        raise ValueError(f"Missing IEDB FASTA sequences: {sorted(missing)}")
    return matches, pathogens, iedb_sequences


def prepare_protein_pairs(
    matches: pd.DataFrame, pathogens: pd.DataFrame, iedb_sequences: pd.DataFrame
) -> pd.DataFrame:
    """Count distinct positional matches before joining sequences to unique ID pairs."""
    iedb_info = matches.groupby("IEDB_Protein_ID", as_index=False).agg(
        Epitope_Source=("Epitope_Source", "first"),
        N_matches=("Match_ID", "nunique"),
    )

    return (
        matches[["IEDB_Protein_ID", "Pathogen_Protein_ID"]]
        .drop_duplicates()
        .merge(iedb_info, on="IEDB_Protein_ID")
        .merge(
            pathogens[["Protein_ID", "Sequence"]],
            left_on="Pathogen_Protein_ID",
            right_on="Protein_ID",
        )
        .merge(iedb_sequences, on="IEDB_Protein_ID")
    )


def align_proteins(protein_pairs: pd.DataFrame) -> pd.DataFrame:
    """Use the first optimal alignment per pair. Identity includes gaps in the denominator."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1

    metrics = []
    rows = protein_pairs.itertuples(index=False)
    for row in tqdm(rows, total=len(protein_pairs), desc="Aligning proteins"):
        alignment = aligner.align(row.IEDB_Sequence, row.Sequence)[0]
        identity = alignment.counts().identities / alignment.length * 100
        metrics.append((identity, alignment.length))

    values = pd.DataFrame(
        metrics, index=protein_pairs.index, columns=["Percent_Identity", "Alignment_Length"]
    )
    return pd.concat([protein_pairs, values], axis=1)


def summarize_alignments(alignment_df: pd.DataFrame) -> pd.DataFrame:
    """Summarize pairs per source protein. Sample SD is undefined for a single pair.

    N_matches counts positional matches. N_protein_pairs counts distinct partner IDs.
    """
    return alignment_df.groupby("IEDB_Protein_ID", as_index=False).agg(
        Epitope_Source=("Epitope_Source", "first"),
        Mean_Identity=("Percent_Identity", "mean"),
        SD_Identity=("Percent_Identity", "std"),
        Mean_Alignment_Length=("Alignment_Length", "mean"),
        SD_Alignment_Length=("Alignment_Length", "std"),
        N_matches=("N_matches", "first"),
        N_protein_pairs=("Pathogen_Protein_ID", "nunique"),
    )


def plot_alignment_summary(summary_df: pd.DataFrame):
    """Plot mean identity versus length with sample SD bars and log-scaled match counts."""
    fig, ax = plt.subplots(figsize=(9, 7))

    points = ax.scatter(
        summary_df["Mean_Identity"],
        summary_df["Mean_Alignment_Length"],
        c=summary_df["N_matches"],
        norm=LogNorm(),
        cmap="viridis",
        s=60,
        alpha=0.75,
    )

    ax.errorbar(
        summary_df["Mean_Identity"],
        summary_df["Mean_Alignment_Length"],
        xerr=summary_df["SD_Identity"],
        yerr=summary_df["SD_Alignment_Length"],
        fmt="none",
        color="grey",
        alpha=0.3,
    )

    ax.axvline(30, color="red", linestyle="--", label="30% identity")

    ax.set_xlabel("Mean global percent identity (%)")
    ax.set_ylabel("Mean global alignment length")
    ax.legend()

    fig.colorbar(
        points,
        ax=ax,
        label="Number of associated matches (log10 scale)",
    )
    fig.tight_layout()
    return fig


def main() -> None:
    """Write the summary table and Figure 4, then display the figure."""
    pairs = prepare_protein_pairs(*load_input_data())
    summary = summarize_alignments(align_proteins(pairs))
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    summary.to_csv(TABLES_DIR / "global_alignment_summary.csv", index=False)

    fig = plot_alignment_summary(summary)
    MAIN_FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(MAIN_FIGURES_DIR / "Figure_4.png", dpi=600)
    plt.show()


if __name__ == "__main__":
    main()
