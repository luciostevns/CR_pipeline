"""Compare matched and background protein localizations in Figures S4–S6."""

import matplotlib.pyplot as plt
import pandas as pd
import pycodamath  # noqa: F401 — Registers the DataFrame .coda accessor.

from crossreactivity.paths import (
    BACKGROUND_DIR,
    PROCESSED_DIR,
    SUPPLEMENTARY_FIGURES_DIR,
)
from crossreactivity.utils import clean_id

LOCATIONS = [
    "Cell wall & surface",
    "Extracellular",
    "Cytoplasmic",
    "Cytoplasmic Membrane",
    "Outer Membrane",
    "Periplasmic",
]


def location_counts(df: pd.DataFrame, name: str) -> pd.Series:
    """Count each eligible protein once, excluding conflicting localization labels."""
    df = df.loc[df["Length"].between(20, 6000)]
    missing = df.loc[df["Localization"].isna(), "Protein_ID"].nunique()
    print(f"{name}: {missing:,} proteins have rows without a location")
    df = df.dropna(subset=["Protein_ID", "Localization"]).copy()
    df["Localization"] = df["Localization"].str.strip()
    if not set(df["Localization"]).issubset(LOCATIONS):
        raise ValueError(f"Unexpected localization labels in {name}")
    conflicts = df.groupby("Protein_ID")["Localization"].nunique().gt(1)
    df = df.loc[~df["Protein_ID"].isin(conflicts[conflicts].index)]
    df = df.drop_duplicates("Protein_ID")
    print(f"{name}: {len(df):,} unique proteins; {conflicts.sum():,} conflicting proteins excluded")
    if df.empty:
        raise ValueError(f"No eligible proteins in {name}")
    return df["Localization"].value_counts().reindex(LOCATIONS, fill_value=0)


def load_counts() -> pd.DataFrame:
    """Prepare a single group-by-location count table for all three figures."""
    matched = pd.read_csv(
        PROCESSED_DIR / "iedb_match_regions_long_metadata_annotated.csv",
        dtype=str,
    ).rename(
        columns={
            "Pathogen_Protein_ID": "Protein_ID",
            "Pathogen_Protein_Length": "Length",
            "pathogen_prot_location": "Localization",
        }
    )
    background = pd.read_csv(
        BACKGROUND_DIR / "background_predictions.csv",
        dtype=str,
    )
    for df in (matched, background):
        df["Protein_ID"] = clean_id(df["Protein_ID"])
        df["Length"] = pd.to_numeric(df["Length"])
    # Exclude all known matched IDs before applying length or localization filters.
    overlap = background["Protein_ID"].isin(matched["Protein_ID"].dropna())
    print(
        f"Matched proteins removed from background: {background.loc[overlap, 'Protein_ID'].nunique():,}"
    )
    background = background.loc[~overlap & background["Protein_ID"].notna()].copy()
    probabilities = background[LOCATIONS].apply(pd.to_numeric)
    if probabilities.isna().any().any():
        raise ValueError("Missing background probabilities")
    background["Localization"] = probabilities.idxmax(axis=1)

    return pd.DataFrame(
        {
            "Background": location_counts(background, "Background"),
            "Matched": location_counts(matched, "Matched"),
        }
    ).T


def plot_distribution(percentages: pd.Series):
    """Plot one group's percentage distribution for S4 or S5."""
    fig, ax = plt.subplots(figsize=(9, 4))

    bars = ax.bar(LOCATIONS, percentages, color="#3978a8")

    ax.bar_label(
        bars,
        labels=[f"{p:.1f}%" for p in percentages],
        padding=3,
    )

    ax.set_ylabel("Unique proteins (%)")
    ax.set_ylim(0, max(5, percentages.max() * 1.15))

    plt.xticks(rotation=25, ha="right")

    fig.tight_layout()

    return fig


def plot_composition(counts: pd.DataFrame, percentages: pd.DataFrame):
    """Compare percentages and centered log-ratio coordinates in S6."""
    # Rows are groups; columns are the six compositional parts.
    # Pass counts so the package's zero handling uses the actual sample sizes.
    clr = counts.coda.clr()
    clr = pd.DataFrame(clr, index=counts.index, columns=counts.columns)
    print("\nCLR coordinates:")
    print(clr.round(3).to_string())

    colors = plt.get_cmap("tab10").colors[: len(LOCATIONS)]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    percentages.plot.bar(stacked=True, color=colors, ax=axes[0], legend=False)
    axes[0].set(ylabel="%", xlabel="", ylim=(0, 100))
    axes[0].tick_params(axis="x", rotation=0)
    for location, color in zip(LOCATIONS, colors):
        axes[1].plot([0, 1], clr[location], marker="o", color=color, label=location)
    axes[1].set_xticks([0, 1], counts.index)
    axes[1].set_xlim(-0.15, 1.15)
    axes[1].set_ylabel("CLR")
    axes[1].axhline(0, color="gray", linestyle="--", linewidth=1)
    axes[1].legend(loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False)
    fig.tight_layout()
    return fig


def main() -> None:
    counts = load_counts()
    percentages = counts.div(counts.sum(axis=1), axis=0) * 100
    SUPPLEMENTARY_FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    for group, filename in [("Matched", "Figure_S4.png"), ("Background", "Figure_S5.png")]:
        fig = plot_distribution(percentages.loc[group])
        fig.savefig(SUPPLEMENTARY_FIGURES_DIR / filename, dpi=600)

    fig = plot_composition(counts, percentages)
    fig.savefig(SUPPLEMENTARY_FIGURES_DIR / "Figure_S6.png", dpi=600)
    plt.show()


if __name__ == "__main__":
    main()
