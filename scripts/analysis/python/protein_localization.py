"""Compare protein-level localization and save the two distribution figures."""

import matplotlib.pyplot as plt
import pandas as pd

from crossreactivity.paths import (
    BACKGROUND_DIR,
    PROCESSED_DIR,
    SUPPLEMENTARY_FIGURES_DIR,
)
from crossreactivity.utils import clean_id

# ---------------------- Configuration ---------------------- #

LOCATIONS = [
    "Cell wall & surface",
    "Extracellular",
    "Cytoplasmic",
    "Cytoplasmic Membrane",
    "Outer Membrane",
    "Periplasmic",
]

FIGURE_DIR = SUPPLEMENTARY_FIGURES_DIR


# ---------------------- Helper functions ---------------------- #


def unique_locations(df, name):
    df = df.dropna(subset=["Protein_ID", "Localization"]).copy()
    df["Localization"] = df["Localization"].str.strip()

    unexpected = set(df["Localization"]) - set(LOCATIONS)

    if unexpected:
        raise ValueError(f"Unexpected locations in {name}: {unexpected}")

    # Exclude proteins with conflicting localization predictions.
    conflicts = df.groupby("Protein_ID")["Localization"].nunique().gt(1)
    excluded = conflicts[conflicts].index

    print(f"{name}: excluded {len(excluded):,} proteins with conflicting locations")

    return df.loc[~df["Protein_ID"].isin(excluded)].drop_duplicates("Protein_ID")


# ---------------------- Main analysis ---------------------- #


def main():
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)

    # Load data
    matched = pd.read_csv(
        PROCESSED_DIR / "iedb_match_regions_long_metadata_annotated.csv",
        dtype=str,
    )

    background = pd.read_csv(
        BACKGROUND_DIR / "background_predictions.csv",
        dtype=str,
    )

    # Standardize column names and data types
    matched = matched.rename(
        columns={
            "Pathogen_Protein_ID": "Protein_ID",
            "Pathogen_Protein_Length": "Length",
            "pathogen_prot_location": "Localization",
        }
    )

    for df in (matched, background):
        df["Protein_ID"] = df["Protein_ID"].map(clean_id)
        df["Length"] = pd.to_numeric(df["Length"], errors="raise")

    # Exclude every matched ID, including those without usable predictions.
    overlap = background["Protein_ID"].isin(matched["Protein_ID"].dropna())

    print(
        f"Matched proteins removed from background: "
        f"{background.loc[overlap, 'Protein_ID'].nunique():,}"
    )

    background = background.loc[~overlap].copy()

    # Assign background localization based on the highest probability
    probabilities = background[LOCATIONS].apply(pd.to_numeric)

    if probabilities.isna().any().any():
        raise ValueError("Missing background probabilities")

    background["Localization"] = probabilities.idxmax(axis=1)

    # Filter proteins by length and retain unique localizations
    groups = []

    for name, df in (("Matched", matched), ("Background", background)):
        eligible = df.loc[df["Length"].between(20, 6000)]

        missing = eligible.loc[eligible["Localization"].isna(), "Protein_ID"].nunique()

        print(f"{name}: {missing:,} proteins have rows without a location")

        groups.append(unique_locations(eligible, name))

    matched, background = groups

    # Verify final protein counts
    n_matched, n_background = len(matched), len(background)

    if not n_matched or not n_background:
        raise ValueError("Both groups need eligible proteins")

    print(f"Analyzed unique proteins: matched={n_matched:,}, background={n_background:,}")

    # ---------------------- Figures S4 and S5 ---------------------- #

    for figure_name, df in (("Figure_S4", matched), ("Figure_S5", background)):
        counts = df["Localization"].value_counts().reindex(LOCATIONS, fill_value=0)
        percentages = counts / len(df) * 100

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

        fig.savefig(
            FIGURE_DIR / f"{figure_name}.png",
            dpi=600,
        )

    plt.show()


if __name__ == "__main__":
    main()
