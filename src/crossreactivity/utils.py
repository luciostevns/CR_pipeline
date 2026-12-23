import warnings

import pandas as pd

from .paths import EXTERNAL_DIR


def clean_id(x: str) -> str | None:
    if pd.isna(x):
        return None
    x = str(x).strip()
    if not x or x.lower() == "nan":
        return None
    return x.upper()


def get_gram_status(organisms: pd.Series) -> pd.Series:
    """Map optional local annotations without guessing missing values."""
    path = EXTERNAL_DIR / "gram_status.csv"
    try:
        table = pd.read_csv(path, dtype="string", keep_default_na=False)
    except FileNotFoundError:
        warnings.warn(f"{path} missing. Skipping Gram-specific predictions.", stacklevel=2)
        return pd.Series(pd.NA, index=organisms.index, dtype="string")

    required = {"Pathogen_Organism", "Gram_status"}
    if not required.issubset(table.columns):
        raise ValueError(f"{path} must contain Pathogen_Organism and Gram_status.")
    names = table["Pathogen_Organism"].str.strip()
    values = table["Gram_status"].str.strip().str.lower()
    if names.eq("").any() or names.duplicated().any():
        raise ValueError(f"{path} requires unique, nonempty organism names.")
    if not values.isin(["positive", "negative"]).all():
        raise ValueError(f"{path} requires positive or negative Gram_status values.")

    status = organisms.astype("string").str.strip().map(dict(zip(names, values))).astype("string")
    missing = status.isna().sum()
    if missing:
        warnings.warn(
            f"{missing} rows without Gram status. Skipping their Gram-specific predictions.",
            stacklevel=2,
        )
    return status
