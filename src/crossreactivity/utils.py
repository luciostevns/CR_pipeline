import warnings
from collections.abc import Iterable

import pandas as pd

from .paths import EXTERNAL_DIR

MISSING_TEXT_VALUES = frozenset({"", "na", "nan", "none", "null"})


def require_columns(
    table: pd.DataFrame,
    required: Iterable[str],
    name: str,
    *,
    error_type: type[Exception] = ValueError,
) -> None:
    """Identify all missing fields in a named table, allowing extra columns."""
    missing = sorted(set(required).difference(table.columns))
    if missing:
        raise error_type(f"{name} is missing columns: {', '.join(missing)}")


def clean_id(value: object) -> str | pd.Series | None:
    """Strip and uppercase identifiers, preserving leading zeros in text.

    Missing values and blank, NA, NaN, None or NULL tokens (case-insensitive)
    become None for scalars and pd.NA in nullable string Series.
    """
    if isinstance(value, pd.Series):
        text = value.astype("string").str.strip()
        return text.mask(text.str.casefold().isin(MISSING_TEXT_VALUES)).str.upper()

    if pd.isna(value):
        return None
    text = str(value).strip()
    return None if text.casefold() in MISSING_TEXT_VALUES else text.upper()


def get_gram_status(organisms: pd.Series) -> pd.Series:
    """Map optional local annotations without guessing missing values."""
    path = EXTERNAL_DIR / "gram_status.csv"
    try:
        table = pd.read_csv(path, dtype="string", keep_default_na=False)
    except FileNotFoundError:
        warnings.warn(f"{path} missing. Skipping Gram-specific predictions.", stacklevel=2)
        return pd.Series(pd.NA, index=organisms.index, dtype="string")

    require_columns(table, {"Pathogen_Organism", "Gram_status"}, str(path))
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
