from pathlib import Path
import pandas as pd

# Project paths
PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "results"
RAW_DIR = DATA_DIR / "raw"
EXTERNAL_DIR = DATA_DIR / "external"
INTERMEDIATE_DIR = DATA_DIR / "intermediate"
PROCESSED_DIR = DATA_DIR / "processed"
IEDB_RAW_DIR = RAW_DIR / "iedb"
UNIPROT_RAW_DIR = RAW_DIR / "uniprot"
NCBI_RAW_DIR = RAW_DIR / "ncbi"
DEEPLOC_DIR = EXTERNAL_DIR / "deeploc"
NETSURFP_DIR = EXTERNAL_DIR / "netsurfp"
BACKGROUND_DIR = EXTERNAL_DIR / "background_predictions"
IEDB_DIR = INTERMEDIATE_DIR / "iedb"
PROTEOMES_DIR = INTERMEDIATE_DIR / "proteomes"
MATCHING_DIR = INTERMEDIATE_DIR / "matching"
PREDICTIONS_DIR = INTERMEDIATE_DIR / "predictions"
REPORTS_DIR = RESULTS_DIR / "reports"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
MAIN_FIGURES_DIR = FIGURES_DIR / "main"
SUPPLEMENTARY_FIGURES_DIR = FIGURES_DIR / "supplementary"


def save_csv(df, path, **kwargs):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, **kwargs)

def clean_id(x: str) -> str | None:
    if pd.isna(x):
        return None
    x = str(x).strip()
    if not x or x.lower() == "nan":
        return None
    return x.upper()