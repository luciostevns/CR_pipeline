# Computational prediction of T-cell cross-reactivity

This project compares human autoimmune T-cell epitopes with bacterial proteins to identify candidates for molecular mimicry. It examines shared peptide sequences alongside whole-protein similarity, predicted cellular localization and solvent accessibility. Sequence similarity alone cannot establish T-cell cross-reactivity.

[Paper](docs/CR_proj_paper.pdf) · [Data sources](docs/data_sources.md) · [Data dictionary](docs/data_dictionary.md)

## Setup

The Python workflow requires Python 3.12, Git and access to Bitbucket for `pycodamath`. Run commands from the repository root in Bash.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt -e .
```

The repository excludes research data. The [input inventory](docs/data_sources.md) lists the required exports, archived UniProt metadata and external prediction files. The [configuration](config/config.yaml) defines the sequence length thresholds.

## Analysis

1. Run scripts 01–05 in [scripts/pipeline](scripts/pipeline/) in numerical order to prepare the datasets and identify exact matches.
2. Run [analysis step 01](scripts/analysis/python/01_export_prediction_fastas.py) to export FASTA files. The workflow uses external predictions from NetSurfP, DeepLoc and DeepLocPro.
3. Run [step 02](scripts/analysis/python/02_add_prediction_metadata.py) and [step 03](scripts/analysis/python/03_annotate_matched_proteins.py) to produce the [annotated match table](docs/data_dictionary.md) in `data/processed/`.

## Figures and reports

| Figures | Source |
| --- | --- |
| 3, 5, 6, S1–S3, S7 | [Manuscript report](scripts/analysis/R/analysis.qmd) |
| 4 | [Whole-protein alignment](scripts/analysis/python/global_alignment.py) |
| S4–S6 | [Protein localization](scripts/analysis/python/protein_localization.py) |

Figure exports replace the corresponding PNGs in [results/figures](results/figures/). Both Quarto reports query the Human Protein Atlas at render time.

```bash
quarto render scripts/analysis/R/analysis.qmd
quarto render scripts/analysis/R/exploratory_analysis.qmd
```

The reports were tested with R 4.5.3 and Quarto 1.8.25 on Windows. They use `tidyverse`, `httr2`, `knitr` and `rmarkdown`. The manuscript also uses `patchwork`, `ggrepel` and `scales`.

## Tests

The Python tests run offline with synthetic data.

```bash
python -m pip install -r requirements-dev.txt
python -m pytest -q
```
