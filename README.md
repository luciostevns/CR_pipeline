# Computational prediction of T-cell cross-reactivity

This project screens bacterial proteins for exact sequence matches to human autoimmune T-cell epitopes. It identifies candidates for molecular mimicry and puts each match in context using whole-protein sequence identity, predicted subcellular localization and relative solvent accessibility (RSA).

A shared peptide alone cannot establish that both peptides are presented by the same MHC molecule or recognized by the same T-cell receptor.

## Getting started

Use Python 3.12 and Git. The following setup was tested on Linux under WSL. Run it from the repository root in Bash using a fresh virtual environment. Choose a different directory name if `.venv` already contains an environment you want to keep.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt -e .
python -m pip check
```

The editable install keeps the shared package linked to this checkout so it can locate the configuration and data. Keep the checkout in place. Git access to Bitbucket is required for the pinned pycodamath source. For development, also run `python -m pip install -r requirements-dev.txt` to add pytest and Ruff.

Declare direct runtime dependencies in `pyproject.toml`. The UTF-8 `requirements.txt` records the tested runtime versions, including indirect dependencies. To intentionally refresh pins, create a separate empty Python 3.12 environment, install with `python -m pip install -e .`, run `python -m pip check`, then use `python -m pip freeze --exclude-editable > requirements.new.txt` before installing developer tools. Review the diff, test the proposed pins in a second clean environment and replace the old file only after validation.

### Python tests

From the repository root in an activated Python 3.12 virtual environment, install the development dependencies once and run the suite.

```bash
python -m pip install -r requirements-dev.txt -e .
python -m pytest -q
```

For a focused check, use `python -m pytest -q tests/test_utils.py`. Installation requires network access. The tests use temporary files, synthetic examples and mocked HTTP responses. They do not require research data or regenerate figures. GitHub Actions runs the suite on pushes and pull requests.

For an optional terminal coverage summary, run `python -m pytest --cov` from the repository root.

### Script names

The two-digit prefixes in `scripts/pipeline/` give the reading order. Steps 01 and 02 are independent. The core pipeline ends at step 05. In `scripts/analysis/python/`, the prediction and annotation workflow starts again at 01. Standalone analyses have unnumbered filenames.

### Project layout

All paths below are relative to the repository root. Python directory definitions live in [paths.py](src/crossreactivity/paths.py). The shared identifier helper `clean_id()` lives in [utils.py](src/crossreactivity/utils.py). Both Quarto reports use [setup.R](scripts/analysis/R/R/setup.R) to locate the repository from the working directory.

| Directory | Contents |
|---|---|
| `data/raw/` | Original exports by source |
| `data/external/` | Outputs from external tools |
| `data/intermediate/` | Working tables and FASTA exports. Historical batches stay under `predictions/legacy/` |
| `data/processed/` | Annotated analysis table |
| `results/figures/` | Main, supplementary and legacy plots |
| `results/tables/` and `results/reports/` | Analysis tables and diagnostics |
| `docs/` | [Project paper](docs/CR_proj_paper.pdf) |

Git excludes data, generated tables and reports. Keep a separate backup of these files.

### Input files

| Source | Project path | Selection |
| --- | --- | --- |
| [IEDB](https://www.iedb.org/) | `data/raw/iedb/tcell_table_export_1781203145.csv` | Export human T-cell assays for linear epitopes. Include assay ID, epitope name and positions, parent protein and IRI, modified residues, process type, disease and MHC restriction. |
| [UniProt Proteomes](https://www.uniprot.org/proteomes/) | `data/raw/uniprot/Uniprot_raw_refferenced_bacterial_proteomes.tsv` and `data/raw/uniprot/Uniprot_raw_unrefferenced_bacterial_proteomes.tsv` | Bacterial reference and non-reference proteomes with genome assembly IDs |
| [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/isolates/) | `data/raw/ncbi/isolates.tsv` | Isolate records with assembly accessions |

If an export has a different filename, rename it or update the path in the corresponding script (01 or 02). The isolate export determines which assemblies qualify. An assembly match establishes database membership and does not independently confirm human pathogenicity.

### Sequence thresholds

| Configuration key | Project setting | Applies to |
| --- | ---: | --- |
| `filtering.min_epitope_length` | 12 | Shortest retained IEDB epitope |
| `filtering.max_epitope_length` | 25 | Longest retained IEDB epitope |
| `matching.min_match_length` | 9 | Shortest exact shared segment |

All lengths are in amino acids. Check the configuration before running the pipeline.

## 1. Prepare the data and find exact matches

```bash
python scripts/pipeline/01_prepare_iedb_data.py
python scripts/pipeline/02_prepare_pathogen_references.py
python scripts/pipeline/03_download_proteomes.py
python scripts/pipeline/04_build_protein_metadata.py
python scripts/pipeline/05_find_exact_matches.py
```

**IEDB filtering.** The first script selects records labelled `Occurrence of autoimmune disease` and deduplicates them by protein ID, sequence and modified residues. It removes modified epitopes, applies the length limits and removes sequences fully contained in a longer epitope from the same protein. Each row in `data/intermediate/iedb/wrangled_IEDB.csv` retains a full epitope. Multiple assays can collapse into one record.

**Required offline metadata for step 02.** Restore the archived CSV in `data/external/uniprot/2026-12-23/` before running step 02. The folder is Git-ignored. The CSV is a copy of the previous `pathogenic_bacteria_proteome.csv`, archived on that date. Its original UniProt release and retrieval date are unknown. Sixteen strain fields are blank. Keep an independent backup of the folder.

Step 02 reads the saved names and strain fields by proteome ID. It stops before writing either output if the snapshot is missing, contains blank or duplicate IDs, or lacks a required ID. There is no network fallback. For a different snapshot, update `PROTEOME_SNAPSHOT` in `paths.py`.

**Bacterial proteins.** Step 02 joins the UniProt and NCBI exports by assembly accession and writes `data/intermediate/proteomes/pathogenic_bacteria_proteome.csv` and `data/intermediate/proteomes/proteome_ids.csv`. Step 03 downloads the selected proteomes from UniProt. Check `results/reports/proteome_download_report.csv` before processing `data/raw/uniprot/all_proteomes.fasta`.

Step 04 separates protein sequences from their occurrences. The search uses `data/intermediate/proteomes/protein_sequences.csv` once per protein ID. The pipeline then uses `data/intermediate/proteomes/protein_occurrences.csv` to recover the organisms and strains associated with each hit.

**Exact matching.** Step 05 generates every contiguous segment from the full epitope down to the minimum match length. An Aho–Corasick automaton indexes these segments so each bacterial sequence can be scanned for all of them in one pass.

Within an assay and protein pair, the script discards a shorter match only when the same longer match contains it in both proteins. For example, a 12-residue hit subsumes its internal 9-residue hits. A second copy of one of those 9-residue sequences elsewhere in the bacterial protein can still be retained.

### Reading the match table

`data/intermediate/matching/iedb_match_regions_long.csv` contains matched regions expanded to bacterial occurrences. Proteins without hits remain in the input tables. Choose the counting unit according to the question.

| Question | Count |
| --- | --- |
| How many distinct positional matches were found? | Unique `Match_ID` values within the run |
| How many protein pairs share a segment? | Distinct combinations of `IEDB_Protein_ID` and `Pathogen_Protein_ID` |
| How many different peptide sequences were shared? | Unique `Matched_seq` values |

A match ID groups the same sequence at the same coordinates in both proteins. Several rows can share an ID across assays or bacterial occurrences. Counting rows can therefore overestimate the number of distinct hits.

## 2. Add localization, accessibility and protein annotations

```bash
python scripts/analysis/python/01_export_prediction_fastas.py
```

**Optional local lookup.** Analysis steps 01 and 02 share `data/external/gram_status.csv`. Git ignores this dataset-specific file. Its headers are `Pathogen_Organism,Gram_status`. Use a unique name per row and either `positive` or `negative`. The table is incomplete and its contents have not been independently verified.

Missing entries trigger a warning. Affected rows retain blank pathogen localization. If the file is absent or nothing matches, analysis step 01 leaves any existing Gram-specific files untouched and analysis step 02 ignores them. Other inputs are still required. Use the same lookup for both steps. When using a partial file, only the current manifest identifies the included records.

Analysis step 01 retrieves full-length IEDB source proteins on every run and exports matched bacterial proteins in batches. Exclude any older batches listed in warnings. The script leaves these files in place. Check `results/reports/unresolved_iedb_protein_ids.csv` for retrieval failures. A header-only report means no unresolved IDs in the latest completed export. Keep the FASTA identifiers and `data/intermediate/predictions/pathogen_deeploc_prediction_manifest.csv` so predictions can be linked back to the correct proteins and Gram groups.

**Run the predictors externally before analysis step 02.** Use NetSurfP for residue-level RSA, DeepLoc for human protein localization and DeepLocPro for bacterial localization. The bacterial DeepLocPro files apply only to mapped entries. Save the prediction tables using these names, replacing each asterisk with a batch identifier.

| Input | Expected prediction files |
| --- | --- |
| `data/intermediate/predictions/matched_iedb_source_proteins.fasta` | `data/external/netsurfp/netsurfp_IEDB_prediction_*.csv` and `data/external/deeploc/deeploc_IEDB_prediction.csv` |
| Bacterial NetSurfP batches | `data/external/netsurfp/netsurfp_pathogen_prediction_*.csv` |
| Bacterial DeepLocPro batches | `data/external/deeploc/deeplocpro_prediction_*.csv` |

```bash
python scripts/analysis/python/02_add_prediction_metadata.py
python scripts/analysis/python/03_annotate_matched_proteins.py
```

Analysis step 02 adds predicted localization and summarizes RSA over matched regions in `data/intermediate/matching/iedb_match_regions_long_metadata.csv`. Review the prediction coverage diagnostics before interpreting missing values. Analysis step 03 uses an occurrence-level UniParc-to-UniProtKB lookup and writes `data/processed/iedb_match_regions_long_metadata_annotated.csv`.

## 3. Additional analyses

### Whole-protein similarity

After analysis step 01, run `python scripts/analysis/python/global_alignment.py`. This analysis can run independently of the external predictions. It globally aligns full-length protein pairs and calculates percent identity as 100 times the number of identical aligned residues divided by the alignment length, including gaps.

Use `results/tables/global_alignment_summary.csv` and `results/figures/main/Figure_4.png` to assess whether a local peptide match occurs within broadly similar proteins.

### Paper figures

The [manuscript report](scripts/analysis/R/analysis.qmd) assembles the seven figure sections in `scripts/analysis/R/sections/`. The [exploratory report](scripts/analysis/R/exploratory_analysis.qmd) runs independently. Both use the shared R scripts in `scripts/analysis/R/R/`.

Both reports require R, Quarto, `knitr`, `rmarkdown`, `tidyverse` and `httr2`. The manuscript also uses `patchwork`, `ggrepel` and `scales`.

Run either command from the repository root, or open the corresponding document in RStudio and select Render.

```bash
quarto render scripts/analysis/R/analysis.qmd
quarto render scripts/analysis/R/exploratory_analysis.qmd
```

The manuscript render replaces Figures 3, 5, 6, S1, S2, S3 and S7 under `results/figures/`. Only Figure S1 loads the protein sequence and occurrence tables. Both reports query the Human Protein Atlas for tissue specificity using `httr2`. Failed queries produce missing scores. Check the reported gaps before interpreting S7 or the exploratory tissue summaries.

The global alignment script saves Figure 4.

Run `python scripts/analysis/python/protein_localization.py` to generate Figures S4–S6 from the same protein counts. The script reads `data/external/background_predictions/background_predictions.csv` alongside the annotated table. Preserve that external file separately.

The previous README described analyses that no longer have scripts in this checkout. See the README at commit `37dae8d` for those historical notes.
