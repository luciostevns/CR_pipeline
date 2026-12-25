# Data sources and provenance

Paths are relative to the repository root. Git excludes `data/`. Keep the original exports and prediction files with the project archive. Reference numbers below refer to the [project paper](CR_proj_paper.pdf).

## Database exports

The project uses **11 June 2026** as the assumed snapshot date for the IEDB, UniProt and NCBI exports. The paper reports March 2026 in the methods (pp. 3–4) and cites 11 June 2026 as the access date for all three databases (p. 16). The timestamp in the IEDB filename also corresponds to 11 June when interpreted as Unix time. Exact retrieval dates and database release identifiers remain unconfirmed.

| Source | Local files | Contents |
| --- | --- | --- |
| [IEDB](https://www.iedb.org/) [15] | `data/raw/iedb/tcell_table_export_1781203145.csv` | Human T-cell assays for linear epitopes |
| [UniProt Proteomes](https://www.uniprot.org/proteomes/) [16] | `data/raw/uniprot/Uniprot_raw_refferenced_bacterial_proteomes.tsv` and `data/raw/uniprot/Uniprot_raw_unrefferenced_bacterial_proteomes.tsv` | Reference and non-reference bacterial proteomes, including 28,604 with assembly IDs |
| [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/isolates/) [17] | `data/raw/ncbi/isolates.tsv` | 1,216,084 isolates, including 1,018,594 with assembly IDs |

Step 02 also uses `data/external/uniprot/2026-12-23/pathogenic_bacteria_proteome.csv`. The folder date records when the metadata was archived. Its original retrieval date and release are unknown.

The pipeline requires this local snapshot and has no network fallback. The assembly join establishes membership in the NCBI export. It does not independently confirm human pathogenicity.

## External predictions

The project author dates the prediction runs to approximately 11 June 2026. The versions below come from the paper (pp. 5–6). The CSV headers do not record the software versions or run dates. Paths in this table are relative to `data/external/`.

| Tool | Purpose | Output files |
| --- | --- | --- |
| DeepLoc 2.1 [21] | Human source protein localization | `deeploc/deeploc_IEDB_prediction.csv` |
| DeepLocPro 1.0 [22] | Matched bacterial protein localization | `deeploc/deeplocpro_prediction_*.csv` |
| [DeepLocPro](https://ku.biolib.com/DeepLocPro) [22] | Background bacterial protein localization, run locally by the project author | `background_predictions/background_predictions.csv` |
| NetSurfP 3.0 [23] | Residue-level relative solvent accessibility | `netsurfp/netsurfp_IEDB_prediction_*.csv` and `netsurfp/netsurfp_pathogen_prediction_*.csv` |

The prediction files correspond to FASTA batches in `data/intermediate/predictions/`. The asterisk denotes a batch identifier. Only the current export batches apply. The FASTA identifiers and `pathogen_deeploc_prediction_manifest.csv` link bacterial localization predictions to proteins and Gram groups.

Figures S4–S6 also require the background prediction table. The paper describes a random background sample. The saved table contains 12,018 unique protein IDs. The [localization analysis](../scripts/analysis/python/protein_localization.py) excludes nine IDs shared with the matched set, leaving 12,009 background proteins. The original sampling code and random seed are undocumented.

## Gram-status lookup

The optional lookup uses the columns `Pathogen_Organism` and `Gram_status`, with one row per organism and values of `positive` or `negative`. Both prediction steps use the same lookup. The project author used ChatGPT to assign Gram status in `data/external/gram_status.csv`. The table is incomplete. No supporting references were recorded, and the assignments have not been independently verified. These assignments affect the Gram groups used for bacterial localization predictions. Missing assignments leave the corresponding localization values blank.

## Live data retrieval

The assumed snapshot date applies only to the original database exports. The pipeline retrieves protein sequences and annotations from UniProt services during reruns. Step 03 writes the combined bacterial sequences to `data/raw/uniprot/all_proteomes.fasta`.

Both Quarto reports query the [Human Protein Atlas](https://www.proteinatlas.org/) [24–25] for RNA tissue-specificity scores at render time. The paper cites access on 11 August 2026. No historical response snapshot is available, so scores and coverage may change.
