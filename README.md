# Computational prediction of T-cell cross-reactivity

This project screens bacterial proteins for exact sequence matches to human autoimmune T-cell epitopes. It identifies candidates for molecular mimicry and puts each match in context using whole-protein sequence identity, predicted subcellular localization and relative solvent accessibility (RSA).

A shared peptide alone cannot establish that both peptides are presented by the same MHC molecule or recognized by the same T-cell receptor.

## Getting started

Run the commands from the directory containing the numbered scripts. Use a Python environment where the project's `crossreactivity` package and its configuration are available. If the repository includes a requirements file, install the dependencies with `python -m pip install -r requirements.txt`.

The scripts resolve paths through `crossreactivity.io.DATA_DIR`. The paths below are relative to that directory. Keep the spelling `proccesed/` used in the code.

### Input files

| Source | File under `raw/` | Selection |
| --- | --- | --- |
| [IEDB](https://www.iedb.org/) | `tcell_table_export_1781203145.csv` | Export human T-cell assays for linear epitopes. Include assay ID, epitope name and positions, parent protein and IRI, modified residues, process type, disease and MHC restriction. |
| [UniProt Proteomes](https://www.uniprot.org/proteomes/) | `Uniprot_raw_refferenced_bacterial_proteomes.tsv` and `Uniprot_raw_unrefferenced_bacterial_proteomes.tsv` | Bacterial reference and non-reference proteomes with genome assembly IDs |
| [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/isolates/) | `isolates.tsv` | Isolate records with assembly accessions |

If an export has a different filename, rename it or update the path in the corresponding step 1 script. The isolate export determines which assemblies qualify. An assembly match establishes database membership and does not independently confirm human pathogenicity.

### Sequence thresholds

| Configuration key | Project setting | Applies to |
| --- | ---: | --- |
| `filtering.min_epitope_length` | 12 | Shortest retained IEDB epitope |
| `filtering.max_epitope_length` | 25 | Longest retained IEDB epitope |
| `matching.min_match_length` | 9 | Shortest exact shared segment |

All lengths are in amino acids. Check the configuration before running the pipeline.

## 1. Prepare the data and find exact matches

```bash
python 1_iedb_wrangling.py
python 1_pathogen_ref_wrangling.py
python 2_pathogen_fasta_retrivial.py
python 3_build_protein_metadata.py
python 4_perfect_match.py
```

**IEDB filtering.** The first script selects records labelled `Occurrence of autoimmune disease` and deduplicates them by protein ID, sequence and modified residues. It removes modified epitopes, applies the length limits and removes sequences fully contained in a longer epitope from the same protein. Each row in `intermediate/wrangled_IEDB.csv` retains a full epitope. Multiple assays can collapse into one record.

**Bacterial proteins.** The second step 1 script joins the UniProt and NCBI exports by assembly accession and writes `intermediate/pathogenic_bacteria_proteome.csv` and `intermediate/proteome_ids.csv`. Step 2 downloads the selected proteomes from UniProt. Check `raw/proteome_download_report.csv` before processing `raw/all_proteomes.fasta`.

Step 3 separates protein sequences from their occurrences. The search uses `intermediate/protein_sequences.csv` once per protein ID. The pipeline then uses `intermediate/protein_occurrences.csv` to recover the organisms and strains associated with each hit.

**Exact matching.** Step 4 generates every contiguous segment from the full epitope down to the minimum match length. An Aho–Corasick automaton indexes these segments so each bacterial sequence can be scanned for all of them in one pass.

Within an assay and protein pair, the script discards a shorter match only when the same longer match contains it in both proteins. For example, a 12-residue hit subsumes its internal 9-residue hits. A second copy of one of those 9-residue sequences elsewhere in the bacterial protein can still be retained.

### Reading the match table

`proccesed/iedb_match_regions_long.csv` contains matched regions expanded to bacterial occurrences. Proteins without hits remain in the input tables. Choose the counting unit according to the question.

| Question | Count |
| --- | --- |
| How many distinct positional matches were found? | Unique `Match_ID` values within the run |
| How many protein pairs share a segment? | Distinct combinations of `IEDB_Protein_ID` and `Pathogen_Protein_ID` |
| How many different peptide sequences were shared? | Unique `Matched_seq` values |

A match ID groups the same sequence at the same coordinates in both proteins. Several rows can share an ID across assays or bacterial occurrences. Counting rows can therefore overestimate the number of distinct hits.

## 2. Add localization, accessibility and protein annotations

```bash
python 5_export_prediction_fastas.py
```

Step 5 retrieves full-length IEDB source proteins and exports matched bacterial proteins in batches. Check `intermediate/unresolved_iedb_protein_ids.csv` for retrieval failures. Keep the FASTA identifiers and `intermediate/pathogen_deeploc_prediction_manifest.csv` so predictions can be linked back to the correct proteins and Gram groups.

**Run the predictors externally before step 6.** Use NetSurfP for residue-level RSA, DeepLoc for human protein localization and DeepLocPro for bacterial localization. Submit Gram-positive and Gram-negative bacterial batches separately. Save the prediction tables using these names, replacing each asterisk with a batch identifier.

| Input | Expected prediction files |
| --- | --- |
| `intermediate/matched_iedb_source_proteins.fasta` | `raw/netsurfp/netsurfp_IEDB_prediction_*.csv` and `raw/deeploc/deeploc_IEDB_prediction.csv` |
| Bacterial NetSurfP batches | `raw/netsurfp/netsurfp_pathogen_prediction_*.csv` |
| Bacterial DeepLocPro batches | `raw/deeploc/deeplocpro_prediction_*.csv` |

```bash
python 6_add_prediction_metadata.py
python 7_retrieve_matched_protein_annotations.py
```

Step 6 adds predicted localization and summarizes RSA over matched regions in `proccesed/iedb_match_regions_long_metadata.csv`. Review the prediction coverage diagnostics before interpreting missing values. The annotation script uses an occurrence-level UniParc-to-UniProtKB lookup and writes `proccesed/iedb_match_regions_long_metadata_annotated.csv`.

## 3. Additional analyses

### Whole-protein similarity

After step 5, run `python 7_global_allignment.py`. This analysis can run independently of the external predictions. It globally aligns full-length protein pairs and calculates percent identity as 100 times the number of identical aligned residues divided by the alignment length, including gaps.

Use `proccesed/global_alignment_summary.csv` and `proccesed/global_alignment_summary_plot.png` to assess whether a local peptide match occurs within broadly similar proteins.

### Coverage of human source proteins

After annotation, run `python 8_iedb_protein_coverage.py --plot`. The script merges overlapping intervals to avoid counting residues twice. For each protein, source and disease group, it divides the protein into three categories.

- **Matched** residues fall within a retained bacterial match.
- **Studied but unmatched** residues fall within a retained IEDB epitope outside the matches.
- **Outside the studied regions** means no retained epitope covers those residues in this dataset. Other studies may have examined them.

Results are saved under `proccesed/` as `iedb_protein_coverage.csv`, `iedb_protein_coverage_long.csv` and, with `--plot`, `iedb_protein_coverage.png`.

### Predictions for all retained IEDB epitopes

To include epitopes without bacterial matches, run `python 5b_export_all_iedb_fastas.py` after IEDB filtering. Submit the exported full-length proteins to DeepLoc and NetSurfP. Save the combined results as `raw/deeploc/all_iedb_protein_deeploc_predictions.csv` and `raw/netsurfp/all_iedb_protein_netsurfp_predictions.csv`.

Run `python 6b_add_all_iedb_prediction_metadata.py` to produce `proccesed/iedb_data_with_metadata.csv` and `proccesed/iedb_prediction_coverage.csv`.

### Bacterial localization background

`export_background_prediction_fastas.py` exports a bacterial background sample and a prediction manifest. The comparison and plotting scripts expect a prepared `intermediate/background_prediction/background_predictions.csv`. Use `plot_background_localization.py` to inspect the background, `compare_background_localization.py` to compare it with annotated hits and `plot_localization_clr.py` to visualize centered log-ratios.
