# CR_pipeline cleanup map

This snapshot uses the working tree, including uncommitted changes. It treats [analyse_2_0.qmd](scripts/analysis/R/analyse_2_0.qmd) as the main report because it collects 11 figure exports. The lines below trace file references, not execution history. Existing outputs may be older than the code. A standalone result may still be used in a manuscript or another project.

## Decide which results you still use

Check a box if you want to keep reproducing that result. These four scripts have no downstream reader in the current Python or Quarto code. None feeds the 11 report exports.

- [ ] [Global alignment](scripts/analysis/python/7_global_allignment.py) uses the match table, sequence table and matched FASTA. It writes global_alignment_summary.csv and targets global_alignment_summary_plot.png in the R figures folder. The plot exists only under data/proccesed in this snapshot.
- [ ] [Protein coverage](scripts/analysis/python/8_iedb_protein_coverage.py) uses annotated matches, wrangled IEDB and matched FASTA. Look for iedb_protein_coverage.csv, iedb_protein_coverage_long.csv and iedb_protein_coverage.png under data/proccesed. The report's fractions of matched epitopes are computed separately.
- [ ] [Localization background](scripts/analysis/python/bacterial_protein_location_background.py) writes background_localization.png, matched_localization.png and localization_enrichment.png. Figure 5 is computed separately in R.
- [ ] [Compositional analysis](scripts/analysis/python/compositional_analysis.py) writes CLR_plot.png. Both this script and its plot are untracked by Git.

The last two analyses share annotated matches and data/intermediate/background_prediction/background_predictions.csv. No current script was found that writes that CSV. Preserve it if keeping either analysis.

## How the report connects to Python

Arrows represent data dependencies. Dotted arrows indicate an external prediction handoff. The numbers refer to filenames in the tables below.

~~~mermaid
flowchart LR
  A["1 IEDB"] --> M["4 Matches"]
  B["1 Pathogen references"] --> C["2 FASTA"]
  B --> D["3 Protein tables"]
  C --> D
  D --> M
  M --> E["5 Matched export"]
  D --> E
  E --> F["6 Matched metadata"]
  E -.-> P["Matched predictions"] -.-> F
  M --> F
  A --> F
  D --> F
  F --> G["7 Annotations"]
  G --> R["Quarto report"]
  D --> R
  E -->|FASTA check| R
  A --> H["5b All IEDB export"]
  H -.-> Q["All IEDB predictions"] -.-> I["6b All IEDB metadata"]
  A --> I
  I --> R
~~~

### Five scripts in [scripts/pipeline](scripts/pipeline)

| Script | Main files produced |
|---|---|
| 1_iedb_wrangling.py | wrangled_IEDB.csv |
| 1_pathogen_ref_wrangling.py | proteome_ids.csv and pathogenic_bacteria_proteome.csv |
| 2_pathogen_fasta_retrivial.py | all_proteomes.fasta and a download report |
| 3_build_protein_metadata.py | **protein_sequences.csv** and **protein_occurrences.csv** |
| 4_perfect_match.py | iedb_match_regions_long.csv |

### Five report-related scripts in [scripts/analysis/python](scripts/analysis/python)

Bold filenames across both tables are the five local files read directly at [report startup](scripts/analysis/R/analyse_2_0.qmd#L30). All five exist locally. The report can read existing outputs independently of the Python scripts. Retain upstream code if you need to rebuild them.

| Script | Role |
|---|---|
| 5_export_prediction_fastas.py | Writes **matched_iedb_source_proteins.fasta**, prediction batches and the pathogen manifest read by step 6 |
| 6_add_prediction_metadata.py | Writes iedb_match_regions_long_metadata.csv |
| 7_retrieve_matched_protein_annotations.py | Writes **iedb_match_regions_long_metadata_annotated.csv** |
| 5b_export_all_iedb_fastas.py | Prepares all-IEDB prediction batches and can reuse the matched FASTA |
| 6b_add_all_iedb_prediction_metadata.py | Writes **iedb_data_with_metadata.csv** and iedb_prediction_coverage.csv |

Steps 6 and 6b read separate prediction files under data/raw/deeploc and data/raw/netsurfp. The export scripts alone do not produce those results. The two scripts numbered 7 serve independent purposes.

## Report checklist

Links go to the analysis sections. The [save block](scripts/analysis/R/analyse_2_0.qmd#L1352) writes to [figures](scripts/analysis/R/figures). All 11 PNGs are present. Review the corresponding save call and any later references before removing a section.

- [ ] [Figure 3](scripts/analysis/R/analyse_2_0.qmd#L168) — matches by source protein and disease
- [ ] [Figure 5](scripts/analysis/R/analyse_2_0.qmd#L254) — subcellular location and relative solvent accessibility (RSA)
- [ ] [Figure 6](scripts/analysis/R/analyse_2_0.qmd#L406) — source protein by species heatmap
- [ ] [Figure S1](scripts/analysis/R/analyse_2_0.qmd#L485) — amino acid totals by species
- [ ] [Figure S2](scripts/analysis/R/analyse_2_0.qmd#L577) — epitopes per source protein
- [ ] [Figure s3](scripts/analysis/R/analyse_2_0.qmd#L758) — epitope length and match count, saved with lowercase s
- [ ] [Figure S4](scripts/analysis/R/analyse_2_0.qmd#L663) — tissue specificity, including an external lookup
- [ ] [fig_epitope_match_source](scripts/analysis/R/analyse_2_0.qmd#L826) — matched fraction by source
- [ ] [fig_epitope_match_disease](scripts/analysis/R/analyse_2_0.qmd#L959) — matched fraction by disease
- [ ] [fig_rsa_matched_unmatched](scripts/analysis/R/analyse_2_0.qmd#L1096) — RSA by match status
- [ ] [fig_epitope_match_location](scripts/analysis/R/analyse_2_0.qmd#L1214) — matched fraction by location
- [ ] [Exploratory section called “looking”](scripts/analysis/R/analyse_2_0.qmd#L1440) — species diversity, cytoplasmic percentages and tissue specificity comparisons. Uses earlier objects including fig3_data and hpa_results. No separate figure export found.

## Other cleanup leads

- Figure_4.png exists without a current save call. R objects fig1, fig3 and fig4 now export as Figures 3, 5 and 6 respectively. Check the image before archiving.
- In data/proccesed, no current writer was found for local_alignment_*, global_alignment_analysis.csv, global_alignment_protein_lengths.csv, global_alignment_quartile_boxes.png or missing_iedb_ids_for_alignment.csv.
- scripts/analysis/python/test.py is already deleted in the working tree. The committed version explored NetMHCIIpan results and annotated matches. No current script imports it.
- The [FASTA length table](scripts/analysis/R/analyse_2_0.qmd#L80) only checks for conflicting lengths. Removing that check would change validation even though the figures do not use the lengths.
- [src/crossreactivity](src/crossreactivity) contains shared code. All 14 Python scripts import io.py. The two export scripts use fasta.py and uniprot.py. The pathogen reference script also uses uniprot.py. Steps 5 and 6 use reference_data.py. IEDB wrangling and step 4 use config.py with [config.yaml](config/config.yaml). __init__.py marks the package.
- Keep the existing spelling data/proccesed while reviewing dependencies. Python and R both reference it. The [README](README.md) run list ends at step 4 and uses different capitalization for its filename.
