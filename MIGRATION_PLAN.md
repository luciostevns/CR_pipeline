# Repository migration plan

Rescanned at `37dae8d`. All 58 source checksums match the manifest. Migration completed. The manifest records the original paths and verified destinations. The 58 entries cover 42 files under data, 15 figures under scripts and one paper. Preserve current filenames, logic, script order and configuration. Exclude `maybe_redundant_files/` entirely.

## Layout decisions

- Keep the active matched IEDB FASTA directly under intermediate. The duplicate with reordered records was archived. Preserve the eight nested pathogen FASTAs separately from future exports.
- Classify existing PNGs by filename. Figure_X goes to main (3–6), Figure_SX to supplementary (S1–S7), and all five descriptive plots to legacy, including the old global alignment plot under data. Keep future exploratory outputs separate to protect archived copies.
- All 15 PNGs under scripts are tracked. Keep the 11 paper figures and four descriptive figures tracked through the move. Replace the blanket results ignore rule before migration. Ignore new legacy files, exploratory plots, reports and tables by default. Verify the old global alignment plot remains ignored.
- Windows R parsed the Quarto chunks and validated all 12 paths from both the project root and the document directory. Python syntax, path imports and directory patterns were checked. Full analyses and a Quarto render were not run.

## Current figure exports

| Paper figures | Source on disk | Planned folder under results/figures |
|---|---|---|
| 3, 5, 6 | analyse_2_0.qmd | main |
| 4 | 7_global_allignment.py | main |
| S1, S2, S3, S7 | analyse_2_0.qmd | supplementary |
| S4, S5 | bacterial_protein_location_background.py | supplementary |
| S6 | compositional_analysis.py | supplementary |
| Four descriptive PNGs under scripts | Existing files only | legacy |
| global_alignment_summary_plot.png | Existing copy under data/proccesed | legacy |

All 11 paper figures have identified export paths. The deleted global_alignment_summary_plot.png under scripts was byte-identical to Figure_4.png in Git. Leave it deleted. The same-named plot under data/proccesed has a different checksum and remains in the legacy list.

## Preflight before migration

- Verified 58 unique sources and 58 unused destinations, including a case-insensitive name check. The source files total 2,502,127,927 bytes. Budget at least 5.01 GB for a separate backup and a destination copy, plus space for code and test copies.
- The baseline includes this modified plan and the pending deletion of `scripts/analysis/R/figures/global_alignment_summary_plot.png`. Preserve both during rollback. Check the working tree as well as HEAD.
- The 42 files now under data will split into 35 under data and seven under results (five reports, one table and one legacy PNG). Expect 22 files under results including the 15 tracked PNGs. The PDF goes under docs.
- The eight saved pathogen batches have names matching potential exports. Keep them under the legacy subdirectory. Verify that new batches target only the active predictions directory. Test the conditional unresolved-ID output path even though it has no current file.
- Replace only the blanket `results/` rule with the following rules. A temporary Git repository confirmed that all 42 previously ignored files stay ignored and all 16 tracked destinations remain eligible for tracking. Check the actual Git diff after migration, including the four legacy exceptions.

```gitignore
/results/reports/
/results/tables/
/results/figures/exploratory/
/results/figures/legacy/*
!/results/figures/legacy/fig_epitope_match_disease.png
!/results/figures/legacy/fig_epitope_match_location.png
!/results/figures/legacy/fig_epitope_match_source.png
!/results/figures/legacy/fig_rsa_matched_unmatched.png
```

## Ordered checklist

- [x] 1. Pause concurrent writes. Recheck Git status, inventory and SHA-256 against the table. Stop on changes, conflicting destinations or insufficient space. Save a separate verified backup of every source and every code or settings file being edited, including uncommitted changes. Keep an external move log.
- [x] 2. Extend existing PROJECT_ROOT, DATA_DIR and RESULTS_DIR in src/crossreactivity/io.py. Create output parents before writes. In Quarto, resolve the project root from the document or working directory using config/config.yaml and src/crossreactivity as markers. Support Windows/WSL and fail clearly if unresolved.
- [x] 3. Update ignore rules and prepare destination directories. Copy without overwriting. Verify all destination hashes while originals remain available.
- [x] 4. Update paths in the order below. Keep all selectors, filenames and conditional outputs intact. Update README links and document the new layout. The previous PROJECT_MAP.md is absent.
- [x] 5. Check every input against its intended destination, including five Quarto reads. Compare wildcard matches by basename and count. Check output parents for writability and scan for obsolete paths. Validate Python syntax and safe imports without executing scripts with top-level side effects. Parse R chunks where available. Use a disposable copy for runtime checks so existing results cannot be overwritten.
- [x] 6. After verification, remove only manifest sources whose destination and source still match the original hash. Remove only emptied migration directories. Repeat path checks without old files, verify all 58 hashes, inspect Git status and diff, and confirm ignored data stays untracked. Retain the backup through runtime validation.

## Path edits in dependency order

| File under scripts | Changes |
|---|---|
| pipeline/1_iedb_wrangling.py | raw/iedb to intermediate/iedb |
| pipeline/1_pathogen_ref_wrangling.py | raw/ncbi and raw/uniprot to intermediate/proteomes |
| pipeline/2_pathogen_fasta_retrivial.py | proteome IDs to raw/uniprot and results/reports |
| pipeline/3_build_protein_metadata.py | raw/uniprot and intermediate/proteomes to intermediate/proteomes |
| pipeline/4_perfect_match.py | intermediate/iedb and proteomes to intermediate/matching |
| analysis/python/5_export_prediction_fastas.py | matching and proteomes to intermediate/predictions, including all three dynamic batch prefixes and manifest. Route conditional unresolved_iedb_protein_ids.csv to results/reports. |
| analysis/python/6_add_prediction_metadata.py | Update four intermediate inputs and external directories. Preserve 4 DeepLoc Pro, 1 DeepLoc IEDB, 1 NetSurfP IEDB and 4 NetSurfP pathogen inputs. Write matching metadata and four reports. |
| analysis/python/7_retrieve_matched_protein_annotations.py | Keep lookup and metadata under matching. Write annotated table to data/processed. |
| analysis/python/7_global_allignment.py | Read matching, proteomes and active predictions FASTA. Write global_alignment_summary.csv to results/tables and Figure_4.png to results/figures/main. |
| analysis/python/bacterial_protein_location_background.py and compositional_analysis.py | Read processed and external/background_predictions. Save S4 (matched) and S5 (background) from the localization script and S6 from compositional analysis under results/figures/supplementary. |
| analysis/R/analyse_2_0.qmd | Read processed, intermediate/iedb, intermediate/proteomes and intermediate/predictions. Route 3, 5 and 6 to main and S1, S2, S3 and S7 to supplementary. Preserve Figure_S3.png exactly. Check for case-only duplicates. |

## Rollback

Stop at the first discrepancy. Reverse completed moves from the log, restoring missing originals from verified destinations or the independent backup. Never overwrite changed files. Restore edited code and ignore rules from the checkpoint, preserve unrelated work and verify original hashes and Git status. Remove only verified migration copies. Git alone cannot recover ignored data.

## File manifest

All paths are relative to the project root. Each proposed destination is unique even ignoring case. No destination existed at planning time.

| Current path | Proposed path | SHA-256 |
|---|---|---|
| `data/intermediate/background_prediction/background_predictions.csv` | `data/external/background_predictions/background_predictions.csv` | `72a50166c635321d4e4b8791099192eae75b11a20b9261b74ccef30fed80e98f` |
| `data/intermediate/matched_iedb_source_proteins.fasta` | `data/intermediate/predictions/matched_iedb_source_proteins.fasta` | `e4649293739317a16e72edd4ef1d0c9f6274e50d0ff6af0038f4c5e67683ccc9` |
| `data/intermediate/matched_protein_fastas/matched_pathogen_proteins_deeploc_gram_negative_part_001.fasta` | `data/intermediate/predictions/legacy/matched_protein_fastas/matched_pathogen_proteins_deeploc_gram_negative_part_001.fasta` | `5b97dfaaa7422d82154109b9274bec8716c8af9ba7852f57e4ad1208208201d3` |
| `data/intermediate/matched_protein_fastas/matched_pathogen_proteins_deeploc_gram_negative_part_002.fasta` | `data/intermediate/predictions/legacy/matched_protein_fastas/matched_pathogen_proteins_deeploc_gram_negative_part_002.fasta` | `5fdf9b7bbb4a500c5d59b6213fb396d3b4cc91994191989a4d06e436f77de7dd` |
| `data/intermediate/matched_protein_fastas/matched_pathogen_proteins_deeploc_gram_negative_part_003.fasta` | `data/intermediate/predictions/legacy/matched_protein_fastas/matched_pathogen_proteins_deeploc_gram_negative_part_003.fasta` | `5c7ab7c9d0ff87dbe7f6bbbbdd2f6296628a698f02db992258a7e7cc74af4d25` |
| `data/intermediate/matched_protein_fastas/matched_pathogen_proteins_deeploc_gram_positive_part_001.fasta` | `data/intermediate/predictions/legacy/matched_protein_fastas/matched_pathogen_proteins_deeploc_gram_positive_part_001.fasta` | `a3bdcc4739ec1e14ea78f0818edd2e74806412359469cfe9c029c88bced8c36a` |
| `data/intermediate/matched_protein_fastas/matched_pathogen_proteins_netsurfp_part_001.fasta` | `data/intermediate/predictions/legacy/matched_protein_fastas/matched_pathogen_proteins_netsurfp_part_001.fasta` | `aeb8e51369da38b2dcee573b415e6989629a02f36a09e31d443905d712b086c3` |
| `data/intermediate/matched_protein_fastas/matched_pathogen_proteins_netsurfp_part_002.fasta` | `data/intermediate/predictions/legacy/matched_protein_fastas/matched_pathogen_proteins_netsurfp_part_002.fasta` | `b7f9fdadb9bbc535e22e22b53f5b32fa82ee510d77c975c1794623d19401a62b` |
| `data/intermediate/matched_protein_fastas/matched_pathogen_proteins_netsurfp_part_003.fasta` | `data/intermediate/predictions/legacy/matched_protein_fastas/matched_pathogen_proteins_netsurfp_part_003.fasta` | `649070c43adae4881b395dfe57ac6a5d149aa870ec1b4bdc12c8da7de4d9a593` |
| `data/intermediate/matched_protein_fastas/matched_pathogen_proteins_netsurfp_part_004.fasta` | `data/intermediate/predictions/legacy/matched_protein_fastas/matched_pathogen_proteins_netsurfp_part_004.fasta` | `d05e6750e910c07943c3b9dcc404bfb706f907d261594692716940c86129c538` |
| `data/intermediate/matched_uniparc_to_uniprotkb_occurrence_lookup.csv` | `data/intermediate/matching/matched_uniparc_to_uniprotkb_occurrence_lookup.csv` | `25bb15ab565b5204dcbd70bb40d90fd61103153703a114fe003cd88516bb3142` |
| `data/intermediate/pathogen_deeploc_prediction_manifest.csv` | `data/intermediate/predictions/pathogen_deeploc_prediction_manifest.csv` | `bac7f1fb14948b4b6d74e8497e0cba6ebc75929c142abf477a2b96ab0a48cb9d` |
| `data/intermediate/pathogenic_bacteria_proteome.csv` | `data/intermediate/proteomes/pathogenic_bacteria_proteome.csv` | `53a9c95a0f5960deb54f4f0f694b84f2f8165fb35edaf2d4c052eb0c0aa0f5d0` |
| `data/intermediate/protein_occurrences.csv` | `data/intermediate/proteomes/protein_occurrences.csv` | `e7ed8ba1621a2e98ed54f4aec0617f7b1fa136da2d50e471db5e345cc3efac80` |
| `data/intermediate/protein_sequences.csv` | `data/intermediate/proteomes/protein_sequences.csv` | `149a0a972570f8ec8412571f1445bda8a93d752603014f2ad287050401174f99` |
| `data/intermediate/proteome_ids.csv` | `data/intermediate/proteomes/proteome_ids.csv` | `bd496319211c9e763a5fdc146352ccb891db249cd3804637779d13d666fbcad2` |
| `data/intermediate/wrangled_IEDB.csv` | `data/intermediate/iedb/wrangled_IEDB.csv` | `dfca36aaa9a833f7ae1ba9de8f1af4405645d8b40e8839dec23df4512f983f52` |
| `data/proccesed/global_alignment_summary.csv` | `results/tables/global_alignment_summary.csv` | `08da780db0e57db31ea60a514a3e9549cb18e7cad00f94ece8dd689dc96c9a26` |
| `data/proccesed/global_alignment_summary_plot.png` | `results/figures/legacy/global_alignment_summary_plot.png` | `a131dbf6a853bff58cf25f8e28ac3654f6beebb34c66c3e7b3e853123dcc000e` |
| `data/proccesed/iedb_match_regions_long.csv` | `data/intermediate/matching/iedb_match_regions_long.csv` | `6324479c37de51844af6107cf3a596f26c9c277a70d2f137ba784cdc43c41b14` |
| `data/proccesed/iedb_match_regions_long_metadata.csv` | `data/intermediate/matching/iedb_match_regions_long_metadata.csv` | `336ad4ba1de75fa3bfe316fc800963427865a0be9cce8e12ceb573a02ce60f31` |
| `data/proccesed/iedb_match_regions_long_metadata_annotated.csv` | `data/processed/iedb_match_regions_long_metadata_annotated.csv` | `9b942c7b3146e6cc3b0363aad2318419b53b36c6e3830f68e5ccef658d7bd771` |
| `data/proccesed/missing_deeploc_iedb_ids.csv` | `results/reports/missing_deeploc_iedb_ids.csv` | `2f68df78e0c68e6b9801d2f090d6b7b85b16b38ea105fe32671dc6e53f71ee75` |
| `data/proccesed/missing_deeploc_pathogen_ids.csv` | `results/reports/missing_deeploc_pathogen_ids.csv` | `c0c0c1ace73f18e5fb15c76672bcd14bf25bcd358aa7f5a3e1451c5ff17ff0b1` |
| `data/proccesed/missing_netsurfp_iedb_ids.csv` | `results/reports/missing_netsurfp_iedb_ids.csv` | `2f68df78e0c68e6b9801d2f090d6b7b85b16b38ea105fe32671dc6e53f71ee75` |
| `data/proccesed/missing_netsurfp_pathogen_ids.csv` | `results/reports/missing_netsurfp_pathogen_ids.csv` | `ededd9818f77befc601af1a4e17bc721cec7e72fdb31c66b533a89299a803be7` |
| `data/raw/Uniprot_raw_refferenced_bacterial_proteomes.tsv` | `data/raw/uniprot/Uniprot_raw_refferenced_bacterial_proteomes.tsv` | `8fa2b390f753a39166e38c9400a7478013486ee0afcbbe01fd98f7f596bc4c8e` |
| `data/raw/Uniprot_raw_unrefferenced_bacterial_proteomes.tsv` | `data/raw/uniprot/Uniprot_raw_unrefferenced_bacterial_proteomes.tsv` | `00fee506e35282fc6644d6d98ad0f816f70d7056b8fb5635d0edc739dfff5a16` |
| `data/raw/all_proteomes.fasta` | `data/raw/uniprot/all_proteomes.fasta` | `c2264fa2be71c2a7b76a43d621016e5fdfdf12ce93e0938b132770dacfabea54` |
| `data/raw/deeploc/deeploc_IEDB_prediction.csv` | `data/external/deeploc/deeploc_IEDB_prediction.csv` | `be8a498823e544f27f023f830793f3740365dca50320e3d0b4fa708e1214a536` |
| `data/raw/deeploc/deeplocpro_prediction_1.csv` | `data/external/deeploc/deeplocpro_prediction_1.csv` | `15951acd35ea22af5f7e231185093c697a0fc114a42be9a8899e6152abeaba8a` |
| `data/raw/deeploc/deeplocpro_prediction_2.csv` | `data/external/deeploc/deeplocpro_prediction_2.csv` | `b4e6cbf2e92d79d1c143c9d6abc91fd65466e5cfabd92a6179cf76906c8b007f` |
| `data/raw/deeploc/deeplocpro_prediction_3.csv` | `data/external/deeploc/deeplocpro_prediction_3.csv` | `2d09880c786672a413b2d58247170c1c7b81928d8b47083eb672b40d9bc37785` |
| `data/raw/deeploc/deeplocpro_prediction_4.csv` | `data/external/deeploc/deeplocpro_prediction_4.csv` | `88274fe0dd696c67065963031af9a32df79b725e6ff4f77b09946926941501d4` |
| `data/raw/isolates.tsv` | `data/raw/ncbi/isolates.tsv` | `58c1a8d701d1c7ec57971550603f7c2dcb18fcd8aae8f997663b12e2e69a9ea1` |
| `data/raw/netsurfp/netsurfp_IEDB_prediction_1.csv` | `data/external/netsurfp/netsurfp_IEDB_prediction_1.csv` | `37c9decb4c105193cdc9dd7bf5806b72c4924fe063e4a51073b633072ae35487` |
| `data/raw/netsurfp/netsurfp_pathogen_prediction_1.csv` | `data/external/netsurfp/netsurfp_pathogen_prediction_1.csv` | `f82e74631af86b3c3bf57c23551a84192b45895639de4f7d733a59857926fef9` |
| `data/raw/netsurfp/netsurfp_pathogen_prediction_2.csv` | `data/external/netsurfp/netsurfp_pathogen_prediction_2.csv` | `ddf117abaffef802966aed5fe799996993201df808eec40228606ad47e04f2a3` |
| `data/raw/netsurfp/netsurfp_pathogen_prediction_3.csv` | `data/external/netsurfp/netsurfp_pathogen_prediction_3.csv` | `3acd2989e70310a2461a3ba8a1aac48107929fa4338d4261eca9ce45f99033c2` |
| `data/raw/netsurfp/netsurfp_pathogen_prediction_4.csv` | `data/external/netsurfp/netsurfp_pathogen_prediction_4.csv` | `e6b4c83dbc216fa24541f3b2b870dc9b9d150bd6eb139644e72c7482c7aa1d4f` |
| `data/raw/proteome_download_report.csv` | `results/reports/proteome_download_report.csv` | `7739b25762f88fb49cab90e94f2d6f1b4f72770eed49177eb31da86aab6f6d55` |
| `data/raw/tcell_table_export_1781203145.csv` | `data/raw/iedb/tcell_table_export_1781203145.csv` | `97e3ee13b29d94f833173b904d02ac2050d5364c0d2b68fe086dba44f77ea764` |
| `CR_proj_paper.pdf` | `docs/CR_proj_paper.pdf` | `a01ebcf08ed88dc1f44105bee342692894fe6b51c9923be2c6a2b35e644c5b85` |
| `scripts/analysis/R/figures/Figure_3.png` | `results/figures/main/Figure_3.png` | `333fb564e89fc84c525ee407a0abdddc8bfdd2d3f52efa1994f43ee211e6eb34` |
| `scripts/analysis/R/figures/Figure_4.png` | `results/figures/main/Figure_4.png` | `a3cc923f895eee4cfe22d7e2538f9a1d6a1c03abadfacbe8d23aaf9a9dd18255` |
| `scripts/analysis/R/figures/Figure_5.png` | `results/figures/main/Figure_5.png` | `46796e53ac47710dfafdfe8ff402ba159b77a907339ab2ebb6daa6ac1e5c05d7` |
| `scripts/analysis/R/figures/Figure_6.png` | `results/figures/main/Figure_6.png` | `33de7200d86ee1ea1a541daf620b9c7f5e39e554e31060001c198ed6ffa12225` |
| `scripts/analysis/R/figures/Figure_S1.png` | `results/figures/supplementary/Figure_S1.png` | `79b12df97a4c04087dd055e7cb13444e175739cd48d2b88c31172fc047368919` |
| `scripts/analysis/R/figures/Figure_S2.png` | `results/figures/supplementary/Figure_S2.png` | `960ce5a435037ac1ec6d6266eb3f8cd9a2b2b343b073b23ae66d4fb0da5e0591` |
| `scripts/analysis/R/figures/Figure_S3.png` | `results/figures/supplementary/Figure_S3.png` | `9077d04d0b884ef5cc6f112def7970d3bbd69c13189fb7f3574c2d2632f986c9` |
| `scripts/analysis/R/figures/Figure_S4.png` | `results/figures/supplementary/Figure_S4.png` | `45ffe55de506f7ca2387db7bcf8e29e75c0ef9d12803a4117b20c7c0a6c7345f` |
| `scripts/analysis/R/figures/Figure_S5.png` | `results/figures/supplementary/Figure_S5.png` | `61b91640bc2061613320e289f4c554b50e4d8637a96602dcf795d404090250b1` |
| `scripts/analysis/R/figures/Figure_S6.png` | `results/figures/supplementary/Figure_S6.png` | `98569962dc0711105ade1674de08bdc6a04de64bf44ff2435e4fca1c9dc56c48` |
| `scripts/analysis/R/figures/Figure_S7.png` | `results/figures/supplementary/Figure_S7.png` | `53d8d5ae385548da728dbc7358a2d90c37cc34f87121db6b97812f3c57110839` |
| `scripts/analysis/R/figures/fig_epitope_match_disease.png` | `results/figures/legacy/fig_epitope_match_disease.png` | `cbe413fd80fe58afd720df7430539fbf1c2d2f1990cada5c73ce75dd54564f04` |
| `scripts/analysis/R/figures/fig_epitope_match_location.png` | `results/figures/legacy/fig_epitope_match_location.png` | `f51a11278b0fef5d11f81b3d7d13038bdde800bafd36b9aeafa7c270dfc0da82` |
| `scripts/analysis/R/figures/fig_epitope_match_source.png` | `results/figures/legacy/fig_epitope_match_source.png` | `497fba70bcaa368fde863ea15ee933efea980076591f7bf1dc959b83c23d0f08` |
| `scripts/analysis/R/figures/fig_rsa_matched_unmatched.png` | `results/figures/legacy/fig_rsa_matched_unmatched.png` | `f51a11278b0fef5d11f81b3d7d13038bdde800bafd36b9aeafa7c270dfc0da82` |
