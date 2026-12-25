# Inputs used across figures and exploratory summaries.
match_data <- read_csv(
  file.path(path_processed, "iedb_match_regions_long_metadata_annotated.csv"),
  show_col_types = FALSE
)

iedb_data <- read_csv(
  file.path(path_intermediate, "iedb", "wrangled_IEDB.csv"),
  show_col_types = FALSE
)

# Python supplies normalized identifiers in the annotated match table.
required_ids <- c("Match_ID", "IEDB_Protein_ID", "Pathogen_Protein_ID", "Proteome_ID")
missing_ids <- setdiff(required_ids, names(match_data))
if (length(missing_ids)) {
  stop("Missing match-table columns: ", paste(missing_ids, collapse = ", "))
}
if (anyNA(match_data$Match_ID)) {
  stop("Match_ID contains missing values.")
}

histone_pattern <- regex("histone", ignore_case = TRUE)

# Exclude these three IDs only when the epitope source also names a histone.
histone_contaminant_ids <- c(
  "A0AB35K8W1",
  "A0AB35K7K7",
  "A0AB35K6S2"
)

selected_protein_ids <- c(
  "P0DMV8",
  "P10809",
  "P11021",
  "P06733",
  "P38646"
)

histone_protein_ids <- c(
  "Q16778",
  "P62807",
  "P62805"
)

# Figure 5 highlights these sources and Figure 6 excludes them.
high_match_iedb_ids <- c(selected_protein_ids, histone_protein_ids)

# Figure S3 uses the full table before this exclusion.
match_data_filtered <- match_data |>
  filter(
    !(
      Pathogen_Protein_ID %in% histone_contaminant_ids &
        str_detect(coalesce(Epitope_Source, ""), histone_pattern)
    )
  )

histone_filter_audit <- tibble(
  rows_removed =
    nrow(match_data) - nrow(match_data_filtered),
  core_matches_removed =
    n_distinct(match_data$Match_ID) -
      n_distinct(match_data_filtered$Match_ID)
)

non_histone_assay_matches <- match_data_filtered |>
  filter(
    !is.na(Assay_ID),
    !is.na(Epitope_Source),
    !is.na(Disease),
    !str_detect(Epitope_Source, histone_pattern)
  )

# Count each core match once per assay for Figure 3.
assay_support <- non_histone_assay_matches |>
  distinct(Assay_ID, Epitope_Source, Disease, Match_ID)

# Shared by Figure 5 and the exploratory localization summaries.
localization_matches <- match_data_filtered |>
  filter(
    !is.na(Assay_ID),
    !is.na(IEDB_Protein_ID),
    !is.na(Pathogen_Organism),
    !is.na(Pathogen_Protein_ID)
  )
