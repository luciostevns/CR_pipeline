# Shared by Figure S7 and the exploratory tissue summaries.
library(httr2)

iedb_protein_matches <- match_data_filtered |>
  filter(
    !is.na(IEDB_Protein_ID),
    !is.na(Epitope_Source),
    !str_detect(Epitope_Source, histone_pattern)
  ) |>
  summarise(
    n_matches = n_distinct(Match_ID),
    .by = c(Epitope_Source, IEDB_Protein_ID)
  ) |>
  arrange(Epitope_Source, IEDB_Protein_ID)

# HPA returns a list of UniProt accessions for each search result.
parse_hpa_tau <- function(rows, id) {
  if (!is.list(rows) || !is.null(names(rows))) stop("Unexpected HPA response")
  if (!length(rows)) stop("No search results")
  if (!all(map_lgl(rows, ~ is.list(.x) && "Uniprot" %in% names(.x)))) {
    stop("Unexpected HPA identifier format")
  }

  matches <- keep(rows, ~ id %in% unlist(.x[["Uniprot"]]))
  if (!length(matches)) stop("No exact UniProt match")
  if (length(matches) > 1) stop("Multiple exact UniProt matches")

  value <- matches[[1]][["TAU score - Tissue"]]
  if (is.null(value) || identical(value, "")) stop("Missing tissue Tau score")
  if (length(value) != 1 || !(is.character(value) || is.numeric(value))) {
    stop("Unexpected tissue Tau format")
  }
  tau <- suppressWarnings(as.numeric(value))
  if (!is.finite(tau) || tau < 0 || tau > 1) stop("Invalid tissue Tau score")
  tau
}

get_hpa_tau <- function(id) {
  tryCatch(
    request("https://www.proteinatlas.org/api/search_download.php") |>
      req_url_query(
        search = id, format = "json", columns = "up,t_RNA__tau", compress = "no"
      ) |>
      req_retry(max_tries = 3) |>
      req_perform() |>
      resp_body_json(simplifyVector = FALSE) |>
      parse_hpa_tau(id),
    error = function(e) {
      message("HPA lookup for ", id, ": ", conditionMessage(e))
      NA_real_
    }
  )
}

hpa_results <- iedb_protein_matches |>
  mutate(tau_tissue = get_hpa_tau(first(IEDB_Protein_ID)), .by = IEDB_Protein_ID)
