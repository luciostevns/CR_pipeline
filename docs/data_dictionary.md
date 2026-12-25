# Annotated match table

`data/processed/iedb_match_regions_long_metadata_annotated.csv` contains one row per positional match, supporting IEDB assay and bacterial proteome occurrence. It includes only matches.

**Count distinct `Match_ID` values within a run** to count positional matches. Several assays or proteomes can share a match. The ID is an integer assigned from both protein IDs, the shared sequence and its coordinates in both proteins. Numbering can change between runs.

## Identifiers and sequences

| Field | Meaning |
| --- | --- |
| `Assay_ID` | IEDB assay identifier (text). |
| `IEDB_Protein_ID` | Accession of the human protein containing the epitope. |
| `Pathogen_Protein_ID` | Bacterial protein identifier from UniProtKB or UniParc. |
| `Proteome_ID` | UniProt proteome containing the bacterial protein. A protein may occur in multiple proteomes. |
| `UniProtKB_ID` | UniProtKB accession associated with this bacterial protein occurrence, when available. |
| `IEDB_Epitope_Sequence` | Full epitope sequence from IEDB. |
| `Matched_seq` | Exact amino acid sequence shared by both proteins. It may cover only part of the epitope. |

## Coordinates and lengths

Positions are **one-based and inclusive** in the full protein. All lengths are integer amino acid counts, calculated as `end - start + 1` for a region.

| Start and end fields | Region | Length |
| --- | --- | --- |
| `Pathogen_Start`, `Pathogen_End` | Bacterial match | `Match_Length` |
| `IEDB_Match_Start`, `IEDB_Match_End` | Human match | `Match_Length` |
| `Epitope_Start`, `Epitope_End` | Full human epitope | `IEDB_Epitope_Length` |

## Predictions and missing values

`pathogen_prot_location` and `IEDB_prot_location` describe predicted localization of the bacterial and human proteins, respectively.

Relative solvent accessibility (RSA) is a unitless fraction. Each value is the arithmetic mean of available NetSurfP residue predictions over the indicated region.

- `rsa_pathogen_peptide_mean` covers the bacterial match.
- `rsa_iedb_matched_region_mean` covers the human match.
- `rsa_epitope_mean` covers the full human epitope.

A blank indicates unavailable information. Missing residues are omitted from the mean. If no predictions are available for the region, RSA is blank. A numeric zero is a valid value.
