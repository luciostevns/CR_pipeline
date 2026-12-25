# CR_pipeline cleanup roadmap

**Current step — Phase 6, Python code organization. Further Phase 4 tests are deferred.** Prioritize tests that catch likely regressions. Use terminal coverage only when useful, with no percentage target.

R and Quarto work is deferred across all phases while a possible Python migration is under consideration. Leave the existing R files and environment unchanged. Revisit phases 2 and 7 after that decision.

Keep this file as the shared record of decisions and progress. Work through one phase at a time. Check off work only after verification, record the evidence and any limitations, and update the current step. Keep each phase in a separate commit where practical. Review formatting separately from changes in behaviour.

## Starting point

The directory migration is complete. Keep the existing split between data, results, scripts, reusable code and documentation. The migration verified 58 files and checked Python paths and Quarto chunks. Full end-to-end execution and rendering remain unverified. Keep ignored data and archives backed up independently of Git.

Before editing, check the working tree and preserve unrelated changes. At roadmap creation, Git showed a deleted MIGRATION_PLAN.md and a modified Figure_S3.png. Leave both alone. Avoid changing scientific methods, parameters or figure content during housekeeping.

## 1. Python environment and packaging

**Why** — The previous setup relied on PYTHONPATH and a long environment export. Separate the packages used by the project from those installed for development.

- [x] Record the baseline. Local Python 3.12.3, 117 pinned entries in requirements.txt, UTF-16 LE with CRLF. The existing virtual environment passed pip check. This checks installed dependency compatibility only.
- [x] Compare imports in scripts and src with installed distributions and requirements.txt. List direct, optional, development and indirect dependencies. Flag uncertain cases before removing anything.
- [x] Define package metadata and direct dependencies in pyproject.toml for the existing src layout. Choose a supported Python version based on testing.
- [x] Generate a reproducible UTF-8 runtime dependency file and separate development tools. Document how to regenerate pins without maintaining competing lists.
- [x] Test installation in a separate environment. Preserve the working .venv until the replacement passes.

**Done when** a clean environment passes dependency checks, imports the local package outside the repository without a manual PYTHONPATH, and the README describes the tested setup.

### Phase 1 inventory findings

The Linux Python 3.12 snapshot now contains 26 packages. Nine directly imported distributions are declared in pyproject.toml. The unused Excel reader and its dedicated dependency were removed after the original installation check. The remaining 17 are indirect dependencies. The previous export omitted pycodamath. The new snapshot pins its installed Bitbucket commit. Jupyter is excluded by choice. pytest and Ruff are development-only.

The old environment and the previous 117-entry export are the baseline. The new installation passed pip check, matched the original 27 runtime pins and imported all direct packages and shared modules from outside the checkout with Python isolated mode. Adding developer tools preserved every runtime version. Full analyses were outside this installation check.

## 2. R and Quarto environment (deferred)

**Why** — Package versions and the Windows/WSL setup affect whether someone else can render the report.

- [ ] Record the actual R, Quarto, Bioconductor and package versions. Document where each runs.
- [ ] Set up renv and review renv.lock, including Bioconductor dependencies. Exclude machine-local libraries from Git.
- [ ] Test restoration in a separate library and render to a disposable output directory. Record session information.

**Done when** the restored environment renders successfully and the report resolves its inputs from both supported working directories. Document any missing external dependencies.

## 3. Naming and text conventions

**Why** — Duplicate numbering, spelling errors and mixed line endings make navigation and reviews harder.

- [x] Draft an old-to-new filename table before moving files. Use snake_case, two-digit numbering for ordered steps and descriptive names for independent analyses.
- [x] Number the core pipeline 01–05 and the prediction and annotation workflow 01–03 and use descriptive names for standalone analyses. Preserve published figure filenames.
- [x] Update documentation, links and references together. Add .editorconfig and .gitattributes for UTF-8, consistent LF endings and indentation. Exclude binary files from text normalization.

**Done when** links resolve, no active references point to old names and text-only changes are independently reviewable.

## 4. Automated tests

**Why** — Small regression tests make later refactoring safer without requiring private datasets.

- [x] Configure pytest and document the local command in README.md.
- [x] Test identifier cleanup and optional CSV handling with synthetic tables in temporary directories.
- [x] Test configuration, paths, and imports outside the project root.
- [x] Cover metadata and text responses with mocked HTTP calls. Block accidental requests during tests.
- [x] Include the existing FASTA regression tests and add a GitHub Actions workflow.

**Verification** — 29 tests passed locally and in a disposable source copy without data or results. The latter used the isolated environment’s dependencies and the copied source via PYTHONPATH. Ruff passed for tests. The hosted workflow has not yet run.

- [x] Install development tools in the project .venv and configure coverage for all Python scripts.
- [x] Record the baseline. All 29 tests passed. Shared modules covered 91/95 statements, pipeline scripts 61/1,026 and analysis scripts 0/158. Overall coverage was 152/1,279 (12%).
- [ ] Review untested scripts and prioritize software checks for file handling, validation and error reporting.
- [ ] Expand offline tests and compare the results with the baseline when testing resumes.

First table test batch — five offline tests for CSV handling, duplicate keys and missing text in what are now analysis steps 02 and 03. All 34 tests passed at that point.

## 5. Formatting and linting

**Why** — Consistent style reduces review noise and exposes unused imports and variables.

- [x] Review Ruff findings in Python. Defer lintr and styler.
- [x] Apply reviewed formatting separately. Consider pre-commit hooks after the checks are stable.

**Done when** checks and tests pass, exceptions are documented and the formatting diff contains no logic changes.

Verified commit `9f3a723`. Ruff passed across 24 files and all 34 tests passed. The pycodamath import registers the pandas accessor. Existing Python files had unchanged syntax trees outside top-level imports. The commit also added pipeline tests.

## 6. Python code organization

**Why** — Long scripts mix command-line entry points and reusable functions, making changes difficult to isolate.

- [ ] Review the 769-line metadata script and 677-line annotation script for duplication, naming, error handling and responsibilities.
- [ ] Separate reusable helpers in src/crossreactivity from executable scripts. Review configuration ownership and avoid duplicating settings.
- [ ] Give the global alignment script a main guard. Verify imports do not run work or write files.
- [ ] Review one file at a time with regression checks before and after each change.

**Done when** entry points remain compatible, imports are safe and comparisons show no unintended output changes.

**Step 05 baseline.** The existing `iedb_match_regions_long.csv` contains 4,874 distinct `Match_ID` values across 10,189 expanded rows. These counts describe the saved run. Compare row contents as well as counts when reviewing future changes.

## 7. Quarto organization (deferred)

**Why** — The 1,089-line document mixes manuscript figures, shared setup and exploratory work.

- [ ] Check dependencies of the final “looking” section before moving it into exploratory_analysis.qmd.
- [ ] Organize the manuscript document into setup, imports, shared preparation, main figures, supplementary figures and session information.
- [ ] Review shared helpers, plot themes and export functions for extraction into scripts/analysis/R/R/ where useful.
- [ ] Replace the working title, fix heading spelling and align the tissue-specificity heading with S7. Keep figure object names and export names consistent.

**Done when** the manuscript renders independently of exploratory work and the seven Quarto figures match their approved references. Review visual differences explicitly.

## 8. Documentation and provenance

**Why** — Git excludes the research data. Readers need a record of what was used and where it came from.

- [ ] Create docs/data_sources.md with source, filename, retrieval date, release, checksum, citation, software version and archive location. Mark unknowns explicitly.
- [ ] Create docs/data_dictionary.md with field definitions, data types, units, identifiers and missing-value conventions.
- [ ] Create docs/reproducibility.md covering environments, required external files, manual steps and known limitations.
- [ ] Create docs/figures.md from the index below. Link the documents from README.md.

| Paper figures | Current source under scripts/analysis |
|---|---|
| 3, 5, 6, S1, S2, S3, S7 | R/analyse_2_0.qmd |
| 4 | python/global_alignment.py |
| S4, S5 | python/protein_localization.py |
| S6 | python/compositional_analysis.py |

**Done when** each publication figure can be traced to its code and documented inputs, with remaining gaps clearly identified.

## 9. Publication and repository housekeeping

**Why** — A reader should be able to cite the exact software version associated with the paper.

- [ ] Confirm licensing rights and author metadata before adding LICENSE and CITATION.cff. Review distribution rights for the paper PDF.
- [ ] Add CHANGELOG.md and, if accepting contributions, CONTRIBUTING.md.
- [ ] Review legacy figure tracking, the old migration record and maybe_redundant_files/. Verify independent backups before any deletion. Keep caches and .Rhistory ignored.
- [ ] Agree on release tags for submission, revision and publication. Record the corresponding commits and document remaining reproducibility limitations.

**Done when** the release checklist is reviewed and publication decisions are approved. Tagging, publishing and deleting archives are separate actions.

## Progress log

| Phase | Evidence | Next action |
|---|---|---|
| 1 | Clean Python 3.12.3 install, dependency checks and isolated imports passed. | Phase 3 completed below. |
| 3 | Verified identical bytes for all 11 scripts and unchanged R files. One historical filename in a Quarto comment remains deferred. | Plan the first tests. |
| 4 | 29 offline tests passed. | Review Ruff findings for Python source files. |
