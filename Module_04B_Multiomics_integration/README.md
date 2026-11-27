# Module 4B — RNA–protein integration

Omics in Practice | Medical Epigenomics | K562 cells | November 2026

## Purpose

Integrate transcriptomic and proteomic changes to investigate the molecular response to drug treatment, with UBTF as the protein of interest for the wider course project. This module imports the differential results from Modules 2 and 4A; it does not refit the DESeq2 or limma models. The RNA comparison is 4 days versus 0 hours, whereas the protein comparison is 4-day drug treatment versus DMSO. See [METHODS_DECISIONS.md](METHODS_DECISIONS.md) for the analytical choices and limitations.

## Requirements and data access

- R 4.6.2 (the course analysis environment); R packages `tidyverse` and `jsonlite`. The scripts record the actual package versions with `sessionInfo()`.
- PANTHER 19.0, overrepresentation test release 2024-08-07; GO ontology release 2026-04-28, for the manually generated enrichment exports.
- The upstream differential-expression tables, gene annotation, and historical comparison files listed below. Experimental data and derived results are not assumed to be publicly distributable. Obtain authorised access through the course/data owners. No public dataset accession or unrestricted access is claimed for these experimental inputs.

If needed, install the R dependencies with `install.packages(c("tidyverse", "jsonlite"))`. This installs available versions; it is not an exact environment lock. Retain the session information from the validated runs to document the versions used.

## Input layout for the validated workflow

The paths below are relative to the Module 4B working directory (not the repository root). They describe the existing validated local scripts, including their historical comparison dependencies. The input files are not included in this documentation package.

```text
Module_04B_Multiomics_integration/
├── README.md
├── METHODS_DECISIONS.md
├── scripts_revised/
│   ├── 01_import_and_inspect.R
│   ├── 02_identifier_harmonization.R
│   ├── 03_proteomics_preparation.R
│   ├── 04_rna_protein_matching.R
│   ├── 05_correlation_analysis.R
│   ├── 06_enrichment_preparation.R
│   ├── 07_enrichment_analysis_revised_v2.R
│   ├── run_matching.R
│   └── run_correlation_enrichment.R
├── config/
│   ├── private_enrichment.example.R
│   └── private_enrichment.R       # authorised local configuration (not public)
├── data/                          # authorised local inputs
│   ├── DE_4d_vs_0h.tsv
│   ├── gene_annotation.tsv
│   ├── Proteomics_final_results_revised.tsv
│   └── Proteomics_final_results.tsv  # historical comparison
├── results/                       # authorised historical inputs
│   ├── rna_protein_matched.tsv
│   ├── rna_protein_matched_classified.tsv
│   └── enrichment/                # see list below
└── revision_review/               # generated; initially absent
```

The RNA differential table contains `gene_id`, `log2FoldChange`, `log2FC_shrunk`, `pvalue` and `padj`. The annotation must include `gene_id` and `gene_symbol`. The revised protein table is the final Module 4A export, with protein identifiers, non-imputed and imputed statistics, and observed VSN intensities. The script validates matching columns and contrasts against the original protein table. Use the actual annotation used in Module 4B, not a new annotation release.

The historical `results/enrichment/` inputs are:

- The 12 original ID-list files: `RNA_background.txt`, `RNA_up.txt`, `RNA_down.txt`, `Protein_background.txt`, `Protein_up.txt`, `Protein_down.txt`, plus the RNA `_Ensembl.txt` and protein `_UniProt.txt` variants of each list (e.g. `RNA_up_Ensembl.txt`).
- RNA PANTHER exports: `RNA_up_GO_Ensembl_all_results.txt`, `RNA_down_GO_BP_Ensembl_all_results.txt`, `RNA_up_GO_BP_Ensembl_verified.json`, `RNA_down_GO_BP_Ensembl_verified.json`.
- Historical results: `GO_significant_overrepresented.tsv`, `GO_shared_up_terms.tsv`, `GO_shared_contributing_genes.tsv`.

These historical inputs are necessary because the current scripts check the revision against the previous analysis. The workflow is not a standalone pipeline for arbitrary new datasets. It can be rerun with the original authorised inputs; a future portable refactor would require separate testing.

## Run the analysis

From the module working directory, in a terminal with Rscript available:

```bash
Rscript --vanilla scripts_revised/run_matching.R
Rscript --vanilla scripts_revised/run_correlation_enrichment.R
```

The first command sources scripts 01–04 and writes `revision_review/results/matching_state.rds`. The second sources scripts 05–06, produces the correlation figure and writes the enrichment lists to `revision_review/results/enrichment/`. Start in a fresh working copy with no `revision_review/` directory; the scripts deliberately refuse to overwrite existing outputs. Do not delete the previous validated run to make room for a rerun.

### Manual PANTHER step

For reproduction of the validated analysis, use the saved PANTHER table and JSON exports from the stated release. If repeating a submission, use only authorised lists. At <https://pantherdb.org/>, select the statistical overrepresentation test, Homo sapiens, GO biological process complete, Fisher's exact test, FDR correction, and the relevant assay-specific custom reference list (not the whole genome). Submit up and down lists separately. Export **all results** as a table and as JSON with user input IDs.

The RNA lists were unchanged in the revision, so the historical RNA exports are reused from `results/enrichment/`. For the revised protein analyses, use `Protein_up_UniProt.txt` and `Protein_down_UniProt.txt`, with `Protein_background_UniProt.txt` as the reference. Place the four revised protein exports in `revision_review/results/enrichment/`:

```text
Protein_up_GO_BP_UniProt_all_results.txt
Protein_up_GO_BP_UniProt_verified.json
Protein_down_GO_BP_UniProt_all_results.txt
Protein_down_GO_BP_UniProt_verified.json
```

Do not mix exports from different GO releases. A newer PANTHER release may not reproduce the archived statistics exactly.

Before running script 07, place the authorised local `config/private_enrichment.R` in the module directory. The public example lists the required fields, including selected GO IDs, expected list sizes, recorded mapping counts and the documented mapping-pair exception. These values are deliberately withheld; obtain the actual configuration from the course data owner. Do not fill the template with invented values.

Then run:

```bash
Rscript --vanilla scripts_revised/07_enrichment_analysis_revised_v2.R
```

Despite its filename, this is the corrected final script that writes to `revision_review/enrichment_validation_v3/`. This public copy externalises result-specific constants from the locally validated version; the scientific procedure is unchanged. The public copy has not yet been rerun with the private inputs. The earlier review scripts are not part of the final workflow.

## Outputs to retain

| Output | Location relative to module root |
|---|---|
| Matching and correlation summaries; category counts; UBTF results | `revision_review/results/` |
| RNA–protein correlation figure (PDF/PNG) | `revision_review/figures/RNA_protein_correlation.*` |
| GO summaries, shared terms and shared contributing genes | `revision_review/enrichment_validation_v3/results/enrichment/` |
| RNA and protein top-10 enrichment plots (PDF/PNG) | `revision_review/enrichment_validation_v3/figures/` |
| Input checksums, mapping and comparison QC, software sessions | `revision_review/documentation/` and `revision_review/enrichment_validation_v3/documentation/` |

Review `GO_revision_summary.tsv` in the final enrichment documentation folder. Check `all_json_checks_pass_with_documented_exception` and `selected_contributor_checks_pass`. A zero process exit status alone is not sufficient. Direct historical mapping and peptide-level attribution are not verified by this script; see the methods notes.

## Repository and data policy

Keep one final working copy of each script. Intermediate versions, large RDS files, original experimental tables, identifier lists, and full PANTHER exports remain local, including derived figures and results and the private configuration. The intended public repository documents the code and data requirements; it is not a public release of experimental data. A complete independent rerun requires authorised access to the listed inputs. The script layout above is a proposed module layout, not a claim that the files have already been committed to GitHub.
