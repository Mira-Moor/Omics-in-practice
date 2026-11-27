# Module 4A — Proteomics

Omics in Practice | Medical Epigenomics

## Purpose

Analyse differential protein abundance in K562 cells after four days of drug treatment relative to the DMSO control, including abundance of the protein of interest, UBTF. This module produces the proteomics input for Module 4B (RNA–protein integration).

This directory is a **code-only** publication copy. Experimental inputs, generated outputs, figures and biological findings are not distributed here.

## Files

- `scripts/module_4A_revised.R`: final locally validated analysis script, unchanged from the working version.
- `METHODS_DECISIONS.md`: computational methods, rationale and limitations.
- `documentation/software_versions.md`: recorded R environment and package requirements.

The script was adapted from the course MS-basic-post-processing workflow attributed to Dick Zijlmans and the Module 4 practical manual. The original course materials and superseded analysis scripts are not included. Credit does not imply a redistribution licence for course materials.

## Inputs and working directory

Use an authorised working directory outside the public repository, with the following structure:

```text
Module_4A_proteomics/
├── data/
│   └── Proper_filtered_DMSO_and_DMSO_drug_omics.txt
├── scripts/
│   └── module_4A_revised.R
└── results/                         # optional historical comparison
    └── Differential_abundance_sensitivity.tsv
```

The input is the course-provided processed protein-group intensity table, not raw mass-spectrometry data. The analysis starts at this table; upstream processing is outside the scope of this script. Obtain the actual input and experimental metadata through the authorised course channels. No public dataset accession or raw-data download is asserted here.

The table is tab-delimited and must contain `Genes`, `Protein.Group`, and the numeric intensity columns `int_DMSO_1`, `int_DMSO_2`, `int_DMSO_3`, `int_DMSO_drug_1`, `int_DMSO_drug_2`, `int_DMSO_drug_3`. DEP derives the `name` and `ID` identifiers during preparation. `First.Protein.Description` is retained when available. The script expects non-negative input intensities and the stated sample labels, and requires exactly one retained row annotated `Genes == "UBTF"` for the targeted plots. It is not a general-purpose workflow for arbitrary designs.

## Run the analysis

Install the packages listed in [software_versions.md](documentation/software_versions.md) in a suitable R/Bioconductor environment. From the authorised working directory, execute:

```bash
Rscript --vanilla scripts/module_4A_revised.R
```

Alternatively, in the RStudio Console with that working directory selected:

```r
status <- system2(file.path(R.home("bin"), "Rscript"),
                  args = c("--vanilla", "scripts/module_4A_revised.R"))
status
```

The script uses relative paths and creates `revision_review/` with `results/`, `figures/` and `documentation/` subdirectories. It deliberately refuses to overwrite an existing review directory. To reproduce in an environment where that directory already exists, use a separate authorised working directory or choose a new `output_dir` in a local copy. Do not remove previous analysis outputs just to rerun this script.

The historical comparison file is optional: if it is present, the script checks numerical and classification agreement with the earlier direct-limma sensitivity analysis. If it is absent, the analysis still runs, but this historical equivalence check is skipped. The script reports this explicitly. A warning during historical comparison requires review even if R exits with status zero.

## Main local outputs

| Output under `revision_review/` | Purpose |
|---|---|
| `results/Proteomics_final_results.tsv` | Protein identifiers, primary and sensitivity statistics, observed and imputed intensities; input to Module 4B |
| `results/Differential_abundance_sensitivity.tsv` | Comparison of observed-only and BPCA-imputed models |
| `results/Differential_abundance_classification_changes.tsv` | Features whose classification differs between models |
| `figures/PCA_proteomics.pdf` | Primary complete-case PCA |
| `figures/Volcano_proteomics.pdf` | Primary differential abundance plot |
| `figures/UBTF_protein_abundance.pdf` | Targeted abundance plot |
| `documentation/sessionInfo_final.txt` | Runtime software environment |
| `documentation/verification_status.tsv` | Historical comparison status, only when historical input is supplied |

Additional QC plots, tables and model objects are generated locally. None are intended for public upload under the current code-only policy.

For Module 4B, use the primary export `Proteomics_final_results.tsv` from this analysis as the authorised `data/Proteomics_final_results_revised.tsv` input specified in that module's README. Do not substitute the historical imputed result table for the primary analysis.

## Validation and access

The unchanged script was run locally in a fresh R process with the original course inputs and historical comparison file. The primary method uses observed VSN-normalised intensities; BPCA imputation is a sensitivity analysis. See the methods notes for assumptions and limitations. A clean-clone execution with a newly provisioned environment has not been independently tested. The code-only repository is not a standalone data distribution.
