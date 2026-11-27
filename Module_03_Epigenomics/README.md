# Module 3 — Epigenomics

## Purpose

Explore associations between UBTF promoter occupancy, histone modifications and gene expression in K562 cells. This repository contains code and computational methodology only. Experimental inputs, outputs, figures and QC reports are not included.

## Layout

- `config/`: seq2science configuration and sample sheet.
- `scripts/`: nine downstream Python scripts and one shell script reconstructing the original promoter/overlap commands.
- `documentation/software_versions.md`: recorded software versions.
- `METHODS_DECISIONS.md`: assumptions, analytical choices and limitations.

## Required inputs (not distributed here)

| Input | Location in the original course reference directory or analysis project |
|---|---|
| Histone FASTQ files | `fastq/` (sample labels as in `config/samples.tsv`; obtain authorised course files) |
| TSS BED | `TSS_genes/hg38_TSS_v50.bed` |
| GENCODE annotation | `TSS_genes/gencode.v50.annotation.gtf.gz` |
| UBTF BED | `TFOI_beds_9_column/UBTF_ENCFF957YRA.bed` (course file with one track header) |
| Reference RNA expression | `RNAseq_polyA_K562/GRCh38-TPM.tsv` (columns `gene`, `K562RNAseqrep1`, `K562RNAseqrep2`, `K562RNAseqrep3`) |

All coordinates use GRCh38. The original course reference directory is `/scratch/Omics_in_practice/data`; on another system set `OMICS_REFERENCE_DIR` to the authorised equivalent directory containing these relative paths. The original source/accessions for the provided RNA TPM table are not yet independently verified. The exact upstream FASTQ accession or library provenance for each histone sample must be obtained from the course records if needed; the sample sheet is not an accession manifest.

UBTF: [ENCODE file ENCFF957YRA](https://www.encodeproject.org/files/ENCFF957YRA/), [experiment ENCSR000EFW](https://www.encodeproject.org/experiments/ENCSR000EFW/), K562, GRCh38, conservative IDR-thresholded narrowPeak from two biological replicates (IDR cutoff 0.05). Published uncompressed content MD5: `be3be93e36efe72ef426541c21221572`. The course BED has a track header that must be removed before the overlap analysis. The header-free course file was verified against this checksum. Do not remove the first line of a header-free direct ENCODE download; the preparation script expects the course-format file.

## 1. Histone ChIP-seq processing

Use a separate analysis workspace, not the original completed project or the local publication copy. Copy `scripts/` into that workspace and put copies of `config/config.yaml` and `config/samples.tsv` at the workspace root as `config.yaml` and `samples.tsv`. Provide the FASTQs and a writable genome directory. The public configuration uses `./genomes` instead of the original personal server path; adjust it to an authorised GRCh38 genome location if appropriate. Run commands from the workspace root.

Install seq2science 1.2.6 in a suitable environment (see software record) and run the original command:

```bash
mkdir -p logs
seq2science run chip-seq --cores 4 2>&1 | tee logs/chipseq_run.log
```

The original run was subsequently resumed with `--rerun-incomplete` and completed successfully. Use that flag only if needed. The configuration uses fastp, BWA-MEM, primary alignments, MAPQ >= 30, blacklist and duplicate removal, and MACS2. The original MACS2 output headers confirm narrow peak calling, no input control, single-end BAM mode and q-value threshold 0.05. Review `results/qc/multiqc_GRCh38.html` and the MACS2 peak headers before proceeding. H3K27me3 is not used in the existing downstream analysis (see Methods decisions).

If authorised original pipeline outputs already exist, they can be used without repeating this step. The downstream workflow uses `results/macs2/GRCh38-K562_H3K27ac_peaks.narrowPeak` and the corresponding H3K4me3 file, not the consensus/count-table peak summits.

## 2. Promoter integration

Use Python 3.11 and BEDTools in a downstream environment. See the software record. Run from the workspace root. Set `OMICS_REFERENCE_DIR` only if using a different reference directory.

```bash
# Example for a different reference location:
# export OMICS_REFERENCE_DIR=/path/to/authorised/course/reference/data
bash scripts/prepare_promoter_overlaps.sh
python scripts/make_gene_map.py
python scripts/score_ubtf.py
python scripts/score_histones.py
python scripts/integrate_data.py
```

The preparation script recreates the original AWK, header removal and BEDTools commands and adds input/overwrite and checksum checks. It is intended for a fresh workspace. All generated downstream files are written to `integration_UBTF/`.

## 3. Statistics and plots

```bash
python scripts/correlation_analysis.py
python scripts/multiple_regression.py
python scripts/ubtf_sensitivity_analysis.py
python scripts/plot_correlation_heatmap.py
python scripts/plot_scatterplots.py
```

The primary correlation uses raw scores and mean TPM with Spearman correlation. OLS models use log2(mean TPM + 1); the sensitivity script prints HC3-robust coefficient inference and nested-model R-squared summaries. Save its terminal output locally if needed. The heatmap uses the same correlation matrix and a dynamic gene count. Scatterplots use log10(1 + value) for display only. Outputs include integrated tables, correlation tables, regression summaries and PDF/PNG figures; these are not published here.

## Publication-copy changes and verification

Six Python scripts and the sample sheet are unchanged from the supplied source archive. Two scripts now accept the optional reference directory environment variable; the heatmap title now derives its sample count. The pipeline genome path is relative, and the shell script reconstructs previously interactive preprocessing commands. No statistical thresholds, models or scoring choices were changed. The original run and analyses are preserved separately. All nine Python scripts passed a synthetic-input smoke test (including mapping, integration, regression and plot generation); the shell script passed a Bash syntax check, and the YAML parsed successfully. BEDTools and seq2science were not executed in that test. The public copy is not a fully execution-validated clone of the original course project: access to the course files, compatible environments and a suitable compute system is required. The supplied scripts do not automatically install the software or fetch all inputs.

## Data availability

Public ENCODE reference data can be located by the accession above. Course-specific inputs and generated outputs remain local and should be obtained only through authorised course channels. No results or experimental files are distributed in this repository.
