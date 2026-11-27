# Software versions

## Original seq2science run

Versions recorded from the course pipeline environment and report/headers:

| Tool | Version |
|---|---|
| seq2science | 1.2.6 |
| Python (pipeline environment) | 3.10.22 |
| snakemake-minimal | 7.25.0 |
| fastp | 0.23.2 |
| genomepy | 0.16.4 |
| BWA-MEM | 0.7.17 |
| Picard | 3.0.0 |
| SAMtools | 1.16 |
| MACS2 | 2.2.7.1 (exact peak-file header; pipeline report lists 2.2.7) |
| khmer | 3.0 |
| GimmeMotifs | 0.18.4 |
| featureCounts | 1.6.4 |
| deepTools | 3.5.1 |
| MultiQC | 1.14 |

ChIPseeker version was not recovered. A full portable dependency lockfile is not included; use a compatible installation of the historical seq2science workflow and its tool environments.

## Downstream integration environment

Versions observed in the original downstream Conda environment on 27 November 2026:

| Tool/package | Version |
|---|---|
| Python | 3.11.18 |
| BEDTools | 2.31.1 |
| pandas | 3.1.1 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
| statsmodels | 0.15.0 |
| matplotlib | 3.11.2 |
| seaborn | 0.13.2 |

The original environment creation requested Python 3.11, BEDTools, pandas, SciPy, matplotlib, seaborn and statsmodels. The observed versions are a record, not a tested platform-independent lockfile. Use the existing environment where available. Reference assembly: GRCh38; gene annotation and TSS reference: GENCODE v50.
