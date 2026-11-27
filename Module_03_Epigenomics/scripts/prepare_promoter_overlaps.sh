#!/usr/bin/env bash
# Reconstruct the original promoter and peak-overlap commands.
# Run from the analysis project root, not from scripts/.
set -euo pipefail
ref="${OMICS_REFERENCE_DIR:-/scratch/Omics_in_practice/data}"
mkdir -p integration_UBTF
# Refuse to overwrite any existing intermediate files.
for f in promoters_2kb.bed UBTF.bed UBTF_promoter_overlap.tsv H3K27ac_promoter_overlap.tsv H3K4me3_promoter_overlap.tsv; do
    if [[ -e "integration_UBTF/$f" ]]; then
        echo "Existing output: integration_UBTF/$f; use a fresh working directory." >&2
        exit 1
    fi
done
# Confirm the required inputs exist before writing outputs.
for f in "$ref/TSS_genes/hg38_TSS_v50.bed" "$ref/TFOI_beds_9_column/UBTF_ENCFF957YRA.bed" results/macs2/GRCh38-K562_H3K27ac_peaks.narrowPeak results/macs2/GRCh38-K562_H3K4me3_peaks.narrowPeak; do
    [[ -s "$f" ]] || { echo "Missing or empty input: $f" >&2; exit 1; }
done
command -v bedtools >/dev/null
# Expand TSS intervals by 2 kb on either side; clip negative starts.
awk 'BEGIN{OFS="\t"} {start=$2-2000; if(start<0) start=0; print $1,start,$3+2000,$4}' \
    "$ref/TSS_genes/hg38_TSS_v50.bed" > integration_UBTF/promoters_2kb.bed
# The course-provided UBTF file has a track header; remove that one line.
tail -n +2 "$ref/TFOI_beds_9_column/UBTF_ENCFF957YRA.bed" > integration_UBTF/UBTF.bed
# Validate identity against the published ENCODE uncompressed content checksum.
# The Python fallback is portable across macOS and Linux.
python - <<'PYTHON'
import hashlib
from pathlib import Path
p = Path("integration_UBTF/UBTF.bed")
assert hashlib.md5(p.read_bytes()).hexdigest() == "be3be93e36efe72ef426541c21221572", "UBTF BED differs from the verified ENCODE file"
PYTHON
bedtools intersect -wa -wb -a integration_UBTF/promoters_2kb.bed -b integration_UBTF/UBTF.bed > integration_UBTF/UBTF_promoter_overlap.tsv
for mark in H3K27ac H3K4me3; do
    bedtools intersect -wa -wb -a integration_UBTF/promoters_2kb.bed \
        -b "results/macs2/GRCh38-K562_${mark}_peaks.narrowPeak" \
        > "integration_UBTF/${mark}_promoter_overlap.tsv"
done
