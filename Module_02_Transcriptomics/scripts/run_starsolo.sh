#!/bin/bash

# Run from the BRB-seq working directory, with authorised local inputs.
# Set these variables to paths on your own system before running.
set -e
: "${GENOME_DIR:?Set GENOME_DIR to the existing GRCh38 STAR index}"
: "${FASTQ_R2:?Set FASTQ_R2 to the cDNA read file}"
: "${FASTQ_R1:?Set FASTQ_R1 to the barcode/UMI read file}"
STAR_BIN=${STAR_BIN:-STAR}
mkdir -p results/starsolo

"$STAR_BIN" \
  --runMode alignReads \
  --outSAMmapqUnique 60 \
  --runThreadN 8 \
  --outSAMunmapped Within \
  --soloStrand Forward \
  --quantMode GeneCounts \
  --outBAMsortingThreadN 8 \
  --genomeDir "$GENOME_DIR" \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 \
  --soloCBlen 14 \
  --soloUMIstart 15 \
  --soloUMIlen 14 \
  --soloUMIdedup NoDedup 1MM_Directional \
  --soloCellFilter None \
  --soloCBwhitelist barcodes.txt \
  --soloBarcodeReadLength 0 \
  --soloFeatures Gene \
  --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
  --outFilterMultimapNmax 1 \
  --readFilesCommand zcat \
  --outSAMtype BAM SortedByCoordinate \
  --outFileNamePrefix results/starsolo/ \
  --readFilesIn \
    "$FASTQ_R2" \
    "$FASTQ_R1"
