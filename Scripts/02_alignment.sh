#!/bin/bash

# ==============================================================================
# SCRIPT: 02_alignment.sh
# PURPOSE: Align clean reads to Human Reference Genome (GRCh38)
# ==============================================================================

# 1. Setup Directories
mkdir -p data/reference
mkdir -p results/alignment

# 2. Download Reference Genome (If not already present)
if [ ! -d "data/reference/grch38" ]; then
    echo "Downloading Reference Genome Index..."
    cd data/reference
    wget https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz
    tar -xvf grch38_genome.tar.gz
    cd ../../
fi

# 3. Alignment Loop (HISAT2)
echo "Starting Alignment..."

for file in data/clean_fastq/*_1_clean.fastq.gz
do
    base=$(basename $file "_1_clean.fastq.gz")
    echo "Aligning sample: $base"

    # Align and Pipe directly to BAM conversion to save space
    hisat2 -p 4 -x data/reference/grch38/genome \
    -1 data/clean_fastq/${base}_1_clean.fastq.gz \
    -2 data/clean_fastq/${base}_2_clean.fastq.gz \
    | samtools sort -o results/alignment/${base}_sorted.bam

    # Index the BAM file
    samtools index results/alignment/${base}_sorted.bam
done

echo "Alignment Complete!"
