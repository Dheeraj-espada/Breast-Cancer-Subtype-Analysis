#!/bin/bash

# ==============================================================================
# SCRIPT: 01_preprocessing.sh
# PURPOSE: Quality Control and Adapter Trimming for RNA-Seq Data
# AUTHOR: Dheeraj
# DATE: Dec 2025
# ==============================================================================

# 1. Setup Directories
mkdir -p data/raw_fastq
mkdir -p data/clean_fastq
mkdir -p results/fastqc_raw
mkdir -p results/fastqc_clean

echo "Starting Preprocessing Pipeline..."

# 2. Quality Control (Raw Data)
echo "Running FastQC on raw data..."
fastqc data/raw_fastq/*.fastq.gz -o results/fastqc_raw/

# 3. Trimming Adapters & Low Quality Bases (Trimmomatic)
# Note: Ensure TruSeq3-PE.fa is present in your working directory or adjust path
echo "Starting Trimmomatic..."

for file in data/raw_fastq/*_1.fastq.gz
do
    # Extract sample name (e.g., SRR925697)
    base=$(basename $file "_1.fastq.gz")
    echo "Processing sample: $base"

    trimmomatic PE -threads 4 \
    data/raw_fastq/${base}_1.fastq.gz data/raw_fastq/${base}_2.fastq.gz \
    data/clean_fastq/${base}_1_clean.fastq.gz data/clean_fastq/${base}_1_unpaired.fastq.gz \
    data/clean_fastq/${base}_2_clean.fastq.gz data/clean_fastq/${base}_2_unpaired.fastq.gz \
    ILLUMINACLIP:TruSeq3-PE.fa:2:30:10 \
    LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36
done

# 4. Quality Control (Clean Data)
echo "Running FastQC on clean data..."
fastqc data/clean_fastq/*_clean.fastq.gz -o results/fastqc_clean/

# 5. MultiQC Summary
echo "Generating MultiQC report..."
multiqc results/fastqc_clean/ -o results/multiqc_report

echo "Preprocessing Complete!"
