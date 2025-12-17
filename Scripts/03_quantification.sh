#!/bin/bash

# ==============================================================================
# SCRIPT: 03_quantification.sh
# PURPOSE: Count reads per gene for Differential Expression Analysis
# ==============================================================================

# 1. Setup Directories
mkdir -p results/counts

# 2. Download Gene Annotation (GTF)
if [ ! -f "data/reference/annotation.gtf" ]; then
    echo "Downloading Gene Annotation (Ensembl 110)..."
    cd data/reference
    wget http://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz
    gunzip Homo_sapiens.GRCh38.110.gtf.gz
    mv Homo_sapiens.GRCh38.110.gtf annotation.gtf
    cd ../../
fi

# 3. Run featureCounts
echo "Counting reads..."
# -T 4: Threads
# -p: Paired-end
# -a: Annotation file
# -o: Output file
featureCounts -T 4 -p -a data/reference/annotation.gtf \
-o results/counts/gene_counts.txt \
results/alignment/*_sorted.bam

# 4. Clean the Count Matrix
# Extract GeneID and Counts (Columns 1, 7-12) for R analysis
cut -f1,7-12 results/counts/gene_counts.txt > results/counts/final_counts.txt

echo "Quantification Complete! Matrix saved to results/counts/final_counts.txt"
