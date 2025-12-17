# Comparative Transcriptomic Analysis of Breast Cancer Subtypes

## 📌 Project Overview
This project performs a comprehensive RNA-Seq analysis to identify molecular drivers distinguishing **Aggressive (Basal-like)** from **Less Aggressive (Luminal)** breast cancer subtypes. Using public data from **GSE48213**, we identified key biomarkers and metabolic pathways that contribute to the aggressive nature of Triple-Negative Breast Cancer (TNBC).

![Volcano Plot](results/figures/volcano_plot.png)

## 🎯 Objectives
- **Identify Differentially Expressed Genes (DEGs)** between Basal and Luminal subtypes.
- **Discover Biomarkers** for potential therapeutic targeting.
- **Analyze Functional Pathways** enriched in aggressive tumor types.

## 🛠️ Tools & Technologies
- **SRA Toolkit:** Data acquisition
- **FastQC & MultiQC:** Quality control
- **Trimmomatic:** Adapter trimming
- **HISAT2:** Alignment to Reference Genome (GRCh38)
- **Subread (featureCounts):** Quantification
- **R (DESeq2, clusterProfiler):** Statistical Analysis & Visualization

## 🔍 Key Findings

### 1. Differential Expression Analysis
Identified significantly upregulated genes in the Aggressive subtype (Fold Change > 2, Padj < 0.05).
- **Top Upregulated Genes (Aggressive):** *CCL2* (Inflammation), *ABCC5* (Drug Resistance), *KRT6A* (Basal marker).
- **Top Downregulated Genes (Luminal):** *TFF1*, *ESR1*, *FOXA1* (Hormone Receptors).

### 2. Functional Pathway Enrichment
Gene Ontology (GO) analysis revealed that aggressive tumors are enriched in:
- **Nuclear Division & Chromosome Segregation:** Indicating high proliferation rates.
- **Extracellular Matrix Organization:** Suggesting increased invasive potential.

![Pathway Analysis](results/figures/pathway_enrichment.png)

### 3. Biomarker Discovery
A heatmap of the top 20 DEGs shows distinct clustering, validating these genes as reliable biomarkers for subtype classification.

![Biomarker Heatmap](results/figures/heatmap_biomarkers.png)

## 📂 Repository Structure
```text
├── scripts/           # Shell and R scripts for reproduction
├── results/           # Figures and CSV tables of significant genes
└── docs/              # QC Reports (MultiQC)

🚀 How to Reproduce
Clone the repo: git clone https://github.com/YourUsername/Breast-Cancer-Subtype-Analysis.git

Run preprocessing: bash scripts/01_preprocessing.sh

Run alignment: bash scripts/02_alignment.sh

Run R analysis: Rscript scripts/04_analysis.R

Author: Dheeraj | Date: Dec 2024
