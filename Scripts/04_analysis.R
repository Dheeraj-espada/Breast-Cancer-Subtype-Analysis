# ==============================================================================
# SCRIPT: 04_analysis.R
# PURPOSE: Differential Expression, Pathway Analysis & Biomarker Discovery
# AUTHOR: Dheeraj
# ==============================================================================

# 1. SETUP & LIBRARIES
# --------------------
# Install packages if missing
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
packages <- c("DESeq2", "ggplot2", "EnhancedVolcano", "pheatmap", 
              "clusterProfiler", "org.Hs.eg.db", "enrichplot", "AnnotationDbi")

# Load libraries
lapply(packages, library, character.only = TRUE)

# 2. LOAD DATA
# --------------------
# Note: Ensure working directory is set to project root
count_data <- read.table("results/counts/final_counts.txt", header=TRUE, row.names=1)
col_data   <- read.csv("metadata.csv", row.names=1, stringsAsFactors=FALSE)

# 3. DATA PRE-PROCESSING
# --------------------
# Clean column names (Remove "results.alignment." etc.)
colnames(count_data) <- gsub("results.alignment.", "", colnames(count_data))
colnames(count_data) <- gsub("_sorted.bam", "", colnames(count_data))

# Group Subtypes: Combine "Basal" & "Claudin-low" -> "Aggressive"
col_data$condition <- ifelse(col_data$subtype %in% c("Basal", "Claudin-low"), 
                             "Aggressive", 
                             "Control")
col_data$condition <- factor(col_data$condition, levels = c("Control", "Aggressive"))

# Ensure sample matching
count_data <- count_data[, rownames(col_data)]

# 4. DIFFERENTIAL EXPRESSION ANALYSIS (DESeq2)
# --------------------
dds <- DESeqDataSetFromMatrix(countData = count_data, colData = col_data, design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast=c("condition", "Aggressive", "Control"))

# Filter Significant Genes (Padj < 0.05 & Log2FC > 1)
sig_genes <- subset(res, padj < 0.05 & abs(log2FoldChange) > 1)
sig_genes_sorted <- sig_genes[order(sig_genes$padj), ]

# 5. ANNOTATION (Map IDs to Gene Symbols)
# --------------------
res_annotated <- as.data.frame(sig_genes_sorted)
res_annotated$gene_symbol <- mapIds(org.Hs.eg.db, keys = rownames(res_annotated), 
                                    column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
res_annotated$description <- mapIds(org.Hs.eg.db, keys = rownames(res_annotated), 
                                    column = "GENENAME", keytype = "ENSEMBL", multiVals = "first")

# Save Results
write.csv(res_annotated, "results/tables/significant_DEGs_annotated.csv")

# 6. VISUALIZATION: VOLCANO PLOT
# --------------------
# Prepare labels (Use Symbol if available, else Ensembl ID)
res_annotated$plot_label <- ifelse(is.na(res_annotated$gene_symbol), rownames(res_annotated), res_annotated$gene_symbol)

volcano_plot <- EnhancedVolcano(res_annotated,
    lab = res_annotated$plot_label,
    x = 'log2FoldChange',
    y = 'padj',
    title = 'Aggressive vs. Luminal Breast Cancer',
    pCutoff = 0.05,
    FCcutoff = 1.0,
    pointSize = 3.0,
    labSize = 5.0,
    col = c('grey30', 'forestgreen', 'royalblue', 'red2'),
    legendPosition = 'right')

ggsave("results/figures/volcano_plot.png", plot=volcano_plot, width=10, height=8)

# 7. FUNCTIONAL PATHWAY ENRICHMENT (GO)
# --------------------
# Prepare gene list for clusterProfiler
ids <- bitr(rownames(res_annotated), fromType="ENSEMBL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
dedup_ids <- ids[!duplicated(ids$ENSEMBL), ]
df_merge <- merge(res_annotated, dedup_ids, by.x="row.names", by.y="ENSEMBL")
gene_list <- df_merge$log2FoldChange
names(gene_list) <- df_merge$ENTREZID
gene_list <- sort(gene_list, decreasing = TRUE)

# Run GO Enrichment
go_enrich <- enrichGO(gene = names(gene_list), OrgDb = org.Hs.eg.db, ont = "BP", 
                      pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)

# Plot & Save
dot_plot <- dotplot(go_enrich, showCategory=15) + ggtitle("Enriched Biological Processes")
ggsave("results/figures/pathway_enrichment.png", plot=dot_plot, width=10, height=8)

# 8. BIOMARKER DISCOVERY (HEATMAP)
# --------------------
# Select Top 10 Upregulated & Top 10 Downregulated
top_genes <- c(head(rownames(res_annotated[order(res_annotated$log2FoldChange, decreasing=TRUE), ]), 10),
               head(rownames(res_annotated[order(res_annotated$log2FoldChange, decreasing=FALSE), ]), 10))

# Extract Counts & Normalize
norm_counts <- counts(dds, normalized=TRUE)
heatmap_data <- norm_counts[top_genes, ]

# Map Row Names to Symbols
heatmap_symbols <- mapIds(org.Hs.eg.db, keys=rownames(heatmap_data), column="SYMBOL", keytype="ENSEMBL", multiVals="first")
rownames(heatmap_data) <- ifelse(is.na(heatmap_symbols), rownames(heatmap_data), heatmap_symbols)

# Plot Heatmap
png("results/figures/heatmap_biomarkers.png", width=800, height=800)
pheatmap(heatmap_data, scale="row", cluster_rows=FALSE, cluster_cols=TRUE, 
         main="Top 20 Biomarkers", color = colorRampPalette(c("navy", "white", "firebrick3"))(50))
dev.off()

print("Analysis Complete! Check results/ folder.")
