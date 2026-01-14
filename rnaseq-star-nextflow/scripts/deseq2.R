args <- commandArgs(trailingOnly = TRUE)
count_file <- args[1]
meta_file  <- args[2]
 
suppressMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})
 
# ---------------------------
# Load data
# ---------------------------
counts <- read.table(count_file, header=TRUE, row.names=1, check.names=FALSE)
meta   <- read.table(meta_file, header=TRUE, row.names=1)

 
# Remove annotation columns from featureCounts
counts <- counts[, -(1:5)]
 
# FIX column names (strip STAR suffix)
colnames(counts) <- gsub("_Aligned.sortedByCoord.out.bam", "", colnames(counts))
 

# Ensure column order matches
counts <- counts[, rownames(meta)]
 
# ---------------------------
# Create DESeq object
# ---------------------------
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = meta,
  design    = ~ condition
)
 
# Remove zero-count genes
dds <- dds[rowSums(counts(dds)) > 1, ]
 
dds <- DESeq(dds)
 
# ---------------------------
# Results
# ---------------------------
res <- results(dds)
res <- res[order(res$padj), ]
 
write.csv(as.data.frame(res), "deseq2_results.csv")
 
# ---------------------------
# Normalized counts
# ---------------------------
norm_counts <- counts(dds, normalized=TRUE)
write.csv(norm_counts, "normalized_counts.csv")
 
# ---------------------------
# PCA plot
# ---------------------------
vsd <- vst(dds, blind=FALSE)
pca <- plotPCA(vsd, intgroup="condition", returnData=TRUE)
 
p <- ggplot(pca, aes(PC1, PC2, color=condition)) +
  geom_point(size=4) +
  theme_minimal() +
  ggtitle("PCA – RNA-seq")
 
ggsave("PCA_plot.png", p, width=6, height=5)
 
# ---------------------------
# Volcano plot
# ---------------------------
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
 
res_df$significant <- ifelse(
  !is.na(res_df$padj) & res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1,
  "Yes", "No"
)
 
v <- ggplot(res_df, aes(log2FoldChange, -log10(padj))) +
  geom_point(aes(color=significant), alpha=0.6) +
  scale_color_manual(values=c("grey","red")) +
  theme_minimal() +
  ggtitle("Volcano Plot")
 
ggsave("Volcano_plot.png", v, width=6, height=5)
