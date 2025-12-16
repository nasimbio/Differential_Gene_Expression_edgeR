
# ------------------------------------------------------------------------------
# title: Differential Gene Expression Analysis by EdgeR
# Author: Nasim Rahmatpour
# Date: "2025-10-28"
# ------------------------------------------------------------------------------


#libraries
library(edgeR)
library(pheatmap)

#read the tables, keep the gene symbols as rownames,
#check.names check the column names to see if they are valid names
counts <- read.table(here("countTable.txt"), header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
design <- read.table(here("countTable.design.txt"), header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)

#make the symbol as row names
counts$SYMBOL <- as.character(counts$SYMBOL)
counts$SYMBOL <- make.unique(counts$SYMBOL)
rownames(counts) <- counts$SYMBOL

#prepare the matrix and design table for edgeR
counts <- counts[, -(1:2)] 
grp <- factor(design$SampleGroup)

#make the DGEList object and filter, in this comparison A set as reference and B as query
y <- DGEList(counts = counts, group = grp)
#keep the genes with counts per million more than 1 in at least 2 samples
keep <- rowSums(cpm(y) >= 1) >= 2
y <- y[keep, , keep.lib.sizes = FALSE]
y$samples$group <- grp

#normalization (TMM normaliztion), followed by dispersion estimation
y <- calcNormFactors(y)
y <- estimateDisp(y, verbose=T)
et <- exactTest(y)
results <- topTags(et, n = Inf)$table
head(results)

#save the top 10 up and down regulated genes based on FC
#most upregulated
results_desc <- results[order(-results$logFC), ]   
top10_up <- head(results_desc, 10)                             

#most downregulated
results_asc <- results[order(results$logFC), ]    
head(results_asc, 10)   
top10_down <- head(results_asc, 10)

#save the files
write.csv(top10_up,
          here("top10_logFC_upregulated.csv"),
          quote = FALSE, row.names = TRUE)

write.csv(top10_down,
          here("top10_logFC_downregulated.csv"),
          quote = FALSE, row.names = TRUE)


write.csv(results,
          here("edgeR_DEG_results.csv"),
          quote = FALSE, row.names = TRUE)

#heatmap visualization
#if the drop=TRUE, the results are vector if it's set to FALSE, the results are dataframe.
#Filter significant genes
filtered <- results[results$logFC >= 1 & results$FDR <= 0.01, , drop = FALSE]
if (nrow(filtered) == 0) stop("No genes pass logFC >= 1 & FDR <= 0.01")

# Normalize and z-score scaling for visualization 
lcpm <- cpm(y, log = TRUE, prior.count = 1, normalized.lib.sizes = TRUE)
mat <- lcpm[rownames(filtered), , drop = FALSE]
mat_scaled <- t(scale(t(mat)))

# Replace any all-zero rows that become NA after scaling
mat_scaled[is.na(mat_scaled)] <- 0

#get top100 genes for a better visualization, in descending order
top_genes <- head(rownames(filtered[order(-filtered$logFC), ]), 100)
mat_top <- mat_scaled[top_genes, , drop = FALSE]

#column annotation by group 
grp <- y$samples$group
ann_col <- data.frame(Group = grp)
rownames(ann_col) <- colnames(mat_scaled)

#group colors, make distinct color for each group, 70=intensity, 60=brightness
levs <- levels(grp)
group_cols <- setNames(
  hcl(seq(15, 375, length.out = length(levs) + 1), 70, 60)[1:length(levs)],
  levs
)
ann_colors <- list(Group = group_cols)

#Plot and save
pdf(here("DE_heatmap_logFC1_FDR_0.01_pheatmap.pdf"), width =10, height = 12)
pheatmap(
  mat_top,
  #100 is continious gradients or shades
  color = colorRampPalette(c("blue", "white", "red"))(100),
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  scale = "none",
  main = "DE genes (logFC >= 1, FDR <= 0.01)",
  fontsize_row = 8,
  fontsize_col = 10,
  border_color = NA,
  name = "Expression"        
)
dev.off()