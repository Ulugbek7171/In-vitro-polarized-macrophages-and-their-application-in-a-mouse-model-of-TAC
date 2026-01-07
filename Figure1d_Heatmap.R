# Load libraries
library(edgeR)
library(pheatmap)

# Load data set
counts <- read.csv("F10115_vx0191_raw_count.csv", row.names = 1)

# Define groups
group <- factor(c(rep("BALBc_BM", 3), 
                  rep("BALBc_B", 3)), 
                levels = c("BALBc_BM", "BALBc_B"))

# DGEList, filtering, and normalization
dge <- DGEList(counts=counts, group=group)
keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes=FALSE]
dge <- calcNormFactors(dge)

# Design matrix & dispersion estimation
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
dge <- estimateDisp(dge, design)
fit <- glmFit(dge, design)

# Contrast and test
cont <- makeContrasts(BALBc_BM_vs_BALBc_B = BALBc_BM - BALBc_B, levels = design)
lrt <- glmLRT(fit, contrast=cont[, "BALBc_BM_vs_BALBc_B"])
deg_results <- topTags(lrt, n=Inf)$table
results <- decideTests(lrt, p.value = 0.05, adjust.method = "BH", lfc = 1)
summary(results)
# Select significantly UP-regulated genes with strong effect size
all_degs <- rownames(deg_results[deg_results$FDR < 0.05, ])
up_degs <- rownames(deg_results[deg_results$FDR < 0.05 & deg_results$logFC > 1, ])
down_degs <- rownames(deg_results[deg_results$FDR < 0.05 & deg_results$logFC < -1, ])

deg_results_sig <- deg_results[up_degs, ]
deg_results_sig <- deg_results_sig[order(-deg_results_sig$logFC), ] # Sort by logFC
genes_plot <- rownames(head(deg_results_sig, 100)) # Top DEG number

# Get normalized logCPM and z-score
logCPM <- cpm(dge, log=TRUE, prior.count=1)
mat_sub <- logCPM[genes_plot, , drop=FALSE]
mat_z <- t(scale(t(mat_sub))) # row z-score

# Map gene symbols
etalon <- read.csv("Musmusculus_ENS_Gene_etalon.csv", stringsAsFactors = FALSE)
colnames(etalon)[1:2] <- c("ENSEMBL_ID", "Gene_Symbol")

gene_symbols <- etalon$Gene_Symbol[match(rownames(mat_z), etalon$ENSEMBL_ID)]
gene_symbols[is.na(gene_symbols) | gene_symbols == ""] <- rownames(mat_z) # Use ENSEMBL ID if symbol is missing

# Sample annotation
annotation_col <- data.frame(Samples = group)
rownames(annotation_col) <- colnames(mat_z)

# The clustering will be stable because 'genes_plot' never changes.
head(annotation_col)

#Define colors for each annotation variable
ann_colors <- list(
  Samples = c(BALBc_B = "salmon2", BALBc_BM = "cadetblue")
)
pheatmap(mat_z,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         show_rownames = TRUE,
         annotation_col = annotation_col,
         # annotation_row = annotation_row, # Removed unless you pre-define clusters for this specific set
         labels_row = gene_symbols,
         cellwidth = 25,
         cellheight = 10,
         fontsize = 10,
         border_color = "grey40",
         annotation_colors = ann_colors,
         main = "" # Add a descriptive title
)
