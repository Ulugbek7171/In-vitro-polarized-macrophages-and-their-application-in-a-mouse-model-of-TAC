# Install Bioconductor packages
if(!requireNamespace("BiocManager", quietly = TRUE)) { 
  install.packages("BiocManager")
}
BiocManager::install("clusterProfiler")
# Install CRAN packages
packages <- c("msigdbr", "fgsea", "ggplot2", "dplyr")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg)
}

# Load libraries of installed packages
library(msigdbr)
library(fgsea)
library(ggplot2)
library(dplyr)
library(edgeR)
library(clusterProfiler)
library(biomaRt)
library(pheatmap)

# Loading data set
counts <- read.csv("F10115_vx0191_raw_count.csv", row.names = 1)

# Define groups
group <- factor(c(rep("BALBc_BM", 3), rep("BALBc_B", 3)), levels = c("BALBc_BM", "BALBc_B"))

# DGEList, filtering, and normalization
dge <- DGEList(counts=counts, group=group)
keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes=FALSE]
dge <- calcNormFactors(dge)

# All genes after filtering & normalization
all_genes <- rownames(dge$counts)
cat("Total genes after filtering:", length(all_genes), "\n")

# Design matrix & dispersion estimation
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
dge <- estimateDisp(dge, design)
fit <- glmFit(dge, design)

# Contrast and test
cont <- makeContrasts(BALBc_BM_vs_BALBc_B = BALBc_BM - BALBc_B, levels = design)
lrt <- glmLRT(fit, contrast=cont[, "BALBc_BM_vs_BALBc_B"])

# Extract full DE table
deg_results <- topTags(lrt, n = Inf, sort.by = "none")$table
nrow(deg_results)

# Significant DEGs: FDR < 0.05 and |logFC| > 1
significant_degs <- deg_results[deg_results$FDR < 0.05 & abs(deg_results$logFC) > 1, ]
cat("Total significant DEGs (FDR < 0.05 & |logFC|>1):", nrow(significant_degs), "\n")

# Up- and down-regulated DEGs
up_deg <- deg_results[deg_results$FDR < 0.05 & deg_results$logFC > 1, ]
down_deg <- deg_results[deg_results$FDR < 0.05 & deg_results$logFC < -1, ]
cat("Up-regulated DEGs:", nrow(up_deg), "\n")
cat("Down-regulated DEGs:", nrow(down_deg), "\n")

# DEGs with FDR < 0.05 but low fold-change (|logFC| < 1)
low_fc_degs <- deg_results[deg_results$FDR < 0.05 & abs(deg_results$logFC) < 1, ]
cat("DEGs with FDR < 0.05 but low FC (|logFC| < 1):", nrow(low_fc_degs), "\n")

# View DEGs tables
View(significant_degs)
View(up_deg)
View(down_deg)
View(low_fc_degs)

# Create a ranked vector named by gene identifier
ranked_genes <- deg_results$logFC
names(ranked_genes) <- rownames(deg_results)
ranked_genes <- ranked_genes[!is.na(ranked_genes)]

# Break ties slightly
ranked_genes <- ranked_genes + rnorm(length(ranked_genes), mean = 0, sd = 1e-6)
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

# Determine the species of your data (e.g., "Mus musculus")
msigdbr_species() 

# Download a gene set collection, e.g., Hallmark (H) from MSigDB/See: https://www.gsea-msigdb.org/gsea/msigdb
m_df <- msigdbr(species = "Mus musculus", collection  = "H")

# Convert msigdbr data frame to a list of gene sets
hallmark_list <- m_df %>%
  split(x = .$gene_symbol, f = .$gs_name) 

# Quick check
head(m_df$gene_symbol)

# Connect to Ensembl
mart <- useEnsembl(biomart="genes", dataset="mmusculus_gene_ensembl")

# Map Ensembl IDs to gene symbols
ensembl_ids <- names(ranked_genes)
mapping <- getBM(attributes=c("ensembl_gene_id","mgi_symbol"),
                 filters="ensembl_gene_id",
                 values=ensembl_ids,
                 mart=mart)

# Keep only those with a symbol
mapping <- mapping[mapping$mgi_symbol != "", ]

# Replace ranked_genes names with symbols
ranked_genes_mapped <- ranked_genes[mapping$ensembl_gene_id]
names(ranked_genes_mapped) <- mapping$mgi_symbol

# Remove duplicates (keep max logFC)
ranked_genes_mapped <- tapply(ranked_genes_mapped, names(ranked_genes_mapped), max)
ranked_genes_mapped <- sort(ranked_genes_mapped, decreasing = TRUE)

# Run GSEA using fgseaMultilevel (no nperm)
fgsea_res <- fgsea(pathways = hallmark_list,
                   stats = ranked_genes_mapped,
                   minSize = 15,
                   maxSize = 500,
                   nPermSimple = 10000)

# Remove pathways with NA padj
fgsea_res_clean <- fgsea_res[!is.na(fgsea_res$padj), ]

# Significant pathways
sig_pathways <- fgsea_res_clean %>% filter(padj < 0.05)

# Dotplot of all pathways
ggplot(fgsea_res_clean, 
       aes(x = NES, y = reorder(pathway, NES), 
           size = -log10(padj), color = padj < 0.05)) +
  geom_point() +
  scale_color_manual(
    values = c("TRUE"="salmon", "FALSE"="steelblue"),
    labels = c("Not significant", "Significant"),
    guide = guide_legend(
      override.aes = list(shape = 15, size = 6) # square bars, bigger
    )
  ) +
  scale_size_continuous(name = "-log10(FDR)") +
  geom_vline(xintercept = 0, linetype="dashed", color="gray40") +
  labs(y = "Hallmark Pathway", x = "Normalized Enrichment Score (NES)",
       title = "",
       color = "FDR < 0.05") +
  theme_minimal(base_size = 10) +
  scale_y_discrete(expand = expansion(mult = c(0.03, 0.05))) +
  annotate("text", x = 1, y = length(fgsea_res_clean$pathway) + 0.5, 
           label = "Enriched in BMNC-Mφ", color="black") +
  annotate("text", x = -1, y = length(fgsea_res_clean$pathway) + 0.5, 
           label = "Enriched in BMNC", color="black")

# Saving RData
save.image("Hallmark_F10115.RData")
# Session info
if (!requireNamespace("sessioninfo", quietly = TRUE)) install.packages("sessioninfo")
library(sessioninfo)
writeLines(capture.output(session_info()), "GSEA-Hallmark_F10115_Session_info.txt")
