
install.packages("BiocManager")
BiocManager::install("EnhancedVolcano")
library(EnhancedVolcano)
library(edgeR)
counts <- read.csv("F10115_vx0191_raw_count.csv", row.names = 1)
group <- factor(c(2,2,2,1,1,1))
dge <- DGEList(counts=counts, group=group)
keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes=FALSE]
dge <- calcNormFactors(dge)
design <- model.matrix(~group)
dge <- estimateDisp(dge, design)
fit_l <- glmFit(dge, design)
lrt <- glmLRT(fit_l, coef = 2)
results_l <- decideTests(lrt, p.value = 0.05, adjust.method  = "BH", lfc = 1)
summary(results_l)
lrt_tab <- topTags(lrt, n = Inf)$table
up_lrt <- sum(lrt_tab$logFC > 1 & lrt_tab$FDR < 0.05)
down_lrt <- sum(lrt_tab$logFC < -1 & lrt_tab$FDR < 0.05)
total_lrt <- nrow(lrt_tab)
# Mapping gene symbols
etalon <- read.csv("Musmusculus_ENS_Gene_etalon.csv", stringsAsFactors = FALSE)
colnames(etalon)[1:2] <- c("ENSEMBL_ID", "Gene_Symbol")
# Replace FDR == 0 with smallest non-zero FDR
lrt_tab$FDR[lrt_tab$FDR == 0] <- min(lrt_tab$FDR[lrt_tab$FDR > 0]) * 1e-1
# Map gene symbols for plotting, fill missing with rawnames
lrt_tab$Gene_Symbol <- etalon$Gene_Symbol[match(rownames(lrt_tab), etalon$ENSEMBL_ID)]
lrt_tab$Gene_Symbol[is.na(lrt_tab$Gene_Symbol) | lrt_tab$Gene_Symbol == ""] <- 
  rownames(lrt_tab)[is.na(lrt_tab$Gene_Symbol) | lrt_tab$Gene_Symbol == ""]
# Define genes of interest to highlight in plots
plot_genes <- c("Retnla", "Spp1", "Trem2", 
                       "Arg1", "Lgals3", "Fabp5", "Igf1", "Gdf15")
# Volcano plot
EnhancedVolcano(lrt_tab, 
                lab = lrt_tab$Gene_Symbol,   # <-- symbols instead of ENS IDs
                selectLab = lrt_tab,   # highlight chosen ones
                x = 'logFC',
                y = 'FDR',
                pCutoff = 0.05,
                FCcutoff = 1,
                pointSize = 3.0,
                labSize = 5.0, # font size of all labels
                drawConnectors = TRUE,
                col = c('grey30', 'forestgreen', 'royalblue', 'red'),
                title = "",
                subtitle = paste0("Up: ", formatC(up_lrt, format="d", big.mark=","), 
                                  "; Down: ", formatC(down_lrt, format="d", big.mark=","), 
                                  "; Total: ", formatC(total_lrt, format="d", big.mark=",")),
                ylim = c(0, 350)) # the end
