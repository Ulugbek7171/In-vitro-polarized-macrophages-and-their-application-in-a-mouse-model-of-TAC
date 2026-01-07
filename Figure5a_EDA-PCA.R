
# Loading both data sets (F10116 and F10497);
counts2 <- read.csv("F10116_vx0191_raw_count.csv", row.names = 1)
counts1 <- read.csv("F10497_vx0218_raw_count.csv", row.names = 1)

# Check gene overlap
genes_common <- intersect(rownames(counts1), rownames(counts2))
length(genes_common)

# Subset both to shared genes only:
counts1 <- counts1[genes_common,]
counts2 <- counts2[genes_common,]

# Compare distribution of raw counts
library_size1 <- colSums(counts1)
library_size2 <- colSums(counts2)

# Next step is merging the data sets and running PCA pipeline again

# Combine them column-wise (assuming genes are aligned)
combined_counts <- cbind(counts1, counts2)
dim(combined_counts)
head(colnames(combined_counts))

# Create a combined group vector
group <- factor(c( 
  "BALBc_LVH", "BALBc_LVH", "BALBc_LVH",
  "BALBc_LV1", "BALBc_LV1", "BALBc_LV1", 
  "BALBc_LV8P", "BALBc_LV8P", "BALBc_LV8P", 
  "BALBc_LV8BM", "BALBc_LV8BM", "BALBc_LV8BM",
  "BALBc_LV16P", "BALBc_LV16P", "BALBc_LV16P", 
  "BALBc_LV16BM", "BALBc_LV16BM", "BALBc_LV16BM")) 

library(edgeR) 
# Create a DGEList object
dge <- DGEList(counts = combined_counts, group = group) 

# Filter lowly expressed genes
keep <- filterByExpr(dge)
dge <- dge[keep,, keep.lib.size = FALSE]

# Normalization (TMM)
dge <- calcNormFactors(dge)

# How many genes are kept
sum(keep)

# Log-CPM transformation
logCPM <- cpm(dge, log = TRUE, prior.count = 1)

# Run PCA
pca <- prcomp(t(logCPM), scale. = TRUE)

# Create a data frame for plotting
pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  sample = colnames(logCPM),
  group = group)

library(ggplot2)
library(dplyr)

# State mapping (shapes)
pca_df$state <- factor(dplyr::case_when(
  pca_df$group == "BALBc_LVH"   ~ "Healthy",
  pca_df$group == "BALBc_LV1"   ~ "Surgery",
  pca_df$group %in% c("BALBc_LV8P", "BALBc_LV8BM",
                      "BALBc_LV16P", "BALBc_LV16BM") ~ "Surgery + Treatment"
), levels = c("Healthy", "Surgery", "Surgery + Treatment"))

head(pca_df)

# Subgroup mapping
pca_df$subgroup <- pca_df$group  

# Plot
ggplot(pca_df, aes(PC1, PC2, shape = state, color = subgroup, size = subgroup)) +
  geom_point() +
  
  # Axes labels with explained variance
  xlab(paste0("PC1: ", round(summary(pca)$importance[2,1]*100, 1), "%")) +
  ylab(paste0("PC2: ", round(summary(pca)$importance[2,2]*100, 1), "%")) +
  
  ggtitle("") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "plain", hjust = 0.1),
    text = element_text(size = 14),
    axis.title.x = element_text(size = 16, face = "plain", hjust = 0.6,
                                margin = margin(t=6, b=5)),
    axis.title.y = element_text(size = 16, face = "plain",
                                margin = margin(r=0, l=5)),
    legend.title = element_text(size = 16, face = "plain"),
    legend.text = element_text(size = 12, margin = margin(r=25, l=0)),
    legend.box = "vertical",
    legend.box.just = "left"
  ) +
  
  # State legend (black shapes only)
  scale_shape_manual(
    name = "State",
    values = c("Healthy" = 17, "Surgery" = 18, "Surgery + Treatment" = 16),
    guide = guide_legend(override.aes = list(color = "grey40", 
                                             size = c("Healthy" = 5,
                                                      "Surgery" = 7,
                                                      "Surgery + Treatment" = 5.5)))
  ) +
  
  # Subgroup legend as color bars/squares
  scale_color_manual(
    name = "Samples",
    values = c(
      "BALBc_LVH"   = "cadetblue",
      "BALBc_LV1"   = "tomato",
      "BALBc_LV8P"  = "springgreen3",
      "BALBc_LV8BM" = "purple",
      "BALBc_LV16P" = "dodgerblue",
      "BALBc_LV16BM"= "orange"
    ),
    guide = guide_legend(
      override.aes = list(shape = 15, size = 6) # shape=15 = solid square
    )
  ) +
  
  # Size control (points in plot only, no size legend)
  scale_size_manual(
    values = c(
      "BALBc_LVH" = 5,
      "BALBc_LV1" = 7,
      "BALBc_LV8P" = 5.5,
      "BALBc_LV8BM" = 5.5,
      "BALBc_LV16P" = 5.5,
      "BALBc_LV16BM" = 5.5
    ),
    guide = "none"
  )

# Saving RData
save.image("EDA-PCA_F10116-F10497.RData")

# Session info
if (!requireNamespace("sessioninfo", quietly = TRUE)) install.packages("sessioninfo")
library(sessioninfo)
writeLines(capture.output(session_info()), "EDA-PCA_F10116-F10497_Session_info.txt")
