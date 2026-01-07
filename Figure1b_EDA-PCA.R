
# Loading data set (F10115);
counts <- read.csv("F10115_vx0191_raw_count.csv", row.names = 1)

# Compare distribution of raw counts
library_size <- colSums(counts)

# Create a combined group vector
group <- factor(c("BALBc_BM", "BALBc_BM", "BALBc_BM", 
                  "BALBc_B", "BALBc_B", "BALBc_B"))

# Installation of edgeR
library(edgeR)

# Create a DGEList object
dge <- DGEList(counts = counts, group = group) 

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

# Visualization of PCA
pca_df <- as.data.frame(pca$x)
pca_df$group <- group

# Installation of ggplot
install.packages("ggplot2")
library(ggplot2)

# Creating a plot using ggplot
ggplot(pca_df, aes(PC1, PC2, color = group, shape = group, size = group)) + 
  geom_point() +
  
  # Axes labels with explained variance
  xlab(paste0("PC1: ", round(summary(pca)$importance[2,1]*100, 1), "%")) +
  ylab(paste0("PC2: ", round(summary(pca)$importance[2,2]*100, 1), "%")) +
  
  # Custom main title
  ggtitle("") +
  
  # Minimal theme with font/size tweaks
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.1),
    text = element_text(size = 14),
    axis.title.x = element_text(size = 16, face = "plain", hjust = 0.6, margin = margin(t=6, b=5)),
    axis.title.y = element_text(size = 16, face = "plain", margin = margin(r=0, l=5)),
    legend.title = element_text(size = 16, face = "plain"),
    legend.text = element_text(size = 12, margin = margin(r=25, l=0))
  ) +
  
  # Capitalize legend title
  labs(color = "Samples", shape = "Samples", size= "Samples") + 
  scale_shape_manual(values = c(
    "BALBc_B" = 16,  # filled circle
    "BALBc_BM" = 16   # filled triangle
  )) +
  
  # Customize sizes
  scale_size_manual(values = c(
    "BALBc_B" = 6,
    "BALBc_BM" = 6
  )) +
  
  # Customize colors
  scale_color_manual(values = c(
    "BALBc_B" = "salmon2",
    "BALBc_BM" = "cadetblue"   
  ))

# Saving everything
save.image("EDA-PCA_F10115.RData")

if (!requireNamespace("sessioninfo", quietly = TRUE)) install.packages("sessioninfo")
library(sessioninfo)
writeLines(capture.output(session_info()), "EDA-PCA_F10115_Session_info.txt")


