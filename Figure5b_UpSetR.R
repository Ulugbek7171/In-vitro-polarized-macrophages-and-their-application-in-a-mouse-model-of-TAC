# Load libraries
library(edgeR)
library(UpSetR)
library(grid)

# Load datasets
counts1 <- read.csv("F10497_vx0218_raw_count.csv", row.names = 1)
counts2 <- read.csv("F10116_vx0191_raw_count.csv", row.names = 1)

# Combine counts
counts_combined <- cbind(counts1, counts2)

# Define groups
group <- factor(c(
  rep("BALBc_LVH", 3), rep("BALBc_LV1", 3),
  rep("BALBc_LV8P", 3), rep("BALBc_LV8BM", 3),
  rep("BALBc_LV16P", 3), rep("BALBc_LV16BM", 3)),
  levels = c("BALBc_LVH", "BALBc_LV1", "BALBc_LV8P", 
             "BALBc_LV8BM", "BALBc_LV16P", "BALBc_LV16BM"))

# DGEList, filtering, and normalization
dge <- DGEList(counts=counts_combined, group=group)
keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes=FALSE]
dge <- calcNormFactors(dge)

# Design matrix & dispersion estimation
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
dge <- estimateDisp(dge, design)
fit_l <- glmFit(dge, design)

# all levels
levs <- levels(group)

# all pairwise combinations
pairs <- combn(levs, 2, simplify = FALSE)

# assume levs and pairs already defined:
contrast_strings <- vapply(pairs, function(p) paste0(p[2], " - ", p[1]), character(1))

# create contrast matrix with clean names
cont_all <- makeContrasts(contrasts = contrast_strings, levels = design)
colnames(cont_all) <- contrast_strings

# check names
colnames(cont_all)

# loop over all contrasts
lrt_list_all <- lapply(colnames(cont_all), 
                       function(x) glmLRT(fit_l, contrast = cont_all[, x]))
names(lrt_list_all) <- colnames(cont_all)

# All DEGs (abs(logFC) >= 1 & FDR <= 0.05)
deg_lists_all <- lapply(lrt_list_all, function(res) {
  tt <- topTags(res, n = Inf)$table
  rownames(tt)[ tt$FDR <= 0.05 & abs(tt$logFC) >= 1 ]
})
names(deg_lists_all) <- names(lrt_list_all)

# Upregulated only
deg_lists_up <- lapply(lrt_list_all, function(res) {
  tt <- topTags(res, n = Inf)$table
  rownames(tt)[ tt$FDR <= 0.05 & tt$logFC >= 1 ]
})
names(deg_lists_up) <- names(lrt_list_all)

# Downregulated only
deg_lists_down <- lapply(lrt_list_all, function(res) {
  tt <- topTags(res, n = Inf)$table
  rownames(tt)[ tt$FDR <= 0.05 & tt$logFC <= -1 ]
})
names(deg_lists_down) <- names(lrt_list_all)

# Quick sanity check: how many DEGs per contrast
sapply(deg_lists_all, length)
sapply(deg_lists_up, length)
sapply(deg_lists_down, length)

# Choose which DEG list to visualize
deg_sets <- deg_lists_all 

# Pick the contrasts you want (manually specify names)
selected_contrasts <- c(
  "BALBc_LV1 - BALBc_LVH",
  "BALBc_LV8BM - BALBc_LVH",
  "BALBc_LV16BM - BALBc_LVH",
  "BALBc_LV8BM - BALBc_LV1",
  "BALBc_LV16BM - BALBc_LV1",
  "BALBc_LV16BM - BALBc_LV8BM"
)

# Subset the DEG sets to only these contrasts
deg_sets_subset <- deg_sets[selected_contrasts]

# Define a vector of colors, one per set (same order as selected_contrasts)
set_colors <- c("tomato", "dodgerblue",  "springgreen3", "orange", "purple", "orange")

# Plot UpSetR
UpSetR::upset(
  membership,
  nsets = length(deg_sets_subset),
  nintersects = NA,               # show all intersections
  order.by = "freq",
  sets.bar.color = set_colors,
  main.bar.color = "navy",
  mainbar.y.label = "Intersection size",
  sets.x.label = "Genes per contrast",
  text.scale = c(1.6, 1.6, 1.2, 1.4, 1, 1.2),
  mb.ratio = c(0.65, 0.35)
)

# Get all unique DEGs across all contrasts
all_unique <- unique(unlist(deg_lists_all))
counts_deg_all <- dge$counts[all_unique, ]
metadata_all <- data.frame(
  sample = colnames(counts_deg_all),
  group = group)

# Collect all unique genes across selected contrasts
all_unique_selected <- unique(unlist(deg_sets_subset))
counts_deg_selected <- dge$counts[all_unique_selected, ]
metadata_selected <- data.frame(
  sample = colnames(counts_deg_selected),
  group = group)
