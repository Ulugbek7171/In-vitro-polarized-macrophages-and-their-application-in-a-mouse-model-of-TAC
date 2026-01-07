
# Load libraries
if(!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")  # original preserved
if (!requireNamespace("edgeR", quietly = TRUE)) BiocManager::install("edgeR")        # original preserved
if (!requireNamespace("clusterProfiler", quietly = TRUE)) BiocManager::install("clusterProfiler")  # fixed/improved: added for safety
if (!requireNamespace("enrichplot", quietly = TRUE)) BiocManager::install("enrichplot")              # fixed/improved
if (!requireNamespace("org.Mm.eg.db", quietly = TRUE)) BiocManager::install("org.Mm.eg.db")          # original preserved
if(!requireNamespace("pheatmap", quietly = TRUE)) install.packages("pheatmap")                       # fixed/improved
if(!requireNamespace("tidytext", quietly = TRUE)) install.packages("tidytext")                        # original preserved
if(!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")                          # original preserved
if(!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")                              # original preserved
if(!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")                        # original preserved

library(edgeR)              # original preserved
library(clusterProfiler)    # original preserved
library(enrichplot)         # original preserved
library(org.Mm.eg.db)       # original preserved
library(pheatmap)           # fixed/improved
library(tidytext)           # original preserved
library(ggplot2)            # original preserved
library(dplyr)              # original preserved
library(openxlsx)           # original preserved

# -------------------------------
# Read counts CSV files
# -------------------------------
counts1 <- read.csv("F10497_vx0218_raw_count.csv", row.names = 1, check.names = FALSE)  # fixed/improved: added check.names=FALSE
counts2 <- read.csv("F10116_vx0191_raw_count.csv", row.names = 1, check.names = FALSE)  # fixed/improved

# -------------------------------
# Combine counts safely
# -------------------------------
counts_combined <- merge(counts1, counts2, by="row.names", all=TRUE)  # fixed/improved: safer than cbind
rownames(counts_combined) <- counts_combined$Row.names  # fixed/improved
counts_combined$Row.names <- NULL  # fixed/improved

# -------------------------------
# Define groups
# -------------------------------
group <- factor(c(
  rep("BALBc_LVH", 3), rep("BALBc_LV1", 3),
  rep("BALBc_LV8P", 3), rep("BALBc_LV8BM", 3),
  rep("BALBc_LV16P", 3), rep("BALBc_LV16BM", 3)),
  levels = c("BALBc_LVH", "BALBc_LV1", "BALBc_LV8P", 
             "BALBc_LV8BM", "BALBc_LV16P", "BALBc_LV16BM"))  # original preserved

if(length(group) != ncol(counts_combined)) stop("Group vector length does not match number of columns in counts")  # fixed/improved: safeguard

# -------------------------------
# DGEList, filtering, normalization
# -------------------------------
dge <- DGEList(counts = counts_combined, group = group)  # original preserved
keep <- filterByExpr(dge)  # original preserved
dge <- dge[keep, , keep.lib.sizes=FALSE]  # original preserved
dge <- calcNormFactors(dge)  # original preserved

# -------------------------------
# Design matrix & dispersion
# -------------------------------
design <- model.matrix(~0 + group)  # original preserved
colnames(design) <- levels(group)   # original preserved
dge <- estimateDisp(dge, design)    # original preserved
fit <- glmFit(dge, design)          # original preserved

# -------------------------------
# Create all pairwise contrasts
# -------------------------------
levs <- levels(group)  # original preserved
pairs <- combn(levs, 2, simplify = FALSE)  # original preserved
contrast_strings <- vapply(pairs, function(p) paste0(p[2], " - ", p[1]), character(1))  # original preserved

if(!all(unlist(pairs) %in% colnames(design))) stop("Some contrast groups are missing in design matrix")  # fixed/improved: safeguard

cont_all <- makeContrasts(contrasts = contrast_strings, levels = design)  # original preserved
colnames(cont_all) <- contrast_strings  # original preserved

# -------------------------------
# Differential expression analysis
# -------------------------------
lrt_list_all <- lapply(colnames(cont_all), function(x) glmLRT(fit, contrast = cont_all[, x]))  # original preserved
names(lrt_list_all) <- colnames(cont_all)  # original preserved

deg_lists_all <- lapply(lrt_list_all, function(res) {
  tt <- topTags(res, n = Inf)$table  # original preserved
  rownames(tt)[tt$FDR <= 0.05 & abs(tt$logFC) >= 1]  # original preserved
})  # original preserved
names(deg_lists_all) <- names(lrt_list_all)  # original preserved

deg_lists_up <- lapply(lrt_list_all, function(res) {
  tt <- topTags(res, n = Inf)$table
  rownames(tt)[tt$FDR <= 0.05 & tt$logFC >= 1]
})
names(deg_lists_up) <- names(lrt_list_all)  # original preserved

deg_lists_down <- lapply(lrt_list_all, function(res) {
  tt <- topTags(res, n = Inf)$table
  rownames(tt)[tt$FDR <= 0.05 & tt$logFC <= -1]
})
names(deg_lists_down) <- names(lrt_list_all)  # original preserved

# Quick sanity checks
sapply(deg_lists_all, length)  # original preserved
sapply(deg_lists_up, length)   # original preserved
sapply(deg_lists_down, length) # original preserved

# -------------------------------
# Load gene mapping reference
# -------------------------------
etalon <- read.csv("Musmusculus_ENS_Gene_etalon.csv", stringsAsFactors = FALSE)  # original preserved
colnames(etalon)[1:2] <- c("ENSEMBL_ID", "Gene_Symbol")  # original preserved
# Step 2: Prepare ranked gene lists for GO
# Create ranked lists for GSEA using logFC
ranked_lists <- lapply(lrt_list_all, function(res) {
  tt <- topTags(res, n = Inf)$table
  rnk <- tt$logFC
  rnk <- rnk[!is.na(rnk)]
  
  # Break ties slightly
  rnk <- rnk + rnorm(length(rnk), mean = 0, sd = 1e-6)
  
  names(rnk) <- rownames(tt)  # Ensembl IDs
  sort(rnk, decreasing = TRUE)
})
names(ranked_lists) <- names(lrt_list_all)

View(ranked_lists)

# Mapping Ensemble IDs to Gene Symbols using etalon file
ranked_lists_mapped <- lapply(ranked_lists, function(rnk) {
  map_sub <- etalon[etalon$ENSEMBL_ID %in% names(rnk), ]
  
  # Map scores
  rnk_mapped <- setNames(rnk[map_sub$ENSEMBL_ID], map_sub$Gene_Symbol)
  
  # Remove duplicates, keep max logFC
  rnk_mapped <- aggregate(rnk_mapped, by = list(names(rnk_mapped)), FUN = max)
  rnk_vec <- setNames(rnk_mapped$x, rnk_mapped$Group.1)
  
  # Break ties slightly again
  rnk_vec <- rnk_vec + rnorm(length(rnk_vec), mean = 0, sd = 1e-6)
  
  sort(rnk_vec, decreasing = TRUE)
})

# Overall mapping
# Get all Ensembl IDs used across all ranked lists
all_ids <- unique(unlist(lapply(ranked_lists, names)))

# Which Ensembl IDs were found in the etalon mapping file?
mapped_ids <- intersect(all_ids, etalon$ENSEMBL_ID)

# Summary
cat("Total Ensembl IDs:", length(all_ids), "\n")
cat("Mapped IDs:", length(mapped_ids), "\n")
cat("Unmapped IDs:", length(setdiff(all_ids, mapped_ids)), "\n")
cat("Mapping rate:", round(100 * length(mapped_ids) / length(all_ids), 2), "%\n")

# Mapping rate per contrast
mapping_stats <- sapply(ranked_lists, function(rnk) {
  total <- length(rnk)
  mapped <- sum(names(rnk) %in% etalon$ENSEMBL_ID)
  round(100 * mapped / total, 2)
})

mapping_stats

# Step 3: Run GSEA (all contrasts x 3 GO domains)
gsea_results <- list()

for (contrast in names(ranked_lists_mapped)) {
  for (ont in c("BP", "MF", "CC")) {
    gsea <- gseGO(
      geneList = ranked_lists_mapped[[contrast]],
      OrgDb    = org.Mm.eg.db,
      keyType  = "SYMBOL",
      ont      = ont,
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 0.05,
      verbose = FALSE,
      eps = 0,
      nPermSimple = 1000 # more accurate very small P-values
    )
    
    gsea_results[[paste(contrast, ont, sep = "_")]] <- gsea
  }
}
# -------------------------------
# Consolidate GSEA results
# -------------------------------
all_gsea_df <- bind_rows(lapply(names(gsea_results), function(nm){
  gsea_obj <- gsea_results[[nm]]
  if(is.null(gsea_obj)) return(NULL)  # original preserved
  df <- as.data.frame(gsea_obj)
  df$contrast <- nm  # original preserved
  df
}))
write.csv(all_gsea_df, "All_GSEA_results.csv", row.names=FALSE)  # original preserved

# -------------------------------
# GSEA QC & Mini QC
# -------------------------------
# 1. Number of significant terms
sig_counts <- all_gsea_df %>% filter(p.adjust<0.05) %>% count(contrast, name="sig_terms")  # original preserved
print(sig_counts)

# 2. NES distribution
ggplot(all_gsea_df, aes(x=NES)) +
  geom_histogram(bins=50, fill="skyblue", color="black") +
  labs(title="NES distribution across all GSEA results", x="Normalized Enrichment Score", y="Frequency")  # original preserved

# 3. Adjusted p-value distribution
ggplot(all_gsea_df, aes(x=p.adjust)) +
  geom_histogram(bins=50, fill="tomato", color="black") +
  scale_x_log10() +
  labs(title="Adjusted p-value distribution (log10 scale)", x="Adjusted p-value (FDR)", y="Count")  # original preserved

# Top pathways
top_terms <- all_gsea_df %>% filter(p.adjust<0.05) %>% group_by(contrast) %>% slice_min(order_by=p.adjust, n=5) %>% ungroup()  # original preserved
ggplot(top_terms, aes(x=-log10(p.adjust), y=reorder_within(Description, -log10(p.adjust), contrast), fill=NES)) +
  geom_col() +
  facet_wrap(~contrast, scales="free_y") +
  scale_y_reordered() +
  labs(title="Top 5 enriched GO terms per contrast", x="-log10(FDR)", y="GO Term", fill="NES")  # original preserved

# -------------------------------
# Automated GSEA plotting function
# -------------------------------

plot_gsea_contrast <- function(gsea_results, contrast_name, ont = "BP", top_n = 20,
                               sig_cutoff = 0.05, plot_dir = "plots") {
  # Ensure output folder exists
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  
  nm <- paste0(contrast_name, "_", ont)
  gsea_obj <- gsea_results[[nm]]
  if (is.null(gsea_obj)) stop(paste("GSEA object not found for", nm))
  
  # --- Simplify redundant GO terms ---
  gsea_simpl <- tryCatch(
    simplify(gsea_obj, cutoff = 0.7, by = "p.adjust", select_fun = min),
    error = function(e) {
      message("Simplify failed for ", nm, " - using original GSEA object.")
      gsea_obj
    }
  )
  
  # --- Filter significant terms ---
  sig_terms <- gsea_simpl@result %>%
    dplyr::filter(p.adjust < sig_cutoff) %>%
    dplyr::distinct()
  
  if (nrow(sig_terms) == 0) {
    warning(paste("No significant terms for", nm))
    return(list(n_sig = 0, plot_path = NA))
  }
  
  # --- Select top terms by FDR & NES magnitude ---
  top_terms <- sig_terms %>%
    dplyr::arrange(p.adjust, dplyr::desc(abs(NES))) %>%
    dplyr::slice_head(n = min(top_n, nrow(sig_terms)))
  
  # --- Add FDR to labels ---
  labels_with_fdr <- paste0(top_terms$Description,
                            " (FDR=", signif(top_terms$p.adjust, 2), ")")
  
  # --- Dotplot ---
  p_dot <- clusterProfiler::dotplot(
    gsea_simpl,
    showCategory = top_terms$Description
  ) +
    ggplot2::scale_y_discrete(labels = labels_with_fdr) +
    ggplot2::ggtitle(paste("Top", nrow(top_terms), ont, "terms -", contrast_name)) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text.y = ggplot2::element_text(size = 12),
      axis.text.x = ggplot2::element_text(size = 12),
      legend.title = ggplot2::element_text(size = 13),
      legend.text = ggplot2::element_text(size = 11)
    )
  
  # --- Save plot safely ---
  plot_path <- file.path(plot_dir, paste0(nm, "_dotplot.pdf"))
  tryCatch({
    ggplot2::ggsave(plot_path, plot = p_dot, width = 12, height = 8)
    message("Dotplot saved for: ", nm)
  }, error = function(e) {
    warning("Failed to save plot for ", nm, ": ", e$message)
  })
  
  # Return useful info for logging
  return(list(n_sig = nrow(sig_terms), plot_path = plot_path))
}

# -------------------------------
# Fully automated loop for all contrasts & GO categories
# -------------------------------
plot_dir <- "plots"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

gsea_log <- data.frame(
  Contrast = character(),
  Ontology = character(),
  Status = character(),
  Num_sig_terms = numeric(),
  Num_top_terms = numeric(),
  Dotplot = character(),
  Message = character(),
  stringsAsFactors = FALSE
)

contrasts <- colnames(cont_all)
onts <- c("BP", "MF", "CC")
top_n <- 20
sig_cutoff <- 0.05

for (con in contrasts) {
  for (o in onts) {
    cat("\nProcessing contrast:", con, "ontology:", o, "\n")
    tryCatch({
      res <- plot_gsea_contrast(gsea_results, con, ont = o,
                                top_n = top_n, sig_cutoff = sig_cutoff,
                                plot_dir = plot_dir)
      
      gsea_log <- rbind(gsea_log, data.frame(
        Contrast = con, Ontology = o, Status = "Success",
        Num_sig_terms = res$n_sig, Num_top_terms = top_n,
        Dotplot = ifelse(is.na(res$plot_path), "None", "Saved"),
        Message = "Plot generated successfully",
        stringsAsFactors = FALSE
      ))
      
    }, error = function(e) {
      gsea_log <- rbind(gsea_log, data.frame(
        Contrast = con, Ontology = o, Status = "Error",
        Num_sig_terms = 0, Num_top_terms = 0,
        Dotplot = "NA",
        Message = e$message,
        stringsAsFactors = FALSE
      ))
      cat("Error for", con, o, ":", e$message, "\n")
    })
  }
}

save.image("GSEA-GO_F10116-F10497.RData")

# Install the sessioninfo package if needed
if (!requireNamespace("sessioninfo", quietly = TRUE)) install.packages("sessioninfo")

# Load the package
library(sessioninfo)

# Save detailed session info to a file in your current project folder
writeLines(capture.output(session_info()), "GSEA-GO_F10116-F10497_Session_info.txt")
