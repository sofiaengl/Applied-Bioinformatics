###################
#### Load data ####
###################

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

base_dir <- "~/Library/CloudStorage/OneDrive-Uppsalauniversitet/Applied bioinformatics/Applied Bioinformatics"
tmm_rda_path <- file.path(base_dir, "main.counts.tmm_normalized.rda")
meta_path <- file.path(base_dir, "pig_pheno_analysis.txt")

rda_env <- new.env()
load(tmm_rda_path, envir = rda_env)
final_df <- rda_env$final_df
rm(rda_env)

metadata <- read.table(meta_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)


###############################################################################
#### Extract numeric sample columns and exclude genomic annotation columns ####
###############################################################################

metadata_columns <- c("unique_mapped", "is_duplicate", "location", "Geneid", "Chr", "Start", "End", "Strand", "Length")
sample_columns <- setdiff(names(final_df)[sapply(final_df, is.numeric)], metadata_columns)

counts_matrix <- as.matrix(final_df[, sample_columns, drop = FALSE])
storage.mode(counts_matrix) <- "numeric"
rownames(counts_matrix) <- make.unique(as.character(final_df$Geneid))

metadata$NumberR <- trimws(as.character(metadata$NumberR))
metadata$Treat_tot <- trimws(as.character(metadata$Treat_tot))


#######################################################
#### Match samples between count data and metadata ####
#######################################################

common_samples <- intersect(colnames(counts_matrix), metadata$NumberR)
counts_matrix <- counts_matrix[, common_samples, drop = FALSE]

metadata_countmatrix_matched <- metadata[match(common_samples, metadata$NumberR), , drop = FALSE]
rownames(metadata_countmatrix_matched) <- metadata_countmatrix_matched$NumberR
stopifnot(identical(colnames(counts_matrix), rownames(metadata_countmatrix_matched)))

keep_samples <- !is.na(metadata_countmatrix_matched$Treat_tot) & metadata_countmatrix_matched$Treat_tot != ""
counts_matrix <- counts_matrix[, keep_samples, drop = FALSE]
metadata_countmatrix_matched <- metadata_countmatrix_matched[keep_samples, , drop = FALSE]


###########################################
#### Filter and transform data for PCA ####
###########################################

log_expression <- log2(pmax(counts_matrix, 0) + 1)
row_variance <- apply(log_expression, 1, var, na.rm = TRUE)

variable_regions <- !is.na(row_variance) & row_variance > 0
log_expression <- log_expression[variable_regions, , drop = FALSE]
row_variance <- row_variance[variable_regions]

top_n_variable_regions <- min(5000, length(row_variance))
top_peaks <- order(row_variance, decreasing = TRUE)[seq_len(top_n_variable_regions)]
pca_input <- t(log_expression[top_peaks, , drop = FALSE])


#####################
#### Perform PCA ####
#####################

pca_result <- prcomp(pca_input, center = TRUE, scale. = TRUE)
percent_variance <- round(100 * pca_result$sdev^2 / sum(pca_result$sdev^2), 1)

pca_metadata <- cbind(metadata_countmatrix_matched, as.data.frame(pca_result$x[, 1:5]))

factor_columns <- intersect(c("batch", "Sex", "Sow", "Treat_tot", "Reversal_lib"), colnames(pca_metadata))
pca_metadata[factor_columns] <- lapply(pca_metadata[factor_columns], factor)


######################################
#### Define PCA plotting function ####
######################################

plot_pca <- function(color_variable, plot_title, max_distance = Inf) {
  dist_from_center <- sqrt(
    (pca_metadata$PC1 - mean(pca_metadata$PC1, na.rm = TRUE))^2 +
      (pca_metadata$PC2 - mean(pca_metadata$PC2, na.rm = TRUE))^2
  )
  
  pca_filtered <- pca_metadata[dist_from_center <= max_distance, , drop = FALSE]
  
  ggplot(pca_filtered, aes(x = PC1, y = PC2, color = .data[[color_variable]])) +
    geom_point(size = 3, alpha = 0.9) +
    geom_text_repel(aes(label = NumberR), size = 3, max.overlaps = Inf) +
    labs(
      title = plot_title,
      x = paste0("PC1 (", percent_variance[1], "% variance)"),
      y = paste0("PC2 (", percent_variance[2], "% variance)"),
      color = color_variable
    ) +
    theme_minimal(base_size = 22)
}


####################################
#### Generate both PCA plots ######
####################################

print(plot_pca(
  color_variable = "Treat_tot",
  plot_title = "PCA - Colored by environmental treatment",
  max_distance = Inf
))

print(plot_pca(
  color_variable = "Treat_tot",
  plot_title = "PCA - Colored by environmental treatment (max_distance = 20)",
  max_distance = 20
))