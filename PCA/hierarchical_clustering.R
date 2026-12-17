# ==========================================
# STANDALONE SCRIPT: HIERARCHICAL CLUSTERING
# ==========================================

# 1. Load packages
suppressPackageStartupMessages({
  library(dendextend)
})

# 2. Paths and loading of metadata and count data
base_dir <- "~/Library/CloudStorage/OneDrive-Uppsalauniversitet/Applied bioinformatics/Applied Bioinformatics"
meta_path <- file.path(base_dir, "pig_pheno_analysis.txt")
raw_count_path <- file.path(base_dir, "main.count.table.rda")

meta <- read.table(meta_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

rda_env <- new.env()
loaded_objs <- load(raw_count_path, envir = rda_env)
cat("Loaded objects in .rda:", paste(loaded_objs, collapse = ", "), "\n")

raw_counts_obj <- if (exists("final_df", envir = rda_env)) {
  rda_env[["final_df"]]
} else {
  rda_env[[loaded_objs[1]]]
}

df_raw <- as.data.frame(raw_counts_obj, stringsAsFactors = FALSE)
rm(rda_env)

# 3. Extract count matrix and assign peak names
peak_names <- if ("Geneid" %in% colnames(df_raw)) {
  make.unique(as.character(df_raw$Geneid))
} else {
  rownames(df_raw)
}

annot_cols <- c("unique_mapped", "is_duplicate", "location", "Geneid", "Chr", "Start", "End", "Strand", "Length")
is_numeric_col <- sapply(df_raw, is.numeric)
sample_cols <- setdiff(colnames(df_raw)[is_numeric_col], annot_cols)

counts_mat <- as.matrix(df_raw[, sample_cols, drop = FALSE])
storage.mode(counts_mat) <- "numeric"
if (!is.null(peak_names) && length(peak_names) == nrow(counts_mat)) {
  rownames(counts_mat) <- peak_names
}

# 4. Clean column names and match against metadata
colnames(counts_mat) <- trimws(gsub("^X|\\.sorted\\.bam$|\\.bam$", "", colnames(counts_mat)))
meta$NumberR <- trimws(as.character(meta$NumberR))

common_samples <- intersect(colnames(counts_mat), meta$NumberR)
cat("Matched samples:", length(common_samples), "\n")

counts_mat <- counts_mat[, common_samples, drop = FALSE]
meta_matched <- meta[match(common_samples, meta$NumberR), , drop = FALSE]

# 5. Log-transform and select the most variable regions for distance calculation
log_counts <- log2(counts_mat + 1)
row_vars <- apply(log_counts, 1, var, na.rm = TRUE)
log_counts_filtered <- log_counts[!is.na(row_vars) & row_vars > 0, , drop = FALSE]

top_n <- min(5000, nrow(log_counts_filtered))
top_peaks <- order(apply(log_counts_filtered, 1, var), decreasing = TRUE)[seq_len(top_n)]
hclust_input <- t(log_counts_filtered[top_peaks, , drop = FALSE])

# 6. Hierarchical clustering (ward.D2)
sample_dist <- dist(hclust_input)
hclust_res <- hclust(sample_dist, method = "ward.D2")

# Dendrogram colored by environmental treatment (Treat_tot)
dend_treat <- as.dendrogram(hclust_res)
treat_fac <- as.factor(meta_matched$Treat_tot[match(labels(dend_treat), meta_matched$NumberR)])
treat_pal <- rainbow(nlevels(treat_fac))
labels_colors(dend_treat) <- treat_pal[as.numeric(treat_fac)]
plot(
  dend_treat,
  main = "Hierarchical Clustering Colored by Treatment (Treat_tot)",
  ylab = "Height"
)
legend("topright", legend = levels(treat_fac), fill = treat_pal, title = "Treat_tot")

# Dendrogram colored by batch
dend_batch <- as.dendrogram(hclust_res)
batch_fac <- as.factor(meta_matched$batch[match(labels(dend_batch), meta_matched$NumberR)])
batch_pal <- rainbow(nlevels(batch_fac))
labels_colors(dend_batch) <- batch_pal[as.numeric(batch_fac)]
plot(
  dend_batch,
  main = "Hierarchical Clustering Colored by Batch",
  ylab = "Height"
)
legend("topright", legend = levels(batch_fac), fill = batch_pal, title = "Batch")
