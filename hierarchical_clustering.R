# ==============================================================================
# STANDALONE SCRIPT: HIERARCHICAL CLUSTERING (TMM / MAIN.COUNT.TABLE)
# ==============================================================================

# 1. Load packages
suppressPackageStartupMessages({
  library(dendextend)
})

# 2. Paths and standalone loading of metadata and count data
base_dir <- "~/Library/CloudStorage/OneDrive-Uppsalauniversitet/Applied bioinformatics/Applied Bioinformatics"
meta_path <- file.path(base_dir, "pig_pheno_analysis.txt")

tmm_count_path <- file.path(base_dir, "main.counts.tmm_normalized.rda")
raw_count_path <- file.path(base_dir, "main.count.table.rda")

count_rda_path <- if (file.exists(tmm_count_path)) {
  tmm_count_path
} else if (file.exists(raw_count_path)) {
  raw_count_path
} else {
  stop("Could not find 'main.counts.tmm_normalized.rda' or 'main.count.table.rda' in: ", base_dir)
}

if (!file.exists(meta_path)) {
  stop("Could not find metadata file at: ", meta_path)
}

meta <- read.table(
  meta_path,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Load into a dedicated environment so global workspace objects are never reused or overwritten
rda_env <- new.env(parent = emptyenv())
loaded_objs <- load(count_rda_path, envir = rda_env)
cat("Loaded file:", basename(count_rda_path), "\n")
cat("Loaded objects:", paste(loaded_objs, collapse = ", "), "\n")

if (length(loaded_objs) == 0) {
  stop("No objects found inside: ", count_rda_path)
}

# Prefer 'final_df' or 'main.count.table' if present, otherwise use the first loaded object
chosen_obj_name <- if ("final_df" %in% loaded_objs) {
  "final_df"
} else if ("main.count.table" %in% loaded_objs) {
  "main.count.table"
} else {
  loaded_objs[1]
}

raw_counts_obj <- get(chosen_obj_name, envir = rda_env)

# Unwrap list/S4 containers if needed before converting to data.frame
if (is.list(raw_counts_obj) && !is.data.frame(raw_counts_obj)) {
  if ("counts" %in% names(raw_counts_obj)) {
    raw_counts_obj <- raw_counts_obj[["counts"]]
  } else if ("mat" %in% names(raw_counts_obj)) {
    raw_counts_obj <- raw_counts_obj[["mat"]]
  } else if (length(raw_counts_obj) > 0) {
    raw_counts_obj <- raw_counts_obj[[1]]
  }
}

df_raw <- as.data.frame(raw_counts_obj, stringsAsFactors = FALSE)
rm(rda_env)

if (nrow(df_raw) == 0 || ncol(df_raw) == 0) {
  stop("Loaded count object '", chosen_obj_name, "' is empty (0 rows or 0 columns).")
}

# 3. Extract count matrix and assign peak names
peak_names <- if ("Geneid" %in% colnames(df_raw)) {
  make.unique(as.character(df_raw$Geneid))
} else if (!is.null(rownames(df_raw))) {
  make.unique(as.character(rownames(df_raw)))
} else {
  paste0("Peak_", seq_len(nrow(df_raw)))
}

annot_cols <- c("unique_mapped", "is_duplicate", "location", "Geneid", "Chr", "Start", "End", "Strand", "Length")
candidate_cols <- setdiff(colnames(df_raw), annot_cols)

is_numeric_col <- vapply(df_raw[candidate_cols], function(col) {
  is.numeric(col) || is.integer(col)
}, logical(1))

sample_cols <- candidate_cols[is_numeric_col]
if (length(sample_cols) == 0) {
  stop("No numeric/integer sample columns found in '", chosen_obj_name, "'.")
}

counts_mat <- as.matrix(df_raw[, sample_cols, drop = FALSE])
storage.mode(counts_mat) <- "numeric"
rownames(counts_mat) <- peak_names

# 4. Clean column names and match against metadata
colnames(counts_mat) <- trimws(gsub("^X|\\.sorted\\.bam$|\\.bam$", "", colnames(counts_mat)))
meta$NumberR <- trimws(as.character(meta$NumberR))

common_samples <- intersect(colnames(counts_mat), meta$NumberR)
cat("Matched samples:", length(common_samples), "\n")
if (length(common_samples) < 2) {
  stop("Fewer than 2 matched samples found between count matrix and meta$NumberR.")
}

counts_mat <- counts_mat[, common_samples, drop = FALSE]
meta_matched <- meta[match(common_samples, meta$NumberR), , drop = FALSE]

# 5. Log2-transform and select top variable regions
log_counts <- log2(pmax(counts_mat, 0) + 1)
row_vars <- apply(log_counts, 1, var, na.rm = TRUE)
log_counts_filtered <- log_counts[!is.na(row_vars) & row_vars > 0, , drop = FALSE]

if (nrow(log_counts_filtered) < 2) {
  stop("Fewer than 2 variable regions remained after variance filtering.")
}

top_n <- min(5000, nrow(log_counts_filtered))
top_peaks <- order(row_vars[!is.na(row_vars) & row_vars > 0], decreasing = TRUE)[seq_len(top_n)]
hclust_input <- t(log_counts_filtered[top_peaks, , drop = FALSE])

# 6. Hierarchical clustering (ward.D2)
sample_dist <- dist(hclust_input)
hclust_res <- hclust(sample_dist, method = "ward.D2")

# Helper to swap bright/light greens from rainbow() for a darker, clearer green
darken_green_palette <- function(pal, dark_green = "forestgreen") {
  rgb_mat <- col2rgb(pal)
  is_green <- (rgb_mat["green", ] > rgb_mat["red", ] + 40) &
    (rgb_mat["green", ] > rgb_mat["blue", ] + 40)
  pal[is_green] <- dark_green
  pal
}

# Dendrogram colored by environmental treatment (Treat_tot)
dend_treat <- as.dendrogram(hclust_res)
treat_fac <- as.factor(meta_matched$Treat_tot[match(labels(dend_treat), meta_matched$NumberR)])
treat_pal <- darken_green_palette(rainbow(nlevels(treat_fac)), dark_green = "forestgreen")
treat_cols <- treat_pal[as.numeric(treat_fac)]
has_na_treat <- any(is.na(treat_cols))
treat_cols[is.na(treat_cols)] <- "black"
labels_colors(dend_treat) <- treat_cols

plot(
  dend_treat,
  main = "Hierarchical Clustering Colored by Treatment (Treat_tot)",
  ylab = "Height"
)
legend(
  "topright",
  legend = if (has_na_treat) c(levels(treat_fac), "NA") else levels(treat_fac),
  fill = if (has_na_treat) c(treat_pal, "black") else treat_pal,
  title = "Treat_tot"
)

# Dendrogram colored by batch
dend_batch <- as.dendrogram(hclust_res)
batch_fac <- as.factor(meta_matched$batch[match(labels(dend_batch), meta_matched$NumberR)])
batch_pal <- darken_green_palette(rainbow(nlevels(batch_fac)), dark_green = "forestgreen")
batch_cols <- batch_pal[as.numeric(batch_fac)]
has_na_batch <- any(is.na(batch_cols))
batch_cols[is.na(batch_cols)] <- "black"
labels_colors(dend_batch) <- batch_cols

plot(
  dend_batch,
  main = "Hierarchical Clustering Colored by Batch",
  ylab = "Height"
)
legend(
  "topright",
  legend = if (has_na_batch) c(levels(batch_fac), "Missing") else levels(batch_fac),
  fill = if (has_na_batch) c(batch_pal, "black") else batch_pal,
  title = "Batch"
)