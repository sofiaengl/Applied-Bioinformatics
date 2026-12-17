##################
#### HEATMAPS ####
##################

##########################
#### 1. Load packages ####
##########################

library(tidyverse)
library(edgeR)
library(ComplexHeatmap)
library(circlize)
library(grid)



###########################################
#### 2. Filenames and ordered datasets ####
###########################################

count_rda <- "main.count.table.rda"
meta_txt <- "pig_pheno_analysis.txt"

dataset_names <- c(
  "DREAM_all",
  "DREAM_A_Lost",
  "DREAM_B_Delayed",
  "DREAM_C_NewlyInduced",
  "DREAM_D_Shared_early_life",
  "DREAM_E_Environment_responsive",
  "DREAM_F_Emergent_combination",
  "DREAM_G_All_three")

# Desired order for sampling time points and environment combinations
miljo_levels <- c("B_before", "E_before", "BB", "BE", "EB", "EE")
tidpunkt_map <- c(
  "B_before" = "normal",
  "E_before" = "normal",
  "BB" = "reversal",
  "BE" = "reversal",
  "EB" = "reversal",
  "EE" = "reversal")



#########################################################
#### 3. Load count matrix and metadata independently ####
#########################################################

load(count_rda)

meta_all <- read.table(meta_txt, header = TRUE, sep = "\t", stringsAsFactors = FALSE) %>% mutate(
  NumberR = trimws(as.character(NumberR)),
  Reversal_lib = trimws(as.character(Reversal_lib)),
  Treat1 = trimws(as.character(Treat1)),
  Treat2 = trimws(as.character(Treat2)),
  MiljoGrupp = ifelse(Reversal_lib == "Normal", paste0(Treat1, "_before"), paste0(Treat1, Treat2)),
  Tidpunkt = ifelse(Reversal_lib == "Normal", "normal", "reversal")) %>% filter(!is.na(NumberR), NumberR %in% colnames(main.count.table))

rownames(meta_all) <- meta_all$NumberR

counts_raw <- as.matrix(main.count.table[, meta_all$NumberR, drop = FALSE])
rownames(counts_raw) <- main.count.table$Geneid

# Normalize with edgeR (logCPM) for levels per environment group
dge_norm <- calcNormFactors(DGEList(counts_raw))
logcpm_all <- cpm(dge_norm, log = TRUE, prior.count = 2)

# Batch and sex effects
remove_batch_sex <- TRUE
meta_ord <- meta_all[colnames(logcpm_all), ] # same order as the columns of logcpm_all
stopifnot(identical(rownames(meta_ord), colnames(logcpm_all)))

if (remove_batch_sex) {
  design_keep <- model.matrix(~ 0 + factor(MiljoGrupp, levels = miljo_levels), data = meta_ord)
  logcpm_use <- limma::removeBatchEffect(logcpm_all, batch  = factor(meta_ord$batch), batch2 = factor(meta_ord$Sex), design = design_keep)
} else {logcpm_use <- logcpm_all}

# Calculate mean per Peak and MiljoGrupp
grp_cols <- split(colnames(logcpm_use), meta_ord$MiljoGrupp)
miljo_mean_mat <- sapply(grp_cols, function(cols) {
  present <- intersect(cols, colnames(logcpm_all))
  if (length(present) == 0) rep(NA_real_, nrow(logcpm_all)) else rowMeans(logcpm_all[, present, drop = FALSE], na.rm = TRUE)})

rownames(miljo_mean_mat) <- rownames(logcpm_all)



###################################################################
#### 4. Helper function to read Peaks from each DREAM CSV file ####
###################################################################

read_dream_peaks <- function(dataset_name) {
  file_path <- paste0(dataset_name, ".csv")
  if (!file.exists(file_path)) {
    warning("Could not find file: ", file_path, " — skipping.")
    return(character(0))}
  
  df_sub <- read_csv2(file_path, show_col_types = FALSE)
  if (nrow(df_sub) == 0 || ncol(df_sub) == 0) return(character(0))
  
  peak_col <- intersect(c("Peak", "Geneid", "gene_id", "peak", "ID"), colnames(df_sub))
  col_use  <- if (length(peak_col) > 0) peak_col[1] else colnames(df_sub)[1]
  
  peaks <- unique(trimws(as.character(df_sub[[col_use]])))
  peaks <- peaks[!is.na(peaks) & peaks != ""]
  intersect(peaks, rownames(miljo_mean_mat))}



######################################################################
#### 5. Function to build matrix and draw heatmap for one dataset ####
######################################################################

make_dmr_heatmap <- function(dataset_name, cluster_cols = FALSE) {
  peaks_sel <- read_dream_peaks(dataset_name)
  
  if (length(peaks_sel) == 0) {
    message(dataset_name, " contains 0 matching Peaks — no heatmap drawn.")
    return(NULL)}
  
  is_all_panel <- identical(dataset_name, "DREAM_all")
  present_miljo <- intersect(miljo_levels, colnames(miljo_mean_mat))
  dmr_mat <- as.matrix(miljo_mean_mat[peaks_sel, present_miljo, drop = FALSE])
  
  # Center per row (row-wise mean-center) for clear contrast across environments
  dmr_plot_mat <- t(scale(t(dmr_mat), center = TRUE, scale = FALSE))
  dmr_plot_mat[is.na(dmr_plot_mat)] <- 0
  
  col_tidpunkt <- unname(tidpunkt_map[colnames(dmr_plot_mat)])
  col_miljo <- colnames(dmr_plot_mat)
  
  # Top annotations for normal/reversal and environment combinations
  top_ha <- HeatmapAnnotation(
    Stage = col_tidpunkt,
    Environment = col_miljo,
    col = list(
      Stage = c("normal" = "#87B9E6", "reversal" = "#F7F6A3"),
      Environment = c(
        "B_before" = "#8F756F",
        "E_before" = "#C5F0CC",
        "BB" = "#8F756F",
        "BE" = "#F2BFE3",
        "EB" = "#9DBEF5",
        "EE" = "#C5F0CC")),
    annotation_name_side = "right",
    annotation_name_gp = gpar(fontsize = if (is_all_panel) 7 else 8, fontface = "bold"),
    simple_anno_size = unit(if (is_all_panel) 3 else 4, "mm"),
    show_legend = !is_all_panel)
  
  # Color scale (blue = lower, white = 0, red = higher relative to row mean)
  max_abs <- max(abs(dmr_plot_mat), na.rm = TRUE)
  if (!is.finite(max_abs) || max_abs == 0) {max_abs <- 1}
  
  col_direction <- colorRamp2(c(-max_abs, 0, max_abs), c("#FFFFFF", "#FC9272", "#A50F15"))
  
  n_rows <- nrow(dmr_plot_mat)
  show_rows <- if (is_all_panel) FALSE else TRUE
  row_fontsize <- case_when(n_rows <= 20 ~ 8.5, n_rows <= 45 ~ 7, n_rows <= 80 ~ 5.5, TRUE ~ 4.5)
  
  ht <- Heatmap(dmr_plot_mat,
                name = "Centered\nlogCPM",
                col = col_direction,
                top_annotation = top_ha,
                cluster_rows = n_rows > 1,
                clustering_distance_rows = "euclidean",
                clustering_method_rows = "ward.D2",
                row_dend_side = "left",
                row_dend_width = unit(if (is_all_panel) 8 else 12, "mm"),
                cluster_columns = cluster_cols && ncol(dmr_plot_mat) > 1,
                column_split = factor(col_tidpunkt, levels = c("normal", "reversal")),
                cluster_column_slices = FALSE,
                show_row_names = show_rows,
                row_names_side = "right",
                row_names_gp = gpar(fontsize = row_fontsize),
                show_column_names = !is_all_panel,
                column_names_rot = 0,
                column_names_gp = gpar(fontsize = 8.5, fontface = "bold"),
                column_title = if (is_all_panel) paste0("(a) ", dataset_name, " (n = ", n_rows, ")") else paste0(dataset_name, " (n = ", n_rows, ")"),
                column_title_gp = gpar(fontsize = if (is_all_panel) 10 else 11, fontface = "bold"),
                border = TRUE,
                rect_gp = gpar(col = if (is_all_panel) NA else "grey80", lwd = if (is_all_panel) 0 else 0.5),
                show_heatmap_legend = !is_all_panel,
                heatmap_legend_param = list(title = "Centered\nlogCPM", legend_height = unit(40, "mm"), grid_width = unit(4, "mm")))
  
  draw(ht, heatmap_legend_side = "right", merge_legend = TRUE)
  invisible(ht)}



########################################################
#### 6. Run loop for all 8 heatmaps in the R window ####
########################################################

heatmaps_list <- vector("list", length(dataset_names))
names(heatmaps_list) <- dataset_names

for (nm in dataset_names) {
  message("Drawing heatmap for: ", nm)
  heatmaps_list[[nm]] <- make_dmr_heatmap(dataset_name = nm, cluster_cols = FALSE)}



#############################################
#### 7. Save the 8 heatmaps as PDF files ####
#############################################

# Create a dedicated subfolder to keep PDF files organized
out_dir <- "heatmaps_pdf"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

for (nm in names(heatmaps_list)) {
  ht_obj <- heatmaps_list[[nm]]
  
  # Skip datasets that were missing or empty (NULL)
  if (is.null(ht_obj)) next
  
  # Adjust PDF height and width by panel type (a) vs (b)/(c)
  n_peaks <- nrow(ht_obj@matrix)
  if (identical(nm, "DREAM_all")) {
    fig_width_in <- 4.5
    fig_height_in <- 10
  } else {
    fig_width_in <- 8.5
    fig_height_in <- max(5, min(35, 2.5 + n_peaks * 0.22))}
  
  file_out <- file.path(out_dir, paste0(nm, "_heatmap.pdf"))
  
  # Open PDF device, draw the heatmap, and close the device
  pdf(file_out, width = fig_width_in, height = fig_height_in)
  draw(ht_obj, heatmap_legend_side = "right", merge_legend = TRUE)
  dev.off()
  
  message("Saved PDF: ", file_out)}
