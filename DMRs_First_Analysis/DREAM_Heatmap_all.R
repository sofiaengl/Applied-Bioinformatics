##################
#### HEATMAPS ####
##################

########################
#### 1. Ladda paket ####
########################

library(tidyverse)
library(edgeR)
library(ComplexHeatmap)
library(circlize)
library(grid)



##########################################
#### 2. Filnamn och dataset i ordning ####
##########################################

count_rda <- "main.count.table.rda"
meta_txt <- "pig_pheno_analysis.txt"

dataset_names <- c(
  "DREAM_all",
  "DREAM_A_Lost",
  "DREAM_B_Delayed",
  "DREAM_C_NewlyInduced",
  "DREAM_D_Persistent",
  "DREAM_E_Reprogrammed",
  "DREAM_F_Emergent",
  "DREAM_G_Impossible")

# Önskad ordning för provtagningstillfällen och miljökombinationer
miljo_levels <- c("B_fore", "E_fore", "BB", "BE", "EB", "EE")
tidpunkt_map <- c(
  "B_fore" = "normal",
  "E_fore" = "normal",
  "BB" = "reversal",
  "BE" = "reversal",
  "EB" = "reversal",
  "EE" = "reversal")



########################################################
#### 3. Läs in count-matris och metadata fristående ####
########################################################

load(count_rda)

meta_all <- read.table(meta_txt, header = TRUE, sep = "\t", stringsAsFactors = FALSE) %>% mutate(
  NumberR = trimws(as.character(NumberR)),
  Reversal_lib = trimws(as.character(Reversal_lib)),
  Treat1 = trimws(as.character(Treat1)),
  Treat2 = trimws(as.character(Treat2)),
  MiljoGrupp = ifelse(Reversal_lib == "Normal", paste0(Treat1, "_fore"), paste0(Treat1, Treat2)),
  Tidpunkt = ifelse(Reversal_lib == "Normal", "normal", "reversal")) %>% filter(!is.na(NumberR), NumberR %in% colnames(main.count.table))

rownames(meta_all) <- meta_all$NumberR

counts_raw <- as.matrix(main.count.table[, meta_all$NumberR, drop = FALSE])
rownames(counts_raw) <- main.count.table$Geneid

# Normalisera med edgeR (logCPM) för nivåer per miljögrupp
dge_norm <- calcNormFactors(DGEList(counts_raw))
logcpm_all <- cpm(dge_norm, log = TRUE, prior.count = 2)

# Beräkna medelvärde per Peak och MiljoGrupp
grp_cols <- split(colnames(logcpm_all), meta_all[colnames(logcpm_all), "MiljoGrupp"])
miljo_mean_mat <- sapply(grp_cols, function(cols) {
  present <- intersect(cols, colnames(logcpm_all))
  if (length(present) == 0) rep(NA_real_, nrow(logcpm_all)) else rowMeans(logcpm_all[, present, drop = FALSE], na.rm = TRUE)})

rownames(miljo_mean_mat) <- rownames(logcpm_all)



###########################################################################
#### 4. Hjälpfunktion för att läsa Peaks från respektive DREAM CSV-fil ####
###########################################################################

read_dream_peaks <- function(dataset_name) {
  file_path <- paste0(dataset_name, ".csv")
  if (!file.exists(file_path)) {
    warning("Hittade inte filen: ", file_path, " — hoppar över.")
    return(character(0))}
  
  df_sub <- read_csv2(file_path, show_col_types = FALSE)
  if (nrow(df_sub) == 0 || ncol(df_sub) == 0) return(character(0))
  
  peak_col <- intersect(c("Peak", "Geneid", "gene_id", "peak", "ID"), colnames(df_sub))
  col_use  <- if (length(peak_col) > 0) peak_col[1] else colnames(df_sub)[1]
  
  peaks <- unique(trimws(as.character(df_sub[[col_use]])))
  peaks <- peaks[!is.na(peaks) & peaks != ""]
  intersect(peaks, rownames(miljo_mean_mat))}



###########################################################################
#### 5. Funktion för att bygga matris och rita heatmap för ett dataset ####
###########################################################################

make_dmr_heatmap <- function(dataset_name, cluster_cols = FALSE) {peaks_sel <- read_dream_peaks(dataset_name)

if (length(peaks_sel) == 0) {
  message(dataset_name, " innehåller 0 matchande Peaks — ingen heatmap ritas.")
  return(NULL)}

is_all_panel <- identical(dataset_name, "DREAM_all")
present_miljo <- intersect(miljo_levels, colnames(miljo_mean_mat))
dmr_mat <- as.matrix(miljo_mean_mat[peaks_sel, present_miljo, drop = FALSE])

# Centrera per rad (row-wise mean-center) för tydlig kontrast mellan miljöer
dmr_plot_mat <- t(scale(t(dmr_mat), center = TRUE, scale = FALSE))
dmr_plot_mat[is.na(dmr_plot_mat)] <- 0

col_tidpunkt <- unname(tidpunkt_map[colnames(dmr_plot_mat)])
col_miljo <- colnames(dmr_plot_mat)

# Toppanoteringar för normal/reversal och miljökombinationer
top_ha <- HeatmapAnnotation(
  Tidpunkt = col_tidpunkt,
  Miljo = col_miljo,
  col = list(
    Tidpunkt = c("normal" = "#87B9E6", "reversal" = "#F7F6A3"),
    Miljo = c(
      "B_fore" = "#8F756F",
      "E_fore" = "#C5F0CC",
      "BB" = "#8F756F",
      "BE" = "#F2BFE3",
      "EB" = "#9DBEF5",
      "EE" = "#C5F0CC")),
  annotation_name_side = "right",
  annotation_name_gp = gpar(fontsize = if (is_all_panel) 7 else 8, fontface = "bold"),
  simple_anno_size = unit(if (is_all_panel) 3 else 4, "mm"),
  show_legend = !is_all_panel)

# Färgskala (blå = lägre, vit = 0, röd = högre relativt radens medelvärde)
max_abs <- max(abs(dmr_plot_mat), na.rm = TRUE)
if (!is.finite(max_abs) || max_abs == 0) {max_abs <- 1}

col_direction <- colorRamp2(c(-max_abs, 0, max_abs), c("#2166AC", "#FFFFFF", "#B2182B"))

n_rows <- nrow(dmr_plot_mat)
show_rows <- if (is_all_panel) FALSE else TRUE
row_fontsize <- case_when(n_rows <= 20 ~ 8.5, n_rows <= 45 ~ 7, n_rows <= 80 ~ 5.5, TRUE ~ 4.5)

ht <- Heatmap(dmr_plot_mat,
              name = "Centrerad\nlogCPM",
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
              heatmap_legend_param = list(title = "Centrerad\nlogCPM", legend_height = unit(40, "mm"), grid_width = unit(4, "mm")))

draw(ht, heatmap_legend_side = "right", merge_legend = TRUE)
invisible(ht)}



######################################################
#### 6. Kör loop för alla 8 heatmaps i R-fönstret ####
######################################################

heatmaps_list <- vector("list", length(dataset_names))
names(heatmaps_list) <- dataset_names

for (nm in dataset_names) {
  message("Ritar heatmap för: ", nm)
  heatmaps_list[[nm]] <- make_dmr_heatmap(dataset_name = nm, cluster_cols = FALSE)}



####################################################
#### 7. Spara ner de 8 heatmapsen som PDF-filer ####
####################################################

# Skapa en egen undermapp så PDF-filerna hålls samlade
out_dir <- "heatmaps_pdf"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

for (nm in names(heatmaps_list)) {
  ht_obj <- heatmaps_list[[nm]]
  
  # Hoppa över dataset som inte fanns eller var tomma (NULL)
  if (is.null(ht_obj)) next
  
  # Anpassa PDF-höjden och bredden efter paneltyp (a) vs (b)/(c)
  n_peaks <- nrow(ht_obj@matrix)
  if (identical(nm, "DREAM_all")) {
    fig_width_in <- 4.5
    fig_height_in <- 10
  } else {
    fig_width_in <- 8.5
    fig_height_in <- max(5, min(35, 2.5 + n_peaks * 0.22))}
  
  file_out <- file.path(out_dir, paste0(nm, "_heatmap.pdf"))
  
  # Öppna PDF-enhet, rita heatmapen och stäng enheten
  pdf(file_out, width = fig_width_in, height = fig_height_in)
  draw(ht_obj, heatmap_legend_side = "right", merge_legend = TRUE)
  dev.off()
  
  message("Sparade PDF: ", file_out)}
