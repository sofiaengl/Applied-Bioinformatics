rm(list = ls())

library("variancePartition")
library("edgeR")
library("BiocParallel")
library("ggplot2")


# 0. Load raw count matrix and meta file
# ==============================================================================
load('/Users/edith/Desktop/Universitet/År5/TillämpadBioinformatik/Applied_Bioinformatics_Project/main.count.table.rda')

meta_path <- "~/Desktop/Universitet/År5/TillämpadBioinformatik/Applied_Bioinformatics_Project/pig_pheno_analysis.txt"
meta_all <- read.table(meta_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# remove potential spaces so sample names and groups match
meta_all$NumberR      <- trimws(as.character(meta_all$NumberR))
meta_all$Reversal_lib <- trimws(meta_all$Reversal_lib)
meta_all$Treat_tot    <- trimws(meta_all$Treat_tot)
meta_all$Treat1       <- trimws(meta_all$Treat1)
meta_all$Treat2       <- trimws(meta_all$Treat2)


# 1. Variables and groups
# ==============================================================================

# Treat1 = early life , Treat2 = late life
meta_all$Treat1 <- factor(meta_all$Treat1, levels = c("B", "E"))
meta_all$Treat2 <- factor(ifelse(meta_all$Reversal_lib == "Reversal", meta_all$Treat2, NA),
                          levels = c("B", "E"))

# TreatmentGroup = what the sample had experienced when it was taken (!!!only used by the filter!!!)
meta_all$TreatmentGroup  <- ifelse(meta_all$Reversal_lib == "Normal",
                         paste0(meta_all$Treat1, "_fore"),
                         paste0(meta_all$Treat1, meta_all$Treat2, "_efter"))

# Makes factors from the variables used in model
meta_all$batch  <- factor(meta_all$batch)
meta_all$Animal <- factor(meta_all$Animal)
meta_all$Sow    <- factor(meta_all$Sow)
meta_all$Sex    <- factor(meta_all$Sex)

# Gives all rows names based on NumberR 
rownames(meta_all) <- meta_all$NumberR

# Which samples belong to which time point
fromNormal <- meta_all$Reversal_lib == "Normal"
fromReversal <- meta_all$Reversal_lib == "Reversal"
cat("Normal:", sum(fromNormal), "| Reversal:", sum(fromReversal), "| total:", nrow(meta_all), "\n")


# Distribution of samples
print(table(meta_all$TreatmentGroup ))                                                  # samples per TreatmentGroup 
print(table(batch = meta_all$batch, lib = meta_all$Reversal_lib))                       # batch vs time point
print(table(batch = meta_all$batch, TreatmentGroup  = meta_all$TreatmentGroup ))        # batch vs treatment TreatmentGroup 


# 2. Filtering and normalising (once, shared by all models)
# ==============================================================================

# Converts main.count.table to a matrix for DGEList
counts <- as.matrix(main.count.table[, meta_all$NumberR])
rownames(counts) <- main.count.table$Geneid
stopifnot(identical(rownames(meta_all), colnames(counts)))  # stop if names/order differ

# DGEList = edgeR object
dge <- DGEList(counts)
cat("Peaks before filtering:", nrow(dge), "\n")

# Two seperate filters ==> Filter each time point separately and keep peaks that pass both filters

keep_N <- filterByExpr(dge[, fromNormal], group  = factor(meta_all$TreatmentGroup[fromNormal]),
                       min.count = 1, min.prop = 0.5)
keep_R <- filterByExpr(dge[, fromReversal], group = factor(meta_all$TreatmentGroup[fromReversal]),
                       min.count = 1, min.prop = 0.5)
keep <- keep_N & keep_R
cat("Pass Normal:", sum(keep_N), "| pass Reversal:", sum(keep_R),
    "| pass both (kept):", sum(keep), "\n")

# README 3.2: Normalise ONCE on all samples, then split by columns
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])

dge_N  <- dge[, fromNormal]
dge_R  <- dge[, fromReversal]


# Subset metadata to match dge_N / dge_R, and drop unused factor levels
meta_N <- droplevels(meta_all[fromNormal, ])
meta_R <- droplevels(meta_all[fromReversal, ])


# Set up parallel computing 
param <- SnowParam(4, "SOCK", progressbar = TRUE)


# 3. Function --> runs one model and returns one result table per contrast
# ==============================================================================
run_dream <- function(dge, meta, form, contrasts, model_name) {
  cat("\n================", model_name, "================\n")
  vobj <- voomWithDreamWeights(dge, form, meta, BPPARAM = param)
  L    <- makeContrastsDream(form, meta, contrasts = contrasts)
  fit  <- dream(vobj, form, meta, L = L, BPPARAM = param)
  fit  <- variancePartition::eBayes(fit)
  
  res <- list()
  for (k in colnames(L)) {                    
    r <- variancePartition::topTable(fit, coef = k, number = Inf)
    r$Peak     <- rownames(r)
    r$Contrast <- k
    r$Modell   <- model_name
    res[[k]] <- r
  }
  
  # Treat2E is a single coefficient (already E - B)
  if ("Treat2E" %in% colnames(coef(fit))) {
    r <- variancePartition::topTable(fit, coef = "Treat2E", number = Inf)
    r$Peak     <- rownames(r)
    r$Contrast <- "m2_Treat2"
    r$Modell   <- model_name
    res[["m2_Treat2"]] <- r
  }
  
  res
}


# 4. The models
#    Direction everywhere: E - B (or Reversal - Normal)
#    -> positive logFC = higher methylation in E (or at the later time point)
# ==============================================================================

# Model 1: early environment BEFORE the switch (Normal samples, 76)
form_1 <- ~ 0 + Treat1 + batch + Sex + (1 | Sow)
res_1  <- run_dream(dge_N, meta_N, form_1,
                    c(m1_Treat1 = "Treat1E - Treat1B"),
                    "1")

# Model 2: AFTER the switch (Reversal samples, 49)
#   m2_Treat1: is the early-environment effect still there?  (losttent)
#   m2_Treat2: has the late environment created a new effect? (newly induced)
#   With ~ 0 only the first factor gets one column per level, so Treat2 only has
#   "Treat2E", which already is E - B
form_2 <- ~ 0 + Treat1 + Treat2 + batch + Sex + (1 | Sow)
res_2  <- run_dream(dge_R, meta_R, form_2,
                    c(m2_Treat1 = "Treat1E - Treat1B"),
                    "2")


# 5. Summary for all contrasts
# ==============================================================================
resultat <- c(res_1, res_2)
n_peaks  <- nrow(resultat[[1]])

cat(sprintf("\nTested peaks: %d | expected by chance: p<0.05 = %.0f, p<0.005 = %.0f, p<0.0005 = %.1f\n\n",
            n_peaks, n_peaks * 0.05, n_peaks * 0.005, n_peaks * 0.0005))

summary_tab <- do.call(rbind, lapply(names(resultat), function(k) {
  r <- resultat[[k]]
  data.frame(Contrast       = k,
             p_0.05         = sum(r$P.Value < 0.05),
             p_0.005        = sum(r$P.Value < 0.005),
             p_0.0005       = sum(r$P.Value < 0.0005),
             FDR_0.05       = sum(r$adj.P.Val < 0.05),
             min_FDR        = round(min(r$adj.P.Val), 2),
             higher_E_or_R  = sum(r$P.Value < 0.05 & r$logFC > 0),
             higher_B_or_N  = sum(r$P.Value < 0.05 & r$logFC < 0))
}))
print(summary_tab, row.names = FALSE)


# 6. Persistent / newly induced (for the Venn diagram)
# ==============================================================================
peaks <- rownames(resultat$m1_Treat1)
r1  <- resultat$m1_Treat1[peaks, ]
rT1 <- resultat$m2_Treat1[peaks, ]
rT2 <- resultat$m2_Treat2[peaks, ]

h1  <- r1$P.Value  < 0.05     # early env, before
hT1 <- rT1$P.Value < 0.05     # early env, after
hT2 <- rT2$P.Value < 0.05     # late env, after
same_dir <- sign(r1$logFC) == sign(rT1$logFC)

venn_counts <- c(
  A_Lost          = sum( h1 & !hT1 & !hT2),
  B_Delayed       = sum(!h1 &  hT1 & !hT2),
  C_Newly_Induced = sum(!h1 & !hT1 &  hT2),
  D_Shared_early_life     = sum( h1 &  hT1 & !hT2),
  D_Persistent    = sum( h1 &  hT1 & !hT2 &  same_dir),  
  E_Environment_responsive     = sum( h1 & !hT1 &  hT2),
  F_Emergent_combination     = sum(!h1 &  hT1 &  hT2),
  G_All_three     = sum( h1 &  hT1 &  hT2))
  
print(venn_counts)
cat(sprintf("Expected persistent (same direction) by chance ≈ %.1f\n", n_peaks * 0.05 * 0.05 / 2))

class <- data.frame(Peak = peaks,
                    m1_logFC = r1$logFC,  m1_p = r1$P.Value,
                    m2T1_logFC = rT1$logFC, m2T1_p = rT1$P.Value,
                    m2T2_logFC = rT2$logFC, m2T2_p = rT2$P.Value,
                    M1 = h1, M2_T1 = hT1, M2_T2 = hT2,
                    same_direction_M1_T1 = same_dir)

# Venn diagram (ggplot2): which peaks are significant (p < 0.05) in which contrast
# ------------------------------------------------------------------------------
# Field definitions (same as venn_counts above)
masks <- list(
  A =  h1 & !hT1 & !hT2,   # only m1_Treat1
  B = !h1 &  hT1 & !hT2,   # only m2_Treat1
  C = !h1 & !hT1 &  hT2,   # only m2_Treat2
  D =  h1 &  hT1 & !hT2,   # m1_Treat1 + m2_Treat1
  E =  h1 & !hT1 &  hT2,   # m1_Treat1 + m2_Treat2
  F = !h1 &  hT1 &  hT2,   # m2_Treat1 + m2_Treat2
  G =  h1 &  hT1 &  hT2)   # all three
field_names <- c(A = "Lost", B = "Delayed", C = "Newly induced",
                 D = "Shared early life", E = "Environment responsive",
                 F = "Emergent combination", G = "All three")
n_field <- sapply(masks, sum)
n_none  <- sum(!h1 & !hT1 & !hT2)

# Text positions inside each field (circles have radius 1)
regions <- data.frame(id = names(masks), n = n_field,
                      x = c(-1.10,  1.10,  0.00,  0.00, -0.75,  0.75, 0.00),
                      y = c( 0.75,  0.75, -1.25,  0.85, -0.40, -0.40, 0.00))

make_circle <- function(x0, y0, group, r = 1, n = 300) {
  t <- seq(0, 2 * pi, length.out = n)
  data.frame(x = x0 + r * cos(t), y = y0 + r * sin(t), group = group)
}
contrasts_venn <- c("m1", "m2_Treat1", "m2_Treat2")
circles <- rbind(make_circle(-0.6,  0.35, contrasts_venn[1]),
                 make_circle( 0.6,  0.35, contrasts_venn[2]),
                 make_circle( 0.0, -0.60, contrasts_venn[3]))
circles$group <- factor(circles$group, levels = contrasts_venn)
venn_colours  <- setNames(c("steelblue", "purple", "darkgreen"), contrasts_venn)

circle_labels <- data.frame(
  x = c(-1.35, 1.35, 0), y = c(1.55, 1.55, -1.85),
  label = c("m1\n(early env, before)",
            "m2_treat1\n(early env, after)",
            "m2_treat2\n(late env, after)"),
  group = factor(contrasts_venn, levels = contrasts_venn))

legend_text <- paste(
  paste(sprintf("%s = %s", names(field_names)[1:4], field_names[1:4]), collapse = "   "),
  paste(sprintf("%s = %s", names(field_names)[5:7], field_names[5:7]), collapse = "   "),
  sep = "\n")

p_venn <- ggplot() +
  geom_polygon(data = circles, aes(x, y, group = group, fill = group, colour = group),
               alpha = 0.15, linewidth = 1) +
  geom_text(data = regions, aes(x, y + 0.09, label = id), fontface = "bold", size = 5.5) +
  geom_text(data = regions, aes(x, y - 0.09, label = n), size = 4, vjust = 1) +
  geom_text(data = circle_labels, aes(x, y, label = label, colour = group),
            fontface = "bold", size = 4, lineheight = 0.9) +
  annotate("text", x = 1.6, y = -1.85, label = sprintf("None: %d", n_none),
           size = 3.8, colour = "grey40") +
  scale_fill_manual(values = venn_colours) +
  scale_colour_manual(values = venn_colours) +
  coord_equal(clip = "off") +
  labs(title = sprintf("Peaks with p < 0.05 (total %d peaks)", n_peaks),
       caption = legend_text) +
  theme_void(base_size = 12) +
  theme(legend.position = "none",
        plot.title   = element_text(hjust = 0.5, face = "bold"),
        plot.caption = element_text(hjust = 0.5, size = 9, colour = "grey30"),
        plot.margin  = margin(15, 15, 15, 15))

print(p_venn)
ggsave("dream_venn_diagram.png", p_venn, width = 7, height = 7.5, dpi = 300)


# 7. Save
# ==============================================================================
all_res <- do.call(rbind, resultat)
write.csv2(all_res,                           "dream_venn.csv",      row.names = FALSE)
write.csv2(all_res[all_res$P.Value < 0.05, ], "dream_venn_p005.csv", row.names = FALSE)
write.csv2(summary_tab,                       "dream_venn_summary.csv",         row.names = FALSE)
write.csv2(class,                             "dream_venn_classes.csv",         row.names = FALSE)

# rds with all peaks tested in dream - normalised
saveRDS(dge, "dream_tested_peaks.rds")


# CSV per field in Venn diagram
write.csv2(class[ h1 & !hT1 & !hT2, ],             "DREAM_A_Lost.csv",            row.names = FALSE)
write.csv2(class[!h1 &  hT1 & !hT2, ],             "DREAM_B_Delayed.csv",         row.names = FALSE)
write.csv2(class[!h1 & !hT1 &  hT2, ],             "DREAM_C_NewlyInduced.csv",    row.names = FALSE)
write.csv2(class[ h1 &  hT1 & !hT2, ],  "DREAM_D_Shared_early_life.csv",      row.names = FALSE)
write.csv2(class[ h1 & !hT1 &  hT2, ],             "DREAM_E_Environment_responsive.csv",       row.names = FALSE)
write.csv2(class[!h1 &  hT1 &  hT2, ],             "DREAM_F_Emergent_combination.csv",       row.names = FALSE)
write.csv2(class[ h1 &  hT1 &  hT2, ],             "DREAM_G_All_three.csv",       row.names = FALSE)

# One CSV per model (model 2 contains both of its contrasts)
per_model <- list(model1 = res_1, model2 = res_2)

for (m in names(per_model)) {
  tab <- do.call(rbind, per_model[[m]])        # combine the contrasts of this model
  write.csv2(tab,                       paste0("dream_venn_", m, ".csv"),      row.names = FALSE)
  write.csv2(tab[tab$P.Value < 0.05, ], paste0("dream_venn_", m, "_p005.csv"), row.names = FALSE)
}

# 8. P-value histograms, one per contrast
# ==============================================================================
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for (k in names(resultat)) {
  hist(resultat[[k]]$P.Value, breaks = 20,
       main = k, xlab = "p-värde", col = "lightgray", border = "white")
  abline(h = n_peaks / 20, lty = 2, col = "red")   # expected height if no difference
}
par(mfrow = c(1, 1))





# 9.README 2.1 Sensitivity analysis: only batches where the compared groups both exist 
# ==============================================================================
# Crossed batches, taken from the batch x group table:
#   Model 1, Treat1 : batch 1, 3, 7
#   Model 2, Treat1 : batch 1, 3, 7
#   Model 2, Treat2 : batch 2, 3, 5, 7


sub_dge <- function(meta) dge[, match(rownames(meta), colnames(dge))]  # same samples, same order

mN  <- droplevels(meta_N[meta_N$batch %in% c("1", "3", "7"), ])
mR1 <- droplevels(meta_R[meta_R$batch %in% c("1", "3", "7"), ])
mR2 <- droplevels(meta_R[meta_R$batch %in% c("2", "3", "5", "7"), ])
mA  <- droplevels(meta_all[meta_all$batch != "2", ])
cat("Samples in sensitivity runs  M1:", nrow(mN), "| M2-T1:", nrow(mR1),
    "| M2-T2:", nrow(mR2))

sens <- c(
  run_dream(sub_dge(mN),  mN,  form_1, c(m1_Treat1 = "Treat1E - Treat1B"), "1 crossed"),
  run_dream(sub_dge(mR1), mR1, form_2, c(m2_Treat1 = "Treat1E - Treat1B"), "2 crossed Treat1"),
  run_dream(sub_dge(mR2), mR2, form_2, c(m2_Treat2 = "Treat2E"),           "2 crossed Treat2"))

# Compare main analysis vs sensitivity analysis, contrast by contrast
compare_tab <- do.call(rbind, lapply(names(sens), function(k) {
  main <- resultat[[k]]
  s    <- sens[[k]][rownames(main), ]                 # same peak order
  hit_main <- main$P.Value < 0.05
  hit_sens <- s$P.Value    < 0.05
  data.frame(Contrast        = k,
             expected_chance = round(nrow(main) * 0.05),
             p005_main       = sum(hit_main),
             p005_sens       = sum(hit_sens),
             hits_in_both    = sum(hit_main & hit_sens),
             same_direction  = sum(hit_main & hit_sens & sign(main$logFC) == sign(s$logFC)),
             cor_logFC       = round(cor(main$logFC, s$logFC, method = "spearman"), 2))
}))
print(compare_tab, row.names = FALSE)
write.csv2(compare_tab, "dream_venn_sensitivity.csv", row.names = FALSE)

# logFC main vs sensitivity, one plot per contrast
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for (k in names(sens)) {
  plot(resultat[[k]]$logFC, sens[[k]][rownames(resultat[[k]]), "logFC"],
       pch = 16, col = rgb(0, 0, 0, 0.2), main = k,
       xlab = "logFC all batches", ylab = "logFC crossed batches")
  abline(0, 1, col = "red"); abline(h = 0, v = 0, lty = 2)
}
par(mfrow = c(1, 1))
