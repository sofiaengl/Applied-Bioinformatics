rm(list = ls())

library("variancePartition")
library("edgeR")
library("BiocParallel")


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

# remove samples without a known early treatment (BRAIN)
meta_all <- meta_all[!is.na(meta_all$Treat1) & meta_all$Treat1 != "", ]


# 1. Variables and groups
# ==============================================================================
# Reversal_lib = time point: Normal = during environment 1, Reversal = during environment 2
meta_all$Reversal_lib <- factor(meta_all$Reversal_lib, levels = c("Normal", "Reversal"))

# Treat1 = environment1 , Treat2 = environment
meta_all$Treat1 <- factor(meta_all$Treat1, levels = c("B", "E"))
meta_all$Treat2 <- factor(ifelse(meta_all$Reversal_lib == "Reversal", meta_all$Treat2, NA),
                          levels = c("B", "E"))

# Group = what the sample had experienced when it was taken (only used by the filter)
meta_all$Group <- ifelse(meta_all$Reversal_lib == "Normal",
                         paste0(meta_all$Treat1, "_fore"),
                         paste0(meta_all$Treat1, meta_all$Treat2, "_efter"))

# Makes categories from the variables used in model
meta_all$batch  <- factor(meta_all$batch)
meta_all$Animal <- factor(meta_all$Animal)
meta_all$Sow    <- factor(meta_all$Sow)
meta_all$Sex    <- factor(meta_all$Sex)

rownames(meta_all) <- meta_all$NumberR

# Which samples belong to which time point
isN <- meta_all$Reversal_lib == "Normal"
isR <- meta_all$Reversal_lib == "Reversal"
cat("Normal:", sum(isN), "| Reversal:", sum(isR), "| total:", nrow(meta_all), "\n")  # should be 76 | 49 | 125

print(table(meta_all$Group))                                        # samples per group
print(table(batch = meta_all$batch, lib = meta_all$Reversal_lib))   # batch vs time point
print(table(batch = meta_all$batch, group = meta_all$Group))        # batch vs group
cat("Pigs with both a Normal and a Reversal sample:", sum(table(meta_all$Animal) > 1), "\n")


# 2. Filtering and normalising (ONCE, shared by all models)
# ==============================================================================
counts <- as.matrix(main.count.table[, meta_all$NumberR])
rownames(counts) <- main.count.table$Geneid
stopifnot(identical(rownames(meta_all), colnames(counts)))  # stop if names/order differ

dge <- DGEList(counts)
cat("Peaks before filtering:", nrow(dge), "\n")

# Filter each time point separately and keep peaks that pass in BOTH
# -> all models test the same peaks, and every peak is measured well at both time points
keep_N <- filterByExpr(dge[, isN], group = factor(meta_all$Group[isN]),
                       min.count = 1, min.prop = 0.5)
keep_R <- filterByExpr(dge[, isR], group = factor(meta_all$Group[isR]),
                       min.count = 1, min.prop = 0.5)
keep <- keep_N & keep_R
cat("Pass Normal:", sum(keep_N), "| pass Reversal:", sum(keep_R),
    "| pass both (kept):", sum(keep), "\n")

# Normalise ONCE on all samples (README 3.2), then split by columns
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])

# Test: set e.g. test_n <- 2000 to try quickly, NA = all peaks
test_n <- NA
if (!is.na(test_n)) dge <- dge[1:min(test_n, nrow(dge)), ]

# Split into the subsets used by model 1 and model 2 (norm.factors are kept)
meta_N <- droplevels(meta_all[isN, ])
meta_R <- droplevels(meta_all[isR, ])
dge_N  <- dge[, isN]
dge_R  <- dge[, isR]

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
    r$Kontrast <- k
    r$Modell   <- model_name
    res[[k]] <- r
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
#   m2_Treat1: is the early-environment effect still there?  (persistent)
#   m2_Treat2: has the late environment created a new effect? (newly induced)
#   With ~ 0 only the first factor gets one column per level, so Treat2 only has
#   "Treat2E", which already is E - B
e
res_2  <- run_dream(dge_R, meta_R, form_2,
                    c(m2_Treat1 = "Treat1E - Treat1B",
                      m2_Treat2 = "Treat2E"),
                    "2")

# Model 3: time (all samples, 125)
#   (1 | Animal) because 27 pigs have one sample at each time point
#   Batch 2 only has one time point -> it does not contribute to the time contrast
form_3 <- ~ 0 + Reversal_lib + batch + Sex + (1 | Animal) + (1 | Sow)
res_3  <- run_dream(dge, meta_all, form_3,
                    c(m3_Time = "Reversal_libReversal - Reversal_libNormal"),
                    "3")


# 5. Summary for all contrasts
# ==============================================================================
resultat <- c(res_1, res_2, res_3)
n_peaks  <- nrow(resultat[[1]])

cat(sprintf("\nTested peaks: %d | expected by chance: p<0.05 = %.0f, p<0.005 = %.0f, p<0.0005 = %.1f\n\n",
            n_peaks, n_peaks * 0.05, n_peaks * 0.005, n_peaks * 0.0005))

summary_tab <- do.call(rbind, lapply(names(resultat), function(k) {
  r <- resultat[[k]]
  data.frame(Kontrast       = k,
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
r3  <- resultat$m3_Time[peaks, ]

h1  <- r1$P.Value  < 0.05     # early env, before
hT1 <- rT1$P.Value < 0.05     # early env, after
hT2 <- rT2$P.Value < 0.05     # late env, after
h3  <- r3$P.Value  < 0.05     # time
same_dir <- sign(r1$logFC) == sign(rT1$logFC)

venn_counts <- c(
  A_lost          = sum( h1 & !hT1 & !hT2),
  B_delayed       = sum(!h1 &  hT1 & !hT2),
  C_newly_induced = sum(!h1 & !hT1 &  hT2),
  D_M1_and_T1     = sum( h1 &  hT1 & !hT2),
  D_persistent    = sum( h1 &  hT1 & !hT2 &  same_dir),   # part of D, same direction
  E_M1_and_T2     = sum( h1 & !hT1 &  hT2),
  F_T1_and_T2     = sum(!h1 &  hT1 &  hT2),
  G_all_three     = sum( h1 &  hT1 &  hT2),
  Time_M3         = sum(h3))
print(venn_counts)
cat(sprintf("Expected persistent (same direction) by chance ≈ %.1f\n", n_peaks * 0.05 * 0.05 / 2))

print(fisher.test(table(h1, hT1)))                          # M1 / M2-T1 overlap vs chance
print(cor.test(r1$logFC, rT1$logFC, method = "spearman"))   # does the early pattern carry over?

klass <- data.frame(Peak = peaks,
                    m1_logFC = r1$logFC,  m1_p = r1$P.Value,
                    m2T1_logFC = rT1$logFC, m2T1_p = rT1$P.Value,
                    m2T2_logFC = rT2$logFC, m2T2_p = rT2$P.Value,
                    m3_logFC = r3$logFC,  m3_p = r3$P.Value,
                    M1 = h1, M2_T1 = hT1, M2_T2 = hT2, M3 = h3,
                    same_direction_M1_T1 = same_dir)

# Venn diagram: which peaks are significant (p < 0.05) in which contrast
venn_mat <- cbind(m1_Treat1 = h1,
                  m2_Treat1 = hT1,
                  m2_Treat2 = hT2) * 1          # TRUE/FALSE -> 1/0

vc <- limma::vennCounts(venn_mat)
print(vc)                                       # the counts as a table

limma::vennDiagram(vc,
                   circle.col = c("steelblue", "purple", "darkgreen"),
                   main = "Peaks with p < 0.05")


# 7. Save
# ==============================================================================
all_res <- do.call(rbind, resultat)
write.csv2(all_res,                           "dream_venn.csv",      row.names = FALSE)
write.csv2(all_res[all_res$P.Value < 0.05, ], "dream_venn_p005.csv", row.names = FALSE)
write.csv2(summary_tab,                       "dream_venn_summary.csv",         row.names = FALSE)
write.csv2(klass,                             "dream_venn_classes.csv",         row.names = FALSE)

# One CSV per model (model 2 contains both of its contrasts)
per_model <- list(model1 = res_1, model2 = res_2, model3 = res_3)

for (m in names(per_model)) {
  tab <- do.call(rbind, per_model[[m]])        # combine the contrasts of this model
  write.csv2(tab,                       paste0("dream_venn_", m, ".csv"),      row.names = FALSE)
  write.csv2(tab[tab$P.Value < 0.05, ], paste0("dream_venn_", m, "_p005.csv"), row.names = FALSE)
}

# 8. P-value histograms, one per contrast (4 in total)
# ==============================================================================
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for (k in names(resultat)) {
  hist(resultat[[k]]$P.Value, breaks = 20,
       main = k, xlab = "p-värde", col = "lightgray", border = "white")
  abline(h = n_peaks / 20, lty = 2, col = "red")   # expected height if no difference
}
par(mfrow = c(1, 1))

# Early-environment logFC before vs after the switch
plot(r1$logFC, rT1$logFC, pch = 16, col = rgb(0, 0, 0, 0.2),
     xlab = "logFC Treat1 before (m1)", ylab = "logFC Treat1 after (m2_Treat1)")
abline(h = 0, v = 0, lty = 2)




# 9. Sensitivity analysis: only batches where the compared groups both exist (README 2.1)
# ==============================================================================
# Crossed batches, taken from the batch x group table:
#   Model 1, Treat1 : batch 1, 3, 7
#   Model 2, Treat1 : batch 1, 3, 7
#   Model 2, Treat2 : batch 2, 3, 5, 7
#   Model 3, Time   : all except batch 2

sub_dge <- function(meta) dge[, match(rownames(meta), colnames(dge))]  # same samples, same order

mN  <- droplevels(meta_N[meta_N$batch %in% c("1", "3", "7"), ])
mR1 <- droplevels(meta_R[meta_R$batch %in% c("1", "3", "7"), ])
mR2 <- droplevels(meta_R[meta_R$batch %in% c("2", "3", "5", "7"), ])
mA  <- droplevels(meta_all[meta_all$batch != "2", ])
cat("Samples in sensitivity runs  M1:", nrow(mN), "| M2-T1:", nrow(mR1),
    "| M2-T2:", nrow(mR2), "| M3:", nrow(mA), "\n")

sens <- c(
  run_dream(sub_dge(mN),  mN,  form_1, c(m1_Treat1 = "Treat1E - Treat1B"), "1 crossed"),
  run_dream(sub_dge(mR1), mR1, form_2, c(m2_Treat1 = "Treat1E - Treat1B"), "2 crossed Treat1"),
  run_dream(sub_dge(mR2), mR2, form_2, c(m2_Treat2 = "Treat2E"),           "2 crossed Treat2"),
  run_dream(sub_dge(mA),  mA,  form_3,
            c(m3_Time = "Reversal_libReversal - Reversal_libNormal"),      "3 crossed"))

# Compare main analysis vs sensitivity analysis, contrast by contrast
compare_tab <- do.call(rbind, lapply(names(sens), function(k) {
  main <- resultat[[k]]
  s    <- sens[[k]][rownames(main), ]                 # same peak order
  hit_main <- main$P.Value < 0.05
  hit_sens <- s$P.Value    < 0.05
  data.frame(Kontrast        = k,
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


