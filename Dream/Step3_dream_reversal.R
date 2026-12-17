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


# 1. Keep only Reversal samples (taken after the switch) and make the groups
# ==============================================================================
meta_R <- droplevels(meta_all[meta_all$Reversal_lib == "Reversal", ])


# All four combinations: Treat1 + Treat2
meta_R$Combination <- factor(paste0(meta_R$Treat1, meta_R$Treat2, "_efter"),
                             levels = c("BB_efter", "BE_efter", "EB_efter", "EE_efter"))

# Only the environment in period 2
meta_R$Treatment2 <- factor(paste0(meta_R$Treat2, "_efter"),
                            levels = c("B_efter", "E_efter"))

# Early environment 
meta_R$Treat1 <- factor(meta_R$Treat1, levels = c("B", "E"))

# Makes categories (factors) from the variables used in the models
meta_R$batch  <- factor(meta_R$batch)
meta_R$Animal <- factor(meta_R$Animal)
meta_R$Sow    <- factor(meta_R$Sow)
meta_R$Sex    <- factor(meta_R$Sex)

rownames(meta_R) <- meta_R$NumberR

print(table(meta_R$Combination))                     # BB / BE / EB / EE
print(table(meta_R$Treatment2))                      # B_efter / E_efter
print(table(meta_R$Treatment2, meta_R$Combination))  
print(table(meta_R$batch, meta_R$Combination))       # which batches have which groups



# 2. Filtering and normalising (ONCE, shared by all models)
# ==============================================================================
# The filter uses Combination (smallest group = EB) ==> all three models test exactly the same peaks and can be compared.
counts <- as.matrix(main.count.table[, meta_R$NumberR])
rownames(counts) <- main.count.table$Geneid
stopifnot(identical(rownames(meta_R), colnames(counts)))  # stop if names/order differ

dge <- DGEList(counts)
cat("Peaks before filtering:", nrow(dge), "\n")

keep <- filterByExpr(dge, group = meta_R$Combination,
                     min.count = 1,
                     min.prop  = 0.5)
cat("Peaks after filtering:", sum(keep), "\n")

dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])

# Test: set e.g. test_n <- 2000 to try quickly, NA = all peaks
test_n <- NA
if (!is.na(test_n)) dge <- dge[1:min(test_n, nrow(dge)), ]

param <- SnowParam(4, "SOCK", progressbar = TRUE)


# 3. Function --> runs one model and returns one result table per contrast
# ==============================================================================
run_dream <- function(form, contrasts, model_name) {
  cat("\n================", model_name, "================\n")
  vobj <- voomWithDreamWeights(dge, form, meta_R, BPPARAM = param)
  L    <- makeContrastsDream(form, meta_R, contrasts = contrasts)
  fit  <- dream(vobj, form, meta_R, L = L, BPPARAM = param)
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
#    Direction everywhere: second group MINUS first -> positive logFC = higher
#    in the group written first in the contrast (E, or the later combination)
# ==============================================================================

# 1a: E vs B in treatment 2, Treat1 ignored 
form_1a <- ~ 0 + Treatment2 + batch + Sex + (1 | Sow)
res_1a  <- run_dream(form_1a,
                     c(m1a_E_vs_B = "Treatment2E_efter - Treatment2B_efter"),
                     "1a")

# 1b: E vs B in period 2, adjusted for Treat1 
form_1b <- ~ 0 + Treatment2 + Treat1 + batch + Sex + (1 | Sow)
res_1b  <- run_dream(form_1b,
                     c(m1b_E_vs_B_adjTreat1 = "Treatment2E_efter - Treatment2B_efter"),
                     "1b")

# --- 3: the four combinations -------------------------------------------------
form_2 <- ~ 0 + Combination + batch + Sex + (1 | Sow)
res_2  <- run_dream(form_2, c(
  # pairwise
  m2_BE_vs_BB = "CombinationBE_efter - CombinationBB_efter",  # B-raised: moved to E vs stayed
  m2_EE_vs_EB = "CombinationEE_efter - CombinationEB_efter",  # E-raised: stayed vs moved to B
  m2_EB_vs_BB = "CombinationEB_efter - CombinationBB_efter",  # same late env (B), different early
  m2_EE_vs_BE = "CombinationEE_efter - CombinationBE_efter",  # same late env (E), different early
  m2_EE_vs_BB = "CombinationEE_efter - CombinationBB_efter",  # never switched
  m2_EB_vs_BE = "CombinationEB_efter - CombinationBE_efter",  # both switched, opposite ways
  # questions A, B, C (each uses all four groups)
  m2_A_early_env = "(CombinationEB_efter + CombinationEE_efter)/2 - (CombinationBB_efter + CombinationBE_efter)/2",
  m2_B_late_env  = "(CombinationBE_efter + CombinationEE_efter)/2 - (CombinationBB_efter + CombinationEB_efter)/2",
  m2_C_interaction = "(CombinationEE_efter - CombinationEB_efter) - (CombinationBE_efter - CombinationBB_efter)"),
  "3")


# 5. Summary for all contrasts
# ==============================================================================
resultat <- c(res_1a, res_1b, res_2)
n_peaks  <- nrow(resultat[[1]])

cat(sprintf("\nTested peaks: %d | expected by chance: p<0.05 = %.0f, p<0.005 = %.0f, p<0.0005 = %.1f\n\n",
            n_peaks, n_peaks * 0.05, n_peaks * 0.005, n_peaks * 0.0005))

summary_tab <- do.call(rbind, lapply(names(resultat), function(k) {
  r <- resultat[[k]]
  data.frame(Kontrast   = k,
             p_0.05     = sum(r$P.Value < 0.05),
             p_0.005    = sum(r$P.Value < 0.005),
             p_0.0005   = sum(r$P.Value < 0.0005),
             FDR_0.05   = sum(r$adj.P.Val < 0.05),
             min_FDR    = round(min(r$adj.P.Val), 2),
             higher_first  = sum(r$P.Value < 0.05 & r$logFC > 0),
             higher_second = sum(r$P.Value < 0.05 & r$logFC < 0))
}))
print(summary_tab, row.names = FALSE)


# 6. Save
# ==============================================================================
all_res <- do.call(rbind, resultat)
write.csv2(all_res,                         "dream_step2_all_models.csv",      row.names = FALSE)
write.csv2(all_res[all_res$P.Value < 0.05, ], "dream_step2_all_models_p005.csv", row.names = FALSE)
write.csv2(summary_tab,                     "dream_step2_summary.csv",         row.names = FALSE)


# 7. P-value histograms, one per contrast (11 in total)
# ==============================================================================
par(mfrow = c(3, 4), mar = c(4, 4, 2, 1))
for (k in names(resultat)) {
  hist(resultat[[k]]$P.Value, breaks = 20,
       main = k, xlab = "p-värde", col = "lightgray", border = "white", cex.main = 0.8)
  abline(h = n_peaks / 20, lty = 2, col = "red")   # expected height if no difference
}
par(mfrow = c(1, 1))
