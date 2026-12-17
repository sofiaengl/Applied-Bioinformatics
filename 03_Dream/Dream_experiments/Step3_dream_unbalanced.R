rm(list=ls())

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


# 1. Treatment = what the sample had experienced when it was taken (treatment)
#    Normal-sample (före switch) -> B_före / E_före,  R-prov (after switch) -> BB/BE/EB/EE
# ==============================================================================
#picks out all samples from treatment 1 

meta_all$Treatment <- ifelse(meta_all$Reversal_lib == "Normal",
                             paste0(meta_all$Treat1, "_före"),    # B_före / E_före
                             paste0(meta_all$Treat1, meta_all$Treat2, "_efter"))

# Makes categories (factors) from the variables used in the model 
meta_all$Treatment <- factor(meta_all$Treatment,
                             levels = c("B_före", "E_före",
                                        "BB_efter", "BE_efter", "EB_efter", "EE_efter"))

# Makes categories (factors) from the variables used in the model 
meta_all$batch  <- factor(meta_all$batch)
meta_all$Animal <- factor(meta_all$Animal)
meta_all$Sow    <- factor(meta_all$Sow)      
meta_all$Sex    <- factor(meta_all$Sex)      

rownames(meta_all) <- meta_all$NumberR

print(table(meta_all$Treatment))             # nr samples per treatment
print(table(meta_all$Treatment, meta_all$Treat_tot))


# 2. Filtering and Normalising
# ==============================================================================
counts <- as.matrix(main.count.table[, meta_all$NumberR])
rownames(counts) <- main.count.table$Geneid  # The peaks are named 


stopifnot(identical(rownames(meta_all), colnames(counts)))  # stop if sample names/order differ between metadata and counts


dge <- DGEList(counts)
cat("Peaks before filtering:", nrow(dge), "\n")

# Mild filter 
grp <- droplevels(meta_all$Treatment)
print(table(grp))   

# cpm(dge) converts the raw matrix to cpm values, reduces the effect of sequence depth bias

keep <- filterByExpr(dge, group = grp,
                     min.count = 2,    
                     min.prop  = 0.5) 

cat("Peaks after filtering:", sum(keep), "\n")


dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])



# Test: first try running with 2000 peaks to make sure it works
# set test_n <- NA to run all peaks
test_n <- NA
if (!is.na(test_n)) dge <- dge[1:min(test_n, nrow(dge)), ]



# 3. Model: treatment + batch.+ sex --> fixed effect, sow as random effect
# ==============================================================================
form  <- ~ 0 + Treatment + batch + Sex + (1 | Sow) + (1 | Animal)
param <- SnowParam(4, "SOCK", progressbar = TRUE)  # run in parallel on 4 cores (separate R processes), show progress bar

vobj <- voomWithDreamWeights(dge, form, meta_all, BPPARAM = param)  # counts -> log2-CPM + precision weights
# (low counts = lower weight), estimated with the mixed model

# 4. Comparison: ALL combinations of two treatments is created using a for-loop (15)
# ==============================================================================
comparisons <- c(
  # B före vs. each group after
  B_före_vs_BB_efter = "TreatmentB_före - TreatmentBB_efter",
  B_före_vs_EB_efter = "TreatmentB_före - TreatmentEB_efter",
  B_före_vs_BE_efter = "TreatmentB_före - TreatmentBE_efter",
  B_före_vs_EE_efter = "TreatmentB_före - TreatmentEE_efter",
  # E före vs. each group after
  E_före_vs_BB_efter = "TreatmentE_före - TreatmentBB_efter",
  E_före_vs_EB_efter = "TreatmentE_före - TreatmentEB_efter",
  E_före_vs_BE_efter = "TreatmentE_före - TreatmentBE_efter",
  E_före_vs_EE_efter = "TreatmentE_före - TreatmentEE_efter")


# OBS: compare between a *_före treatment and a R treatments (t.ex. BE_vs_B_före)

L <- makeContrastsDream(form, meta_all, contrasts = comparisons)

fit <- dream(vobj, form, meta_all, L = L, BPPARAM = param)  # fit the mixed model to each peak and estimate the contrasts
fit <- variancePartition::eBayes(fit)                       # empirical Bayes: borrow information across peaks -> stable variances and p-values


# 5. Result for each combination
# ==============================================================================
resultat <- list()

for (k in colnames(L)) {
  r <- variancePartition::topTable(fit, coef = k, number = Inf)     # all peaks for contrast k
  r$Peak     <- rownames(r)
  r$Kontrast <- k
  resultat[[k]] <- r
  
  cat(sprintf("%-16s testade = %d | FDR < 0.05 = %d | p < 0.05 = %d |p < 0.005 = %d |p < 0.0005 = %d | minsta FDR = %.2f\n",
              k, nrow(r),
              sum(r$adj.P.Val < 0.05),
              sum(r$P.Value < 0.05),
              sum(r$P.Value < 0.005),
              sum(r$P.Value < 0.0005),
              min(r$adj.P.Val)))
}

# Save all results
write.csv2(do.call(rbind, resultat), "dream_step3.csv", row.names = FALSE)

# Save significant results
all_res <- do.call(rbind, resultat)

p_res   <- all_res[all_res$P.Value < 0.05, ]
cat("Expected by chance alone:", round(0.05 * nrow(all_res)), "\n")

write.csv2(p_res, "dream_step3_p005_.csv", row.names = FALSE)



# 6. P value histogram, one per combination
# ==============================================================================
par(mfrow = c(4, 4), mar = c(4, 4, 2, 1))      # 4 x 4 squares 
for (k in names(resultat)) {
  hist(resultat[[k]]$P.Value, breaks = 20,
       main = k, xlab = "p-värde", col = "lightgray", border = "white")
  abline(h = nrow(resultat[[k]]) / 20, lty = 2, col = "red")   # expected hight of no difference
}
par(mfrow = c(1, 1))

