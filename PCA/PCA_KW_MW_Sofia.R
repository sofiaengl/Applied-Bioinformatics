###################
#### Load data ####
###################

# Load normalized expression data
load("main.counts.tmm_normalized.rda")

# Load required packages
library(ggplot2) # For PCA visualization
library(ggrepel) # For non-overlapping sample labels
library(pheatmap) # For clustering
library(dendextend) # For coloring the clusters
library(dplyr) # For Kruskal-Wallis test

# Load sample metadata
metadata <- read.table("pig_pheno_analysis.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)



###############################################################################
#### Extract numeric sample columns and exclude genomic annotation columns ####
###############################################################################

# Define annotation columns from metadata:
metadata_columns <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")

# Identify sample columns (numberR):
sample_columns <- setdiff(names(final_df)[sapply(final_df, is.numeric)], metadata_columns)

# Convert sample counts to a matrix:
counts_matrix <- as.matrix(final_df[, sample_columns]) 

  # Sample names match metadata so no cleaning of the file is needed such as removing prefixes and file extensions.

# Set genomic region names
rownames(counts_matrix) <- final_df$Geneid

# Clean sample IDs
metadata$NumberR <- trimws(metadata$NumberR)
metadata$Treat_tot <- trimws(metadata$Treat_tot)


#######################################################
#### Match samples between count data and metadata ####
#######################################################

# Identify shared samples:
common_samples <- intersect(colnames(counts_matrix), metadata$NumberR) 

# Keep matched samples in the correct order:
counts_matrix <- counts_matrix[, common_samples, drop = FALSE]

# Match metadata to count matrix order:
metadata_countmatrix_matched <- metadata[match(common_samples, metadata$NumberR), ] 

# Set the rownames to the NumberR names
rownames(metadata_countmatrix_matched) <- metadata_countmatrix_matched$NumberR

# Verify sample alignment
stopifnot(identical(colnames(counts_matrix), rownames(metadata_countmatrix_matched)))

# Remove samples without treatment information (BRAIN)
keep_samples <- !is.na(metadata_countmatrix_matched$Treat_tot) & metadata_countmatrix_matched$Treat_tot != ""
counts_matrix <- counts_matrix[, keep_samples, drop = FALSE]
metadata_countmatrix_matched <- metadata_countmatrix_matched[keep_samples, ]

# Convert categorical variables to factors
factor_columns <- c("batch", "Sex", "Sow", "Treat_tot", "Reversal_lib")

metadata_countmatrix_matched[factor_columns] <- lapply(metadata_countmatrix_matched[factor_columns], factor)



################################
#### Experimental design QC ####
################################

# Inspect treatment distribution across batches
table(metadata_countmatrix_matched$batch, metadata_countmatrix_matched$Treat_tot)

# Inspect treatment distribution across sows
table(metadata_countmatrix_matched$Sow, metadata_countmatrix_matched$Treat_tot)

# Inspect repeated animals
table(table(metadata_countmatrix_matched$Animal))

# Inspect sample distribution
table(metadata_countmatrix_matched$Reversal_lib, metadata_countmatrix_matched$Treat_tot)



###########################################
#### Filter and transform data for PCA ####
###########################################

# Apply log2 transformation:
log_expression <- log2(counts_matrix + 1) 

# Calculate variance for each genomic region:
row_variance <- apply(log_expression, 1, var) 

# Identify regions with non-zero variance:
variable_regions <- row_variance > 0 

# Remove zero-variance regions:
log_expression <- log_expression[variable_regions, , drop = FALSE] 

# Keep variances for filtered regions:
row_variance <- row_variance[variable_regions]

# Select 5000 variable regions:
top_n_variable_regions <- min(5000, length(row_variance)) 

# Identify the most variable regions:
top_peaks <- order(row_variance, decreasing = TRUE)[seq_len(top_n_variable_regions)] 

# Transpose so samples are rows and regions are columns:
pca_input <- t(log_expression[top_peaks, ]) 



#####################
#### Perform PCA ####
#####################

# Run PCA with centering and scaling:
pca_result <- prcomp(pca_input, center = TRUE, scale. = TRUE) 
  # Contains_ PC-coordinates for each sample, explained variance, loadings - which regions that drive each component, means and scalingfactors.

# Calculate explained variance percentages of sample columns:
percent_variance <- round(100 * pca_result$sdev^2 / sum(pca_result$sdev^2), 1) 

# Add the first five principal components to metadata:
pca_metadata <- cbind(metadata_countmatrix_matched, as.data.frame(pca_result$x[, 1:5])) 

# Convert categorical variables to factors- Define categorical variables:
factor_columns <- c("batch", "Sex", "Sow", "Treat_tot", "Reversal_lib") 

# Convert categorical variables to factors:
pca_metadata[factor_columns] <- lapply(pca_metadata[factor_columns], factor) 



######################################
#### Define PCA plotting function ####
######################################

# Define PCA plotting function with outlier filtering
plot_pca <- function(color_variable, plot_title, max_distance = Inf) {
  
# Calculate the distance of each sample from the PCA center
pca_metadata$distance <- sqrt((pca_metadata$PC1 - mean(pca_metadata$PC1))^2 + (pca_metadata$PC2 - mean(pca_metadata$PC2))^2)
  
# Keep samples within the selected distance
pca_filtered <- pca_metadata[pca_metadata$distance <= max_distance, ]
  
# Generate PCA plot
ggplot(pca_filtered, aes(x = PC1, y = PC2, color = .data[[color_variable]])) +
    geom_point(size = 3, alpha = 0.9) + geom_text_repel(aes(label = NumberR), size = 3, max.overlaps = Inf) +
    labs(title = plot_title,
         x = paste0("PC1 (", percent_variance[1], "% variance)"),
         y = paste0("PC2 (", percent_variance[2], "% variance)"), 
         color = color_variable) + theme_minimal(base_size = 22)}



###########################################################################
#### Generate and display all PCA plots colored by different variables ####
###########################################################################

# Define variables used for coloring:
plot_by_color <- c("batch", "Reversal_lib", "Sex", "Sow", "Treat_tot") 

# Define plot titles:
plot_titles <- c("Batch (Technical)", "Normal vs Reversal", "Sex (Biological)", "Sow/Litter (Biological)", "Environmental Treatment (BB, BE, EB, EE)") 

  # Default: no outlier removal
  # Change max_distance to a finite value if desired

for (i in seq_along(plot_by_color)) {
  print(plot_pca(plot_by_color[i], paste("PCA - Colored by", plot_titles[i]), max_distance = Inf ))}



#############################
#### Statistical Control ####
#############################

summary(aov(PC1 ~ batch, data = pca_metadata))
summary(aov(PC1 ~ Sow, data = pca_metadata))
summary(aov(PC1 ~ Sex, data = pca_metadata))
summary(aov(PC1 ~ Reversal_lib, data = pca_metadata))
summary(aov(PC1 ~ Treat_tot, data = pca_metadata))



####################
#### CLUSTERING ####
####################

# Calculate sample distance matrix, Calculate Euclidean distances between samples
sample_distance <- dist(pca_input, method = "euclidean")

# Perform hierarchical clustering using Ward's method
hierarchical_cluster <- hclust(sample_distance, method = "ward.D2")

# Plot sample dendrogram
plot(hierarchical_cluster, labels = metadata_countmatrix_matched$NumberR, main = "Hierarchical Clustering of Samples", cex = 0.6)



############################
#### Sample annotations ####
############################

# Define sample annotations
sample_annotation <- data.frame(
  Batch = metadata_countmatrix_matched$batch,
  Timepoint = metadata_countmatrix_matched$Reversal_lib,
  Sex = metadata_countmatrix_matched$Sex,
  Sow = metadata_countmatrix_matched$Sow,
  Treatment = metadata_countmatrix_matched$Treat_tot)

# Use sample IDs as row names
rownames(sample_annotation) <- metadata_countmatrix_matched$NumberR

# Calculate sample-to-sample correlations
sample_correlation <- cor(t(pca_input))

# Plot clustered heatmap
pheatmap(sample_correlation, annotation_col = sample_annotation, annotation_row = sample_annotation, clustering_method = "ward.D2", main = "Hierarchical Clustering of Samples")



#############################
#### Kruskal-Wallis Test ####
#############################

  # Non-parametric equivalent of one-way ANOVA

# Define treatment groups
treat_factor <- factor(metadata_countmatrix_matched$Treat_tot)

# Keep regions present in at least the smallest group size
minimum_group_size <- min(table(treat_factor))

# Save peak information
peak_information <- final_df[, c("Geneid", "Chr", "Start", "End")]

# Run Kruskal-Wallis test for each region:
kw_results <- lapply(seq_len(nrow(counts_matrix)), function(i) {values <- as.numeric(counts_matrix[i, ])

if(length(unique(values)) <= 1) {return(c(Statistic = NA, Pvalue = NA))}
  test <- suppressWarnings(kruskal.test(values ~ treat_factor))

c(Statistic = unname(test$statistic), Pvalue = test$p.value)})

# Convert results to data frame:
kw_results <- as.data.frame(do.call(rbind, kw_results))
kw_results <- cbind(Peak = rownames(counts_matrix), kw_results)

# Calculate FDR and add peak coordinates:
kw_results <- kw_results %>% mutate(FDR = p.adjust(Pvalue, method = "BH")) %>%
  left_join(peak_information, by = c("Peak" = "Geneid")) %>% arrange(Pvalue)

# Display top hits:
head(kw_results, 20)

# Summary:
cat("Regions with p < 0.05:", sum(kw_results$Pvalue < 0.05, na.rm = TRUE), "\n")
cat("Regions with FDR < 0.05:", sum(kw_results$FDR < 0.05, na.rm = TRUE), "\n")

# Plot p-value distribution:
hist(kw_results$Pvalue, breaks = 30, main = "Kruskal-Wallis p-values by Treat_tot", xlab = "P-value", col = "hotpink")



####################################
#### Pairwise Mann-Whitney Test ####
####################################

# Select significant peaks from Kruskal-Wallis
significant_peaks <- kw_results$Peak[kw_results$FDR < 0.05]

# Keep significant peaks only
counts_mw <- counts_matrix[rownames(counts_matrix) %in% significant_peaks,
  , drop = FALSE]

# Define treatment groups
groups <- c("BB", "BE", "EB", "EE")

# Generate all pairwise comparisons
comparisons <- combn(groups, 2, simplify = FALSE)

# Store results
mw_results <- list()

for(comp in comparisons){
  # Select samples belonging to current comparison
  keep_samples <- metadata_countmatrix_matched$Treat_tot %in% comp

  counts_subset <- counts_mw[, keep_samples, drop = FALSE]
  
  group_factor <- factor(metadata_countmatrix_matched$Treat_tot[keep_samples])
  
  # Mann-Whitney test for each peak
  pvalues <- apply(counts_subset, 1, function(x){
                     if(length(unique(x)) <= 1)
                       return(NA)
                     suppressWarnings(wilcox.test(x ~ group_factor)$p.value)})
  
  # Save results
  mw_results[[paste(comp, collapse = "_vs_")]] <-
    data.frame(
      Peak = rownames(counts_subset),
      Comparison = paste(comp, collapse = " vs "),
      Pvalue = pvalues,
      FDR = p.adjust(pvalues, method = "BH"))}

# Combine all comparisons
mw_results <- bind_rows(mw_results)

# Show significant results
mw_results %>% filter(FDR < 0.05) %>% arrange(FDR)

mw_results %>% group_by(Comparison) %>% 
  summarise(Tested = sum(!is.na(Pvalue)), Significant_FDR05 = sum(FDR < 0.05, na.rm = TRUE),) %>% arrange(desc(Significant_FDR05))
