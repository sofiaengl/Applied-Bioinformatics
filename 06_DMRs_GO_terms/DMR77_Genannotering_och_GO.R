# ============================================================
# DMR77: GENE ANNOTATION + GO ENRICHMENT
# Sus scrofa Sscrofa11.1
# Ensembl release 115

# Output directory:
# DMR77_GO_analysis

# Output files: 
# DMR77_gene_information.csv 
  # - Information om de unika generna från Ensembl: gen-ID, gennamn och genbeskrivning.
# DMR77_nearest_genes_annotated.csv	
  # - Dina ursprungliga nearest gene-data kompletterade med geninformation från Ensembl.
# DMR77_all_pig_GO_annotations.csv	
  # - Alla GO-annoteringar för grisgener från Ensembl release 115.
# GO_Biological_Process.csv	
  # - GO-anrikningsresultat för Biological Process (BP).
# GO_Molecular_Function.csv	
  # - GO-anrikningsresultat för Molecular Function (MF).
# GO_Cellular_Component.csv	
  # - GO-anrikningsresultat för Cellular Component (CC).
# GO_all_results.csv	
  # - Samtliga GO-anrikningsresultat (BP, MF och CC) samlade i en fil.
# ============================================================


# ------------------------------------------------------------
# 1. INSTALLERA OCH LADDA PAKET
# ------------------------------------------------------------

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

packages <- c("biomaRt", "clusterProfiler")

for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p, ask = FALSE, update = FALSE)
  }
}

library(biomaRt)
library(clusterProfiler)


# ------------------------------------------------------------
# 2. SKAPA RESULTATKATALOG
# ------------------------------------------------------------

output_dir <- file.path(getwd(), "DMR77_GO_analysis")

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ------------------------------------------------------------
# 3. LÄS IN NÄRMASTE GENER
# ------------------------------------------------------------

nearest <- read.csv(
  "DMR77_nearest_genes.csv",
  stringsAsFactors = FALSE
)

# Ta bort saknade gen-ID:n
nearest <- nearest[
  !is.na(nearest$gene_id) & nearest$gene_id != "",
]

# Unika gen-ID:n
genes <- unique(nearest$gene_id)

cat("Antal peak-rader med gen-ID:", nrow(nearest), "\n")
cat("Antal unika gener:", length(genes), "\n")


# ------------------------------------------------------------
# 4. ANSLUT TILL ENSEMBL RELEASE 115
# ------------------------------------------------------------

cat("Ansluter till Ensembl...\n")

mart <- useEnsembl(
  biomart = "genes",
  dataset = "sscrofa_gene_ensembl",
  version = 115
)

cat("Ensembl-anslutning klar!\n")


# ------------------------------------------------------------
# 5. HÄMTA INFORMATION OM DE 11 GENERNA
# ------------------------------------------------------------

gene_info <- getBM(
  attributes = c(
    "ensembl_gene_id",
    "external_gene_name",
    "description"
  ),
  filters = "ensembl_gene_id",
  values = genes,
  mart = mart
)

# Säkerställ en rad per gen
gene_info <- unique(gene_info)

cat("Gener hämtade från Ensembl:", nrow(gene_info), "\n")

# Koppla geninformation till närmaste peak
nearest_annotated <- merge(
  nearest,
  gene_info,
  by.x = "gene_id",
  by.y = "ensembl_gene_id",
  all.x = TRUE
)

# Spara
write.csv(
  gene_info,
  file.path(output_dir, "DMR77_gene_information.csv"),
  row.names = FALSE
)

write.csv(
  nearest_annotated,
  file.path(output_dir, "DMR77_nearest_genes_annotated.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 6. KONTROLLERA ATT GO-ATTRIBUT FINNS
# ------------------------------------------------------------

available_attributes <- listAttributes(mart)$name

required_attributes <- c(
  "ensembl_gene_id",
  "go_id",
  "name_1006",
  "namespace_1003"
)

missing_attributes <- setdiff(
  required_attributes,
  available_attributes
)

if (length(missing_attributes) > 0) {
  stop(
    "Följande GO-attribut saknas i Ensembl: ",
    paste(missing_attributes, collapse = ", ")
  )
}


# ------------------------------------------------------------
# 7. HÄMTA GO-ANNOTERINGAR FÖR ALLA GRISGENER
# ------------------------------------------------------------

cat("Hämtar GO-annoteringar från Ensembl...\n")

go_all <- getBM(
  attributes = c(
    "ensembl_gene_id",
    "go_id",
    "name_1006",
    "namespace_1003"
  ),
  mart = mart
)

# Ta bort rader utan GO-ID eller gen-ID
go_all <- go_all[
  !is.na(go_all$ensembl_gene_id) &
    go_all$ensembl_gene_id != "" &
    !is.na(go_all$go_id) &
    go_all$go_id != "" &
    !is.na(go_all$namespace_1003) &
    go_all$namespace_1003 != "",
]

go_all <- unique(go_all)

cat("Antal GO-annoteringar:", nrow(go_all), "\n")
cat(
  "Antal gener med GO-annotering:",
  length(unique(go_all$ensembl_gene_id)),
  "\n"
)

write.csv(
  go_all,
  file.path(output_dir, "DMR77_all_pig_GO_annotations.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 8. FÖRBERED GO-DATA OCH BAKGRUND
# ------------------------------------------------------------

# Kandidatgener som faktiskt har GO-annotering
genes_with_GO <- intersect(
  genes,
  unique(go_all$ensembl_gene_id)
)

# Bakgrund: alla gener med GO-annotering i Ensembl 115
background_genes <- unique(go_all$ensembl_gene_id)

cat(
  "Kandidatgener med GO-annotering:",
  length(genes_with_GO),
  "av",
  length(genes),
  "\n"
)

cat(
  "Bakgrundsgener:",
  length(background_genes),
  "\n"
)

if (length(genes_with_GO) < 2) {
  stop("För få kandidatgener med GO-annotering för GO-analys.")
}


# ------------------------------------------------------------
# 9. FUNKTION FÖR GO-ANRIKNING
# ------------------------------------------------------------

run_GO <- function(ontology, gene_list, background, go_data) {
  
  cat("\nAnalyserar:", ontology, "\n")
  
  go_subset <- go_data[
    go_data$namespace_1003 == ontology,
    c("go_id", "ensembl_gene_id", "name_1006")
  ]
  
  go_subset <- unique(go_subset)
  
  # TERM2GENE: GO-ID och gen-ID
  TERM2GENE <- unique(
    go_subset[, c("go_id", "ensembl_gene_id")]
  )
  
  # TERM2NAME: GO-ID och GO-namn
  TERM2NAME <- unique(
    go_subset[, c("go_id", "name_1006")]
  )
  
  # Kör anrikning
  result <- clusterProfiler::enricher(
    gene = gene_list,
    universe = background,
    TERM2GENE = TERM2GENE,
    TERM2NAME = TERM2NAME,
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    minGSSize = 2,
    maxGSSize = 500
  )
  
  result_df <- as.data.frame(result)
  
  if (nrow(result_df) > 0) {
    result_df$Ontology <- ontology
  }
  
  return(result_df)
}


# ------------------------------------------------------------
# 10. KÖR ALLA TRE GO-KATEGORIER
# ------------------------------------------------------------

go_bp <- run_GO(
  "biological_process",
  genes_with_GO,
  background_genes,
  go_all
)

go_mf <- run_GO(
  "molecular_function",
  genes_with_GO,
  background_genes,
  go_all
)

go_cc <- run_GO(
  "cellular_component",
  genes_with_GO,
  background_genes,
  go_all
)


# ------------------------------------------------------------
# 11. SAMLA OCH SPARA RESULTAT
# ------------------------------------------------------------

go_results <- rbind(
  go_bp,
  go_mf,
  go_cc
)

write.csv(
  go_bp,
  file.path(output_dir, "GO_Biological_Process.csv"),
  row.names = FALSE
)

write.csv(
  go_mf,
  file.path(output_dir, "GO_Molecular_Function.csv"),
  row.names = FALSE
)

write.csv(
  go_cc,
  file.path(output_dir, "GO_Cellular_Component.csv"),
  row.names = FALSE
)

write.csv(
  go_results,
  file.path(output_dir, "GO_all_results.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 12. SAMMANFATTNING
# ------------------------------------------------------------

cat("\n====================================\n")
cat("GO-ANALYS KLAR\n")
cat("====================================\n")

cat("Antal kandidatgener:", length(genes), "\n")
cat("Kandidatgener med GO:", length(genes_with_GO), "\n")
cat("Bakgrundsgener:", length(background_genes), "\n")

cat("Biological Process:", nrow(go_bp), "GO-termer\n")
cat("Molecular Function:", nrow(go_mf), "GO-termer\n")
cat("Cellular Component:", nrow(go_cc), "GO-termer\n")

cat(
  "GO-termer med justerat p-värde < 0.05:",
  sum(go_results$p.adjust < 0.05, na.rm = TRUE),
  "\n"
)

cat("\nResultat sparade i:\n")
cat(output_dir, "\n")

print(
  head(
    go_results[order(go_results$p.adjust), ],
    10
  )
)
