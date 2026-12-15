#####################################################
#### HÄMTA ALLA DREAM-DMRs FRÅN MAIN.COUNT.TABLE ####
#####################################################

######################
#### Läs in filer ####
######################

# Rådata
load("main.count.table.rda")

# Metadata
meta_all <- read.table("pig_pheno_analysis.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

# DREAM-resultat
dream_class <- read.csv2("dream_venn_classes.csv", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)



################################################
#### Kontrollera att rätt data har lästs in ####
################################################

required_meta <- c("NumberR", "Number", "Reversal_lib")

required_raw <- c("Geneid", "Chr", "Start", "End", "Length")

required_dream <- c("Peak", "M1", "M2_T1", "M2_T2")

if (!exists("main.count.table")) {stop("main.count.table hittades inte i R-filen.")}

if (!all(required_meta %in% colnames(meta_all))) {stop("Någon nödvändig kolumn saknas i metadata.")}

if (!all(required_raw %in% colnames(main.count.table))) {stop("Någon nödvändig kolumn saknas i main.count.table.")}

if (!all(required_dream %in% colnames(dream_class))) {stop("Någon nödvändig kolumn saknas i DREAM-resultatet.")}

cat("Alla tre filer har lästs in korrekt!\n")



#############################
#### Förbered provnamnen ####
#############################

# NumberR innehåller provnamnen som används i DREAM-koden.
  # Exempel: Normal sample: 10. Reversal sample: 10R

meta_all$NumberR <- trimws(as.character(meta_all$NumberR))

meta_all$Reversal_lib <- trimws(as.character(meta_all$Reversal_lib))

# Ta bort eventuella tomma provnamn
if (any(is.na(meta_all$NumberR)) ||
    any(meta_all$NumberR == "")) {stop("NumberR innehåller saknade eller tomma provnamn.")}

# Kontrollera att inga provnamn förekommer flera gånger
if (anyDuplicated(meta_all$NumberR)) {stop("Dubbla provnamn hittades i NumberR.")}

# Kontrollera att provnamnen finns i rådata
missing_samples <- setdiff(meta_all$NumberR, colnames(main.count.table))

if (length(missing_samples) > 0) {
  cat("Följande prov saknas i main.count.table:\n") 
  print(missing_samples)
  stop("Provnamnen i NumberR matchar inte rådata.")}

cat("\nAntal prover i metadata:", nrow(meta_all), "\n")
cat("Antal Normal-prover:",
    sum(meta_all$Reversal_lib == "Normal"), "\n")
cat("Antal Reversal-prover:",
    sum(meta_all$Reversal_lib == "Reversal"), "\n")



#######################################
#### Hämta signifikanta DREAM-DMRs ####
#######################################

# Säkerställ att signifikanskolumnerna är logiska värden
to_logical <- function(x) {
  if (is.logical(x)) {return(x)}
  
  x <- toupper(trimws(as.character(x)))
  
  if (any(!is.na(x) & !x %in%
          c("TRUE", "FALSE", "1", "0"))) {stop("Oväntat värde i en DREAM-signifikanskolumn.")}
  
  out <- rep(NA, length(x))
  out[x %in% c("TRUE", "1")] <- TRUE
  out[x %in% c("FALSE", "0")] <- FALSE
  
  out}

dream_class$M1 <- to_logical(dream_class$M1)
dream_class$M2_T1 <- to_logical(dream_class$M2_T1)
dream_class$M2_T2 <- to_logical(dream_class$M2_T2)

# Välj peaks som är signifikanta i minst en jämförelse
  # M1 = tidig miljö före miljöbytet
  # M2_T1 = tidig miljö efter miljöbytet
  # M2_T2 = sen miljö efter miljöbytet

selected_dream <- (dream_class$M1 | dream_class$M2_T1 | dream_class$M2_T2)

dmr_ids <- unique(as.character(dream_class$Peak[selected_dream]))

dmr_ids <- dmr_ids[!is.na(dmr_ids)]



###############################################
#### Matcha DREAM Peak mot Geneid i rådata ####
###############################################

# Kontrollera att alla DREAM-peaks finns i rådata
missing_peaks <- setdiff(dmr_ids, as.character(main.count.table$Geneid)

cat("\nAntal DREAM-peaks som saknas i rådata:", length(missing_peaks), "\n")

if (length(missing_peaks) > 0) {
  cat("Peaks som saknas:\n") 
  print(missing_peaks)}

# Matcha Peak mot Geneid
peak_match <- match(dmr_ids, as.character(main.count.table$Geneid))

# Ta bort peaks som inte kunde matchas
peak_match <- peak_match[!is.na(peak_match)]

# Hämta motsvarande rader från rådata
dmr_raw <- main.count.table[peak_match,,drop = FALSE]

cat("Antal matchade DMRs:",nrow(dmr_raw), "\n")



##################################################
#### Skapa count-matris med endast DREAM-DMRs ####
##################################################

# Hämta provkolumnerna i samma ordning som metadata
sample_names <- meta_all$NumberR

# Extrahera endast råa counts för DREAM-DMRs
dmr_matrix <- as.matrix(dmr_raw[, sample_names, drop = FALSE])

# Säkerställ att matrisen innehåller numeriska värden
storage.mode(dmr_matrix) <- "numeric"

# Använd Geneid som radnamn
rownames(dmr_matrix) <- as.character(dmr_raw$Geneid)

cat("\nDimensioner på den nya DMR-matrisen:\n")
cat("Antal DMRs:", nrow(dmr_matrix), "\n")
cat("Antal prover:", ncol(dmr_matrix), "\n")



###################################################
#### Skapa annoteringsfil med peak-information ####
###################################################

# Behåll alla kolumner från rådata som inte är provkolumner.
  # Detta inkluderar bland annat: unique_mapped, Geneid, Chr, Start, End, Strand, Length

dmr_annotation <- dmr_raw[,!colnames(dmr_raw) %in% sample_names,drop = FALSE]

cat("\nPeak-information:\n")
print(head(dmr_annotation))

# Skapa en komplett DMR-tabell, Kombinera annotering och råa counts
dmr_complete <- cbind(dmr_annotation, as.data.frame(dmr_matrix, check.names = FALSE))


##########################
#### Spara resultaten ####
##########################

# Count-matris med endast DREAM-DMRs
write.csv2(as.data.frame(dmr_matrix, check.names = FALSE), "DREAM_DMR_count_matrix.csv", row.names = TRUE)

# Annotering med kromosom och koordinater
write.csv2(dmr_annotation, "DREAM_DMR_annotations.csv", row.names = FALSE)

# Komplett tabell med annotering och counts
write.csv2(dmr_complete, "DREAM_DMR_complete_table.csv", row.names = FALSE)

# Spara allt som ett R-objekt
saveRDS(list(counts = dmr_matrix,annotation = dmr_annotation, complete_table = dmr_complete, metadata = meta_all, dream_results = dream_class),"DREAM_DMR_data.rds")


cat(paste(dmr_ids, collapse = "\n"), "\n")
print(dmr_annotation[, intersect(c("Geneid", "Chr", "Start", "End"), colnames(dmr_annotation)), drop = FALSE], row.names = FALSE)
