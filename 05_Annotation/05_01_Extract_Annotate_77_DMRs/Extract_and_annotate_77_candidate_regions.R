# ============================================================
# Pig GBS-MeDIP: Extract and annotate 77 candidate regions
# Reference genome: Sscrofa11.1
#
# Urval:
#   Raw p-value < 0.05
#   Kontraster: m1_Treat1, m2_Treat1, m2_Treat2
#
# Resultat:
#   82 träffrader och förväntat 77 unika peaks
#
# Output files:
# DMR_82_nominal_hits_by_contrast.csv
# DMR_77_regions_annotation.csv
# DMR_77_regions.bed
# DMR_77_venn_group_counts.csv
# ============================================================


# 1. Rensa miljön och ladda paket
rm(list = ls())
gc()

if (!requireNamespace("data.table", quietly = TRUE)) {
  install.packages("data.table")
}
library(data.table)


# 2. Kontrollera att alla indatafiler finns
required_files <- c(
  "main.count.table.rda",
  "pig_pheno_analysis.txt",
  "DREAM_all.csv"
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(paste("Filer saknas:", paste(missing_files, collapse = ", ")))
}


# 3. Läs in metadata
metadata <- fread("pig_pheno_analysis.txt", sep = "\t")

cat("Antal bibliotek i metadata:", nrow(metadata), "\n")
cat("\nFördelning mellan Normal och Reversal:\n")
print(table(metadata$Reversal_lib))


# 4. Läs in count-tabellen
# Den innehåller peakarnas kromosomer och genomkoordinater.
count_env <- new.env()
load("main.count.table.rda", envir = count_env)

main.count.table <- as.data.table(count_env$main.count.table)

# Behåll endast informationen vi behöver för koordinaterna.
peak_info <- unique(
  main.count.table[, .(Geneid, Chr, Start, End, Strand, Length)]
)

# Säkerställ att varje peak-ID bara förekommer en gång.
if (anyDuplicated(peak_info$Geneid)) {
  stop("Duplicerade peak-ID hittades i count-tabellen.")
}


# 5. Läs in DREAM-resultaten
# Filen är semikolonseparerad och använder decimalcomma.
dream <- fread(
  "DREAM_all.csv",
  sep = ";",
  dec = ","
)

# Kontrollera att nödvändiga kolumner finns.
required_columns <- c("Peak", "Contrast", "P.Value")

if (!all(required_columns %in% names(dream))) {
  stop("Nödvändiga kolumner saknas i DREAM_all.csv.")
}

# Säkerställ att p-värdet är numeriskt.
dream[, P.Value := as.numeric(P.Value)]


# 6. Välj nominellt signifikanta träffar
# Vi använder rått p-värde < 0.05, inte FDR.
expected_contrasts <- c(
  "m1_Treat1",
  "m2_Treat1",
  "m2_Treat2"
)

hits <- dream[
  P.Value < 0.05 &
    Contrast %in% expected_contrasts
]

cat("\nAntal träffar per kontrast:\n")
print(hits[, .(Hits = .N), by = Contrast])

cat("\nTotalt antal träffrader:", nrow(hits), "\n")
cat("Antal unika peaks:", uniqueN(hits$Peak), "\n")

if (uniqueN(hits$Peak) != 77) {
  stop("Antalet unika peaks är inte 77. Kontrollera DREAM-resultaten.")
}


# 7. Skapa Venn-grupperna A-G
# A = endast m1_Treat1
# B = endast m2_Treat1
# C = endast m2_Treat2
# D = m1_Treat1 + m2_Treat1
# E = m1_Treat1 + m2_Treat2
# F = m2_Treat1 + m2_Treat2
# G = alla tre kontraster

hits_unique <- unique(hits[, .(Peak, Contrast)])

membership <- dcast(
  hits_unique,
  Peak ~ Contrast,
  fun.aggregate = length,
  value.var = "Contrast"
)

# Lägg till kontrastkolumner som saknas.
for (contrast in expected_contrasts) {
  if (!contrast %in% names(membership)) {
    membership[, (contrast) := 0L]
  }
}

# Omvandla till TRUE/FALSE.
for (contrast in expected_contrasts) {
  set(
    membership,
    j = contrast,
    value = membership[[contrast]] > 0
  )
}

# Tilldela varje peak en Venn-grupp.
membership[, Class := fcase(
  m1_Treat1 & !m2_Treat1 & !m2_Treat2, "A",
  !m1_Treat1 & m2_Treat1 & !m2_Treat2, "B",
  !m1_Treat1 & !m2_Treat1 & m2_Treat2, "C",
  m1_Treat1 & m2_Treat1 & !m2_Treat2, "D",
  m1_Treat1 & !m2_Treat1 & m2_Treat2, "E",
  !m1_Treat1 & m2_Treat1 & m2_Treat2, "F",
  m1_Treat1 & m2_Treat1 & m2_Treat2, "G",
  default = NA_character_
)]

if (anyNA(membership$Class)) {
  stop("Minst en peak kunde inte tilldelas en Venn-grupp.")
}

# Sammanställ antalet peaks i varje grupp.
venn_counts <- membership[, .N, by = Class][order(Class)]

cat("\nAntal peaks per Venn-grupp:\n")
print(venn_counts)

# Jämför med de tidigare rapporterade antalen.
expected_counts <- c(A = 25, B = 23, C = 24, D = 1, E = 1, F = 3, G = 0)

observed_counts <- sapply(
  names(expected_counts),
  function(x) membership[Class == x, .N]
)

if (!all(observed_counts == expected_counts)) {
  stop("Venn-grupperna stämmer inte med de tidigare rapporterade antalen.")
}


# 8. Koppla peaks till genomkoordinater
annot <- merge(
  membership,
  peak_info,
  by.x = "Peak",
  by.y = "Geneid",
  all.x = TRUE
)

# Kontrollera att alla 77 peaks fick koordinater.
if (nrow(annot) != 77 ||
    anyNA(annot$Chr) ||
    anyNA(annot$Start) ||
    anyNA(annot$End)) {
  stop("Annoteringstabellen saknar peaks eller genomkoordinater.")
}

# Sortera tabellen.
setorder(annot, Class, Chr, Start)

cat("\nAntal annoterade peaks:", nrow(annot), "\n")


# 9. Spara DREAM-träffarna per kontrast
fwrite(
  hits,
  "DMR_82_nominal_hits_by_contrast.csv"
)


# 10. Spara tabellen med 77 unika kandidatregioner
fwrite(
  annot,
  "DMR_77_regions_annotation.csv"
)


# 11. Skapa BED-fil
# Förutsätter att Start och End är 1-baserade,
# inkluderande koordinater.
# BED använder 0-baserad start och icke-inkluderande slut.

bed <- annot[, .(
  Chr,
  BED_start = as.integer(Start - 1),
  BED_end = as.integer(End),
  Peak
)]

fwrite(
  bed,
  "DMR_77_regions.bed",
  sep = "\t",
  col.names = FALSE,
  row.names = FALSE,
  quote = FALSE
)


# 12. Spara sammanställning av Venn-grupperna
fwrite(
  venn_counts,
  "DMR_77_venn_group_counts.csv"
)


# 13. Sammanställ FDR-resultat om adj.P.Val finns
if ("adj.P.Val" %in% names(dream)) {
  
  dream[, adj.P.Val := as.numeric(adj.P.Val)]
  
  fdr_summary <- dream[
    Contrast %in% expected_contrasts,
    .(
      Total_regions = .N,
      Nominal_p05 = sum(P.Value < 0.05, na.rm = TRUE),
      FDR_005 = sum(adj.P.Val < 0.05, na.rm = TRUE)
    ),
    by = Contrast
  ]
  
  fwrite(fdr_summary, "DREAM_FDR_summary.csv")
  
  cat("\nFDR-sammanställning:\n")
  print(fdr_summary)
}


# 14. Kontrollera att resultatfilerna har skapats
output_files <- c(
  "DMR_82_nominal_hits_by_contrast.csv",
  "DMR_77_regions_annotation.csv",
  "DMR_77_regions.bed",
  "DMR_77_venn_group_counts.csv"
)

cat("\nKontroll av resultatfiler:\n")
print(data.table(
  File = output_files,
  Exists = file.exists(output_files)
))

cat("\nAnalysen är klar!\n")
cat("Antal unika kandidatregioner:", nrow(annot), "\n")

