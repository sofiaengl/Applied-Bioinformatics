############################################################
# Annotation of 77 candidate regions
# Sus scrofa, Sscrofa11.1
# Ensembl release 115
#
# Output directory: DMR77_Ensembl115_annotation
# Output files: 
# Sus_scrofa.Sscrofa11.1.115.gtf.gz
# DMR77_nearest_genes.csv
# DMR77_gene_annotation.csv
# DMR77_gene_overlaps.csv
############################################################

# Packages
library(rtracklayer)
library(GenomicRanges)
library(dplyr)
library(readr)

# Läs in kandidatregionerna
peaks <- read_csv(
  "DMR_77_regions_annotation.csv",
  show_col_types = FALSE
) %>%
  mutate(
    Chr = as.character(Chr),
    Start = as.integer(Start),
    End = as.integer(End)
  )

# Skapa mapp för resultaten
output_dir <- "DMR77_Ensembl115_annotation"
dir.create(output_dir, showWarnings = FALSE)

# Kontrollera indata
stopifnot(
  all(!is.na(peaks$Start)),
  all(!is.na(peaks$End)),
  all(peaks$Start >= 1),
  all(peaks$End >= peaks$Start),
  !anyDuplicated(peaks$Peak)
)

# 4. Download and import Ensembl 115 GTF
gtf_file <- file.path(
  output_dir,
  "Sus_scrofa.Sscrofa11.1.115.gtf.gz"
)

gtf_url <- paste0(
  "https://ftp.ensembl.org/pub/release-115/gtf/",
  "sus_scrofa/Sus_scrofa.Sscrofa11.1.115.gtf.gz"
)

if (!file.exists(gtf_file)) {
  download.file(gtf_url, gtf_file, mode = "wb")
}

gtf <- import(gtf_file)


# 5. Match chromosome/scaffold names

gtf_chr <- unique(as.character(seqnames(gtf)))
peak_chr <- unique(as.character(peaks$Chr))

normalize_chr <- function(x) {
  sub("^chr", "", x, ignore.case = TRUE)
}

chr_map <- vapply(peak_chr, function(x) {
  
  exact <- gtf_chr[gtf_chr == x]
  
  if (length(exact) == 1) return(exact)
  
  matches <- gtf_chr[
    normalize_chr(gtf_chr) == normalize_chr(x)
  ]
  
  if (length(matches) == 1) return(matches)
  
  NA_character_
  
}, character(1))

peaks$Chr_GTF <- unname(chr_map[peaks$Chr])

cat("Matched scaffolds/chromosomes:",
    sum(!is.na(peaks$Chr_GTF)), "\n")

cat("Unmatched scaffolds/chromosomes:",
    sum(is.na(peaks$Chr_GTF)), "\n")


# 6. Convert matched peaks to GRanges

matched_peaks <- peaks %>%
  filter(!is.na(Chr_GTF))

peaks_gr <- makeGRangesFromDataFrame(
  matched_peaks,
  seqnames.field = "Chr_GTF",
  start.field = "Start",
  end.field = "End",
  keep.extra.columns = TRUE,
  ignore.strand = TRUE
)

names(peaks_gr) <- matched_peaks$Peak


# 7. Extract genes and exons
genes <- gtf[gtf$type == "gene"]
exons <- gtf[gtf$type == "exon"]

genes$gene_id <- as.character(genes$gene_id)
genes$gene_name <- as.character(genes$gene_name)
genes$gene_biotype <- as.character(genes$gene_biotype)

exons$gene_id <- as.character(exons$gene_id)


# 8. Define promoters (2 kb upstream, 500 bp downstream)
promoters_gr <- promoters(
  genes,
  upstream = 2000,
  downstream = 500
)

start(promoters_gr) <- pmax(1, start(promoters_gr))

promoters_gr$gene_id <- genes$gene_id
promoters_gr$gene_name <- genes$gene_name


# 9. Find overlaps with genes, promoters and exons
get_overlaps <- function(query, subject, type) {
  
  hits <- findOverlaps(query, subject, ignore.strand = TRUE)
  
  if (length(hits) == 0) return(data.frame())
  
  q <- queryHits(hits)
  s <- subjectHits(hits)
  
  data.frame(
    Peak = names(query)[q],
    Annotation = type,
    gene_id = as.character(subject$gene_id[s]),
    gene_name = if ("gene_name" %in% colnames(mcols(subject))) {
      as.character(subject$gene_name[s])
    } else {
      NA_character_
    },
    Chr = as.character(seqnames(subject))[s],
    stringsAsFactors = FALSE
  )
}

gene_overlap <- get_overlaps(peaks_gr, genes, "Gene_body")
promoter_overlap <- get_overlaps(peaks_gr, promoters_gr, "Promoter")
exon_overlap <- get_overlaps(peaks_gr, exons, "Exon")

write_csv(
  gene_overlap,
  file.path(output_dir, "DMR77_gene_overlaps.csv")
)


# 10. Find nearest gene
nearest_hits <- distanceToNearest(
  peaks_gr,
  genes,
  ignore.strand = TRUE,
  select = "all"
)

q <- queryHits(nearest_hits)
s <- subjectHits(nearest_hits)

nearest_genes <- data.frame(
  Peak = names(peaks_gr)[q],
  gene_id = genes$gene_id[s],
  gene_name = genes$gene_name[s],
  Distance_bp = distance(peaks_gr[q], genes[s]),
  stringsAsFactors = FALSE
)

write_csv(
  nearest_genes,
  file.path(output_dir, "DMR77_nearest_genes.csv")
)


# 11. Create one summary row per peak
collapse_genes <- function(df, peak_id) {
  
  x <- df[df$Peak == peak_id, , drop = FALSE]
  
  if (nrow(x) == 0) return(NA_character_)
  
  labels <- ifelse(
    !is.na(x$gene_name) & x$gene_name != "",
    x$gene_name,
    x$gene_id
  )
  
  paste(unique(labels[!is.na(labels)]), collapse = ";")
}

annotation <- peaks %>%
  mutate(
    Overlapping_Genes = vapply(
      Peak, function(x) collapse_genes(gene_overlap, x),
      character(1)
    ),
    Promoter_Genes = vapply(
      Peak, function(x) collapse_genes(promoter_overlap, x),
      character(1)
    ),
    Exon_Genes = vapply(
      Peak, function(x) collapse_genes(exon_overlap, x),
      character(1)
    ),
    Nearest_Gene = vapply(
      Peak, function(x) collapse_genes(nearest_genes, x),
      character(1)
    ),
    Nearest_Gene_Distance_bp = vapply(Peak, function(x) {
      d <- nearest_genes$Distance_bp[nearest_genes$Peak == x]
      if (length(d) == 0) NA_real_ else min(d)
    }, numeric(1)),
    Region_Annotation = case_when(
      is.na(Chr_GTF) ~ "Unmatched_scaffold",
      Peak %in% promoter_overlap$Peak ~ "Promoter",
      Peak %in% exon_overlap$Peak ~ "Exon",
      Peak %in% gene_overlap$Peak ~ "Gene_body",
      TRUE ~ "Intergenic"
    )
  )

write_csv(
  annotation,
  file.path(output_dir, "DMR77_gene_annotation.csv")
)


# 12. Summary
cat("\nRegions per annotation category:\n")
print(table(annotation$Region_Annotation))

cat("\nRegions overlapping genes:",
    sum(annotation$Peak %in% gene_overlap$Peak), "\n")

cat("Regions overlapping promoters:",
    sum(annotation$Peak %in% promoter_overlap$Peak), "\n")

cat("Regions overlapping exons:",
    sum(annotation$Peak %in% exon_overlap$Peak), "\n")

cat("\nAnnotation finished. Results saved in:\n")
cat(output_dir, "\n")
############################################################

table(annotation$Region_Annotation)

# Hur många regioner saknar matchning?
sum(is.na(annotation$Chr_GTF))

# Vilka scaffold saknar matchning?
unique(annotation$Chr[is.na(annotation$Chr_GTF)])

# Kontrollera att alla 77 regioner finns kvar
nrow(annotation)

# Vilka AEMK-scaffolds finns över huvud taget i GTF-filen?
grep("^AEMK", seqlevels(gtf), value = TRUE)

# Kontrollera de sju aktuella namnen
unmatched_scaffolds <- c(
  "AEMK02000141.1",
  "AEMK02000179.1",
  "AEMK02000314.1",
  "AEMK02000646.1",
  "AEMK02000693.1",
  "AEMK02000180.1",
  "AEMK02000358.1"
)

data.frame(
  scaffold = unmatched_scaffolds,
  in_GTF = unmatched_scaffolds %in% seqlevels(gtf)
)