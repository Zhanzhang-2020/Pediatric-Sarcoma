library(chromVAR)
library(chromVARmotifs)
library(motifmatchr)
library(BSgenome.Hsapiens.UCSC.hg38)
library(data.table)
library(Matrix)
library(Seurat)

BASE_DIR <- "/path/to/your/snMultiome"

## --------------------------------------------------------------------------
## 1. Load TAMs multiome object
## --------------------------------------------------------------------------
TAMs_multiome <- readRDS(file = file.path(
  BASE_DIR,
  "SeuratObj",
  "(RNA+ATAC)_TAMs_sarcoma_integrated.rds"
))

seurat <- TAMs_multiome

## --------------------------------------------------------------------------
## 2. Extract and filter ATAC peaks (mean accessibility > 0.01)
## --------------------------------------------------------------------------
atac_data <- seurat[["ATAC"]]@data
peak_accessibility <- Matrix::rowMeans(atac_data > 0)
keep_peaks <- peak_accessibility > 0.01
counts_filtered <- seurat[["ATAC"]]@counts[keep_peaks, ]

pks <- rownames(counts_filtered)
pks <- tidyr::separate(
  data = data.table("peak_name" = pks),
  col = peak_name,
  into = c("chr", "start", "end"),
  remove = FALSE
)
pks$start <- as.integer(pks$start)
pks$end <- as.integer(pks$end)
pks <- as.data.table(pks)
setkey(pks, chr, start)

## --------------------------------------------------------------------------
## 3. Create GRanges and match motifs with score output
## --------------------------------------------------------------------------
peaks <- GRanges(
  seqnames = pks$chr,
  ranges = IRanges(start = pks$start, end = pks$end)
)

# Use out = "scores" to get continuous match scores (-log10 p-values)
motif_scores <- matchMotifs(
  human_pwms_v2,
  peaks,
  genome = BSgenome.Hsapiens.UCSC.hg38,
  out = "scores"
)

## --------------------------------------------------------------------------
## 4. Extract score matrix and convert to p-values
## --------------------------------------------------------------------------
motif_name <- motif_scores@colData$name
pk_inf <- motif_scores@rowRanges

# Scores are -log10(p-value); convert back to p-values
motif_pk_scores <- motif_scores@assays@data$motifScores
motif_pk_pvalues <- 10^(-motif_pk_scores)

# Label rows and columns
rownames(motif_pk_pvalues) <- paste0(pk_inf@seqnames, "-", pk_inf@ranges)
names(motif_name) <- NULL
colnames(motif_pk_pvalues) <- motif_name

## --------------------------------------------------------------------------
## 5. Save output
## --------------------------------------------------------------------------
output_dir <- file.path(BASE_DIR, "/motif")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

saveRDS(
  motif_pk_pvalues,
  file = file.path(output_dir, "motif_pk_pvalues_TAMs.rds")
)

## --------------------------------------------------------------------------
## 6. Create GRanges and match motifs (binary, p.cutoff = 5e-5)
## --------------------------------------------------------------------------
peaks <- GRanges(
  seqnames = pks$chr,
  ranges = IRanges(start = pks$start, end = pks$end)
)

motif_ix <- matchMotifs(
  human_pwms_v2,
  peaks,
  genome = BSgenome.Hsapiens.UCSC.hg38,
  p.cutoff = 5e-5
)

## --------------------------------------------------------------------------
## 7. Extract binary match matrix and label rows/columns
## --------------------------------------------------------------------------
motif_name <- motif_ix@colData$name
pk_inf <- motif_ix@rowRanges
motif_pk_match <- motif_ix@assays@data$motifMatches

rownames(motif_pk_match) <- paste0(pk_inf@seqnames, "-", pk_inf@ranges)
names(motif_name) <- NULL
colnames(motif_pk_match) <- motif_name

## --------------------------------------------------------------------------
## 8. Save output
## --------------------------------------------------------------------------
output_dir <- file.path(BASE_DIR, "motif")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

save(
  motif_name, pk_inf, motif_pk_match,
  file = file.path(output_dir, "motif_pk_match_mtx_TAMs_pcutoff5e-5.RData")
)

