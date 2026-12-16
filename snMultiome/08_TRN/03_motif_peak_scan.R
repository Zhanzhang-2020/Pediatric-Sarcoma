library(chromVAR)
library(chromVARmotifs)
library(motifmatchr)
library(BSgenome.Hsapiens.UCSC.hg38)
library(data.table)
library(Matrix)

# -- Configuration -----------------------------------------------------------
BASE_DIR    <- "/path/to/your/snMultiome"
DTF_DAP_DIR <- file.path(BASE_DIR, "Script/TRN_analysis/DTF_DEGs_prepare")

MOTIF_P_CUTOFF <- 5e-5
PEAK_MIN_MEAN  <- 0.01

# ==============================================================================
# 1. Load and Prepare Peak Set
# ==============================================================================
TAMs_multiome <- readRDS(file.path(
  BASE_DIR, "SeuratObj",
  "(RNA+ATAC)_TAMs_sarcoma_integrated.rds"
))

seurat <- TAMs_multiome

# Extract and filter ATAC peaks (mean accessibility > threshold)
counts_filtered <- seurat[["ATAC"]]@counts
rs <- Matrix::rowMeans(counts_filtered)
counts_filtered <- counts_filtered[rs > PEAK_MIN_MEAN, ]
pks <- rownames(counts_filtered)

# Parse peak coordinates
pks <- tidyr::separate(data = data.table("peak_name" = pks),
                       col = peak_name,
                       into = c("chr", "start", "end"),
                       remove = FALSE)
pks$start <- as.integer(pks$start)
pks$end   <- as.integer(pks$end)
pks <- as.data.table(pks)
setkey(pks, chr, start)

# Create GRanges object
peaks <- GRanges(seqnames = pks$chr,
                 ranges = IRanges(start = pks$start, end = pks$end))

# ==============================================================================
# 2. Binary Motif-Peak Match Matrix
# ==============================================================================

motif_ix <- matchMotifs(human_pwms_v2, peaks,
                        genome = BSgenome.Hsapiens.UCSC.hg38,
                        p.cutoff = MOTIF_P_CUTOFF)

motif_name    <- motif_ix@colData$name
pk_inf        <- motif_ix@rowRanges
motif_pk_match <- motif_ix@assays@data$motifMatches

rownames(motif_pk_match) <- paste0(pk_inf@seqnames, "-", pk_inf@ranges)
names(motif_name) <- NULL
colnames(motif_pk_match) <- motif_name

saveRDS(motif_pk_match,
        file = file.path(DTF_DAP_DIR, "motif",
                         "motif_pk_match_mtx_TAMs_pcutoff5e-5.rds"))

# ==============================================================================
# 3. Continuous P-value Matrix
# ==============================================================================
motif_scores <- matchMotifs(human_pwms_v2, peaks,
                            genome = BSgenome.Hsapiens.UCSC.hg38,
                            out = "scores")

motif_pk_scores  <- motif_scores@assays@data$motifScores
motif_pk_pvalues <- 10^(-motif_pk_scores)

rownames(motif_pk_pvalues) <- paste0(pk_inf@seqnames, "-", pk_inf@ranges)
colnames(motif_pk_pvalues) <- motif_name

saveRDS(motif_pk_pvalues,
        file = file.path(DTF_DAP_DIR, "motif",
                         "motif_pk_pvalues_TAMs.rds"))

gc()
