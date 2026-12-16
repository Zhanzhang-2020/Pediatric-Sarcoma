library(Seurat)
library(Signac)
library(data.table)
library(dplyr)
library(pheatmap)
library(patchwork)
library(RColorBrewer)

# -- Configuration -----------------------------------------------------------
BASE_DIR        <- "/path/to/your/snMultiome"
SARCOMA_DIR     <- "/path/to/your/Sarcoma"    
SCRIPT_DIR      <- "/path/to/your/Scripts"            
TRN_RESULTS_DIR <- file.path(BASE_DIR, "Script/TRN_analysis/Results/TRN")

FDR_CUTOFF      <- 0.2
ESTIMATE_CUTOFF <- 0.04
DISTAL_DIST     <- 5e5
PEAK_PCT_ALLCELLS <- 0.05
PEAK_PCT_TAMS     <- 0.02
GENE_PCT_ALLCELLS <- 0.05
GENE_PCT_TAMS     <- 0.02
PROMOTER_WINDOW   <- 1000

source(file.path(SCRIPT_DIR, "Utilities", "EP_TRN_function.R"))

# ==============================================================================
# 1. Load Data (RNA and ATAC inputs)
# ==============================================================================
smooth_rna  <- readRDS(file.path(TRN_RESULTS_DIR,
                       "TAMs_multiome_rna_metacell_expr_latest.rds"))
smooth_atac <- readRDS(file.path(TRN_RESULTS_DIR,
                       "TAMs_multiome_atac_metacell_access_latest.rds"))

All_cells <- readRDS(file.path(SARCOMA_DIR,
             "Script/TRN_analysis/AllCells_multiome.rds"))
TAMs_multiome <- readRDS(file.path(
  BASE_DIR, "SeuratObj",
  "(RNA+ATAC)_TAMs_sarcoma_integrated.rds"
))

gene_ann <- fread(file.path(SCRIPT_DIR, "reference_data/gene_ann_hg38.txt"))
gene_ann[, "Tss" := ifelse(strand == "+", start, end)]

# ==============================================================================
# 2. Filter Peaks
# ==============================================================================

# Level 1: accessible in >5% of any major cell type
peaks_mean_allcells <- sapply(unique(All_cells$Ctype.All), function(x) {
  rowMeans(All_cells@assays$ATAC@data[, All_cells$Ctype.All == x] > 0)
})
rmax <- apply(peaks_mean_allcells, 1, max)
final_peaks1 <- names(which(rmax > PEAK_PCT_ALLCELLS))
final_peaks1 <- sapply(final_peaks1, function(x) unlist(strsplit(x, ","))[1])

# Level 2: accessible in >2% of any TAM subtype
peaks_mean_tams <- sapply(unique(TAMs_multiome$Ctype.TAMs), function(x) {
  rowMeans(TAMs_multiome@assays$ATAC@data[, TAMs_multiome$Ctype.TAMs == x] > 0)
})
rmax <- apply(peaks_mean_tams, 1, max)
final_peaks2 <- names(which(rmax > PEAK_PCT_TAMS))
final_peaks2 <- sapply(final_peaks2, function(x) unlist(strsplit(x, ","))[1])

final_peaks <- unique(c(final_peaks1, final_peaks2))
saveRDS(final_peaks, file.path(TRN_RESULTS_DIR,
        "Filtered_peaks_TAMs_multiome_latest.rds"))

# ==============================================================================
# 3. Filter Genes
# ==============================================================================

# Level 1: expressed in >5% of any major cell type
gene_mean_allcells <- sapply(unique(All_cells$Ctype.All), function(x) {
  rowMeans(All_cells@assays$RNA@data[, All_cells$Ctype.All == x] > 0)
})
rmax <- apply(gene_mean_allcells, 1, max)
final_genes1 <- names(which(rmax > GENE_PCT_ALLCELLS))

# Level 2: expressed in >2% of any TAM subtype
gene_mean_tams <- sapply(unique(TAMs_multiome$Ctype.TAMs), function(x) {
  rowMeans(TAMs_multiome@assays$RNA@data[, TAMs_multiome$Ctype.TAMs == x] > 0)
})
rmax <- apply(gene_mean_tams, 1, max)
final_genes2 <- names(which(rmax > GENE_PCT_TAMS))

final_genes <- unique(c(final_genes1, final_genes2))

# ==============================================================================
# 4. Construct Gene-Peak Affinity Map
# ==============================================================================
DEGs_table   <- data.table("gene_name" = final_genes)
gene2peak_map <- get_gene2peak_map(gene.list    = DEGs_table,
                                   peak_names   = final_peaks,
                                   gene_ann     = gene_ann,
                                   distal_dist  = DISTAL_DIST)

peaks_used  <- colnames(gene2peak_map)
final_genes <- final_genes[final_genes %in% rownames(gene2peak_map)]

# ==============================================================================
# 5. Regression: Gene Expression ~ Peak Accessibility
# ==============================================================================
smooth_rna_sub  <- data.frame(as.matrix(smooth_rna[final_genes, ]))
smooth_atac_sub <- data.frame(as.matrix(smooth_atac[peaks_used, ]))

pnames <- gsub(".", "-", rownames(smooth_atac_sub), fixed = TRUE)
metacells_mtx <- rbind(smooth_rna_sub, smooth_atac_sub)
metacells_df  <- data.frame(t(metacells_mtx))
names(metacells_df)[seq_along(final_genes)]       <- final_genes
names(metacells_df)[(length(final_genes) + 1):ncol(metacells_df)] <- pnames

stime <- Sys.time()

curate_data_list <- list()
for (gene0 in final_genes) {
  peaks <- names(which(gene2peak_map[gene0, ] == 1))
  data  <- subset(metacells_df, select = c(gene0, peaks))
  names(data)[1] <- "y"
  curate_data_list[[gene0]] <- data
}

regr_list <- list()
for (x in sort(final_genes)) {
  rdata <- curate_data_list[[x]]
  regr_list[[x]] <- coef(summary(lm(y ~ . - 1, data = rdata)))
}

etime <- Sys.time()
names(regr_list) <- sort(final_genes)

saveRDS(regr_list, file.path(TRN_RESULTS_DIR,
        "regrRes4ep_prediction_TAMs_multiome_latest.rds"))

# ==============================================================================
# 6. Filter and Format EP Links
# ==============================================================================

regr_list_filtered <- sapply(names(regr_list), function(x) {
  if (length(rownames(regr_list[[x]])) > 1) return(regr_list[[x]])
})
regr_list_filtered <- regr_list_filtered[lengths(regr_list_filtered) != 0]

final_genes_ep <- names(regr_list_filtered)
saveRDS(final_genes_ep, file.path(TRN_RESULTS_DIR,
        "Filtered_gene_TAMs_multiome_latest.rds"))

# Summarize regression results
regr_sum <- lapply(names(regr_list_filtered), function(t) {
  x <- regr_list_filtered[[t]]
  x <- data.frame(x[, c(1, 4)])
  x <- data.table(x, keep.rownames = TRUE)
  x$gene_name <- t
  return(x)
})
regr_sum2 <- do.call("rbind", regr_sum)
regr_sum2$fdr <- p.adjust(regr_sum2$Pr...t.., method = "fdr")
regr_sum2$rn  <- gsub("`", "", regr_sum2$rn)

# Apply EP link thresholds — split by direction
# POSITIVE: activating enhancers
regr_filtered_pos <- regr_sum2[fdr < FDR_CUTOFF & Estimate > ESTIMATE_CUTOFF &
                                grepl(rn, pattern = "^chr")]
# NEGATIVE: repressive enhancers
regr_filtered_neg <- regr_sum2[fdr < FDR_CUTOFF & Estimate < -ESTIMATE_CUTOFF &
                                grepl(rn, pattern = "^chr")]

# Combine for downstream processing
regr_filtered <- rbind(regr_filtered_pos, regr_filtered_neg)
regr_filtered$peak_name <- sapply(regr_filtered$rn, function(x)
  gsub(".", "-", x, fixed = TRUE))
regr_filtered$rn <- NULL

# ==============================================================================
# 7. Annotate EP Links with TSS
# ==============================================================================
annotation <- readRDS(file.path(SCRIPT_DIR, "reference_data/annotation_hg38.rds"))
tss_ann    <- Signac:::CollapseToLongestTranscript(annotation)
tss_ann    <- as.data.frame(resize(tss_ann, width = 1, fix = "start"))
names(tss_ann)[1] <- "chr"
tss_ann$Tss <- tss_ann$start

gene_ann_sele <- data.table(tss_ann)
gene_ann_sele <- gene_ann_sele[gene_name %in% regr_filtered$gene_name]
gene_ann_sele[, "promoter_start" := Tss - PROMOTER_WINDOW]
gene_ann_sele[, "promoter_end"   := Tss + PROMOTER_WINDOW]

setkey(gene_ann_sele, gene_name)
regr_filtered[, "start" := gene_ann_sele[J(regr_filtered$gene_name)]$promoter_start]
regr_filtered[, "end"   := gene_ann_sele[J(regr_filtered$gene_name)]$promoter_end]
regr_filtered[, "chr"   := gene_ann_sele[J(regr_filtered$gene_name)]$chr]
regr_filtered[, "promoter_pos" := paste(chr, start, end, sep = "-")]

# Separate enhancer from promoter peaks
peak_ann   <- annPeak2Gene(unique(regr_filtered$peak_name), data.table(tss_ann),
                           proxim_dist = PROMOTER_WINDOW)
setkey(peak_ann, peak_name)
peaks_nprom <- peak_ann[nchar(gene_name) == 0]$peak_name

regr_filtered_ep <- regr_filtered[peak_name %in% peaks_nprom]

# Assign nearest peak to promoter
gene_list <- subset(regr_filtered_ep,
                    select = c(gene_name, chr, start, end)) %>% .[!duplicated(.)]

peaks_all <- readRDS(file.path(TRN_RESULTS_DIR,
             "Filtered_peaks_TAMs_multiome_latest.rds"))
gene_list2peak <- geneOverlapPeak(gene_list, peak_names = peaks_all,
                                   mid_dist = PROMOTER_WINDOW)
gene_list2peak <- gene_list2peak[peak_name != "Not_Found"]
setkey(gene_list2peak, gene_name)

regr_filtered_ep <- regr_filtered_ep[gene_name %in% gene_list2peak$gene_name]
regr_filtered_ep[, "promoter_peak" :=
                     gene_list2peak[J(regr_filtered_ep$gene_name)]$peak_name]

# Calculate EP distance
regr_filtered_ep <- subset(regr_filtered_ep,
                            select = c(gene_name, promoter_pos, promoter_peak,
                                       peak_name, Pr...t.., fdr, Estimate))
names(regr_filtered_ep)[4] <- "enhancer_peak"
names(regr_filtered_ep)[5] <- "P_value"

regr_filtered_ep[, "chr1"   := unlist(strsplit(promoter_peak, "-"))[1], by = promoter_peak]
regr_filtered_ep[, "start1" := as.integer(unlist(strsplit(promoter_peak, "-"))[2]), by = promoter_peak]
regr_filtered_ep[, "end1"   := as.integer(unlist(strsplit(promoter_peak, "-"))[3]), by = promoter_peak]
regr_filtered_ep[, "chr2"   := unlist(strsplit(enhancer_peak, "-"))[1], by = enhancer_peak]
regr_filtered_ep[, "start2" := as.integer(unlist(strsplit(enhancer_peak, "-"))[2]), by = enhancer_peak]
regr_filtered_ep[, "end2"   := as.integer(unlist(strsplit(enhancer_peak, "-"))[3]), by = enhancer_peak]
regr_filtered_ep[, "ep_dist" := abs(start1 + end1 - start2 - end2) / 2]

regr_filtered_ep <- subset(regr_filtered_ep,
                            select = c(gene_name, promoter_pos, promoter_peak,
                                       enhancer_peak, ep_dist, P_value, fdr, Estimate))

# ==============================================================================
# 8. Save Final EP Links
# ==============================================================================
# Split back into positive and negative
ep_positive <- regr_filtered_ep[Estimate > 0]
ep_negative <- regr_filtered_ep[Estimate < 0]

fwrite(ep_positive,
       file = file.path(TRN_RESULTS_DIR,
              "regrRes4_EP_TAMs_multiome_POSITIVE.txt"),
       sep = "\t")
fwrite(ep_negative,
       file = file.path(TRN_RESULTS_DIR,
              "regrRes4_EP_TAMs_multiome_NEGATIVE.txt"),
       sep = "\t")
