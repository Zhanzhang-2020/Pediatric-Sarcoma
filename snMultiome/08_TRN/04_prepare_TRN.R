library(Seurat)
library(Signac)
library(data.table)
library(magrittr)
library(Matrix)
library(matrixStats)
library(ggplot2)
library(dplyr)

# -- Configuration -----------------------------------------------------------
BASE_DIR <- "/path/to/your/snMultiome"

# Input paths
SEURAT_OBJ <- file.path(BASE_DIR,
  "SeuratObj/(RNA+ATAC)_TAMs_sarcoma_integrated.rds")

TRN_RESULTS_DIR <- file.path(BASE_DIR, "Script/step.9_TRN_analysis/Results/TRN")
DEG_DIR      <- file.path(BASE_DIR, "Script/step.9_TRN_analysis/Results/DEGs")
DTF_DIR      <- file.path(BASE_DIR, "Script/step.9_TRN_analysis/Results/DTFs")
MOTIF_DIR    <- file.path(BASE_DIR, "Script/step.9_TRN_analysis/Results/Motif_peak_match")
OPENFRAC_DIR <- file.path(BASE_DIR, "Script/step.9_TRN_analysis/Results/Peak_open_fraction")

OUTPUT_DIR <- file.path(BASE_DIR,
  "Script/step.9_TRN_analysis/Results/Key_TF_input")

# Input file names (EP files from script 02 output)
EP_POS_FILE      <- "regrRes4_EP_TAMs_multiome_POSITIVE.txt"
EP_NEG_FILE      <- "regrRes4_EP_TAMs_multiome_NEGATIVE.txt"
DEG_FILE         <- "DEGs_Multiome_minPct0.1.csv"
DTF_FILE         <- "TAMs_dTF_runMotifDiff_Exp10pct_final_Max500_FDR02_filtered.csv"
MOTIF_MATCH_FILE <- "motif_pk_match_mtx_TAMs_pcutoff5e-5.rds"
OPENFRAC_FILE    <- "peak_openFrac_byTAMState_RNAmatched.rds"

# Output file name stem
OUTPUT_STEM <- "TRN_Multiome_0.1DEGs_0.1DTFs_5e-5Match_Estimate04_FDR02_max500"

# TRN parameters
Estimate_cutoff <- 0.04

# TAM subtypes (exclude TAMs_LowTranscript)
Cell_state_label <- c("C1QC_TAMs", "SPP1_TAMs", "MKI67_TAMs", "CCL4_TAMs",
                       "FCN1_TAMs", "FGFR1_TAMs", "IFIT1_TAMs")

# ==============================================================================
# LOAD INPUTS
# ==============================================================================

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUTPUT_DIR, "figures"),
           showWarnings = FALSE, recursive = TRUE)

# Seurat object
TAMs_multiome <- readRDS(SEURAT_OBJ)
cat("TAMs multiome object loaded\n")

# E-P links (positive and negative separately, from script 02)
ep_positive <- fread(file.path(TRN_RESULTS_DIR, EP_POS_FILE))
ep_negative <- fread(file.path(TRN_RESULTS_DIR, EP_NEG_FILE))

# DEGs
degs <- fread(file.path(DEG_DIR, DEG_FILE))

# DTFs
diff.tfs <- fread(file.path(DTF_DIR, DTF_FILE))

# Motif-peak match matrix
motif_pk_match <- readRDS(file.path(MOTIF_DIR, MOTIF_MATCH_FILE))
motif_pk_match <- as.matrix(motif_pk_match)

# Peak open fraction by TAM state
open.frac.pks <- readRDS(file.path(OPENFRAC_DIR, OPENFRAC_FILE))

# ==============================================================================
# MAIN LOOP: Process Each TAM Subtype
# ==============================================================================
seurat <- TAMs_multiome
DefaultAssay(seurat) <- "RNA"

filtered_links       <- NULL
tf_regulons.comb_all <- NULL
pdata_all            <- NULL

for (cell_state0 in Cell_state_label) {

  cat("\n==========================================\n")
  cat("Processing:", cell_state0, "\n")
  cat("==========================================\n")

  # Subset Seurat object
  Idents(seurat) <- "Ctype.TAMs"
  seurat_subset <- subset(seurat, idents = cell_state0)
  mtx.1 <- seurat_subset@assays$RNA@counts
  rs <- rowSums(mtx.1 > 0)
  cell_num <- dim(seurat_subset)[2]

  # --------------------------------------------------------------------------
  # STEP 1: Separate DEGs by Direction
  # --------------------------------------------------------------------------
  degs0 <- data.table(degs[degs$cluster == cell_state0, ])
  degs_up   <- degs0[avg_log2FC > 0]
  degs_down <- degs0[avg_log2FC < 0]

  genes_expressed_pct <- names(which(rs >= 0.1 * cell_num))
  degs_up_filtered <- degs_up[gene %in% genes_expressed_pct]

  ## NO expression filter for down-regulated DEGs
  degs_down_filtered <- degs_down
  
  interested_genes_up   <- unique(as.character(degs_up_filtered$gene))
  interested_genes_down <- unique(as.character(degs_down_filtered$gene))

  # --------------------------------------------------------------------------
  # STEP 2: Get Interested TFs (from DTFs)
  # --------------------------------------------------------------------------
  diff.tfs0 <- diff.tfs[cluster1 == cell_state0]
  interested_tfs <- diff.tfs0$feature
  interested_tfs <- interested_tfs[!is.na(interested_tfs)]

  # Filter to TFs present in motif matrix
  interested_tfs <- intersect(interested_tfs, colnames(motif_pk_match))

  # --------------------------------------------------------------------------
  # STEP 3: Filter Peaks (accessible in >= 5% cells)
  # --------------------------------------------------------------------------
  mtx.3 <- seurat_subset@assays$ATAC@data
  filtered.peaks <- rownames(mtx.3)
  rs3 <- rowSums(mtx.3 > 0)
  filtered.peaks <- setdiff(filtered.peaks, names(which(rs3 < 0.05 * cell_num)))
  filtered.peaks <- filtered.peaks[!is.na(filtered.peaks)]

  # --------------------------------------------------------------------------
  # STEP 4: Prepare E-P Links by Direction
  # --------------------------------------------------------------------------
  ## Positive E-P links + Up DEGs (Activators)
  ep_positive_subset <- ep_positive[gene_name %in% interested_genes_up]

  ## Negative E-P links + Down DEGs (Repressors)
  ep_negative_subset <- ep_negative[gene_name %in% interested_genes_down]

  ## Filter by TF-bound, accessible peaks
  sele.tf.mat <- motif_pk_match[, interested_tfs, drop = FALSE]
  sele.peaks  <- names(which(rowSums(sele.tf.mat > 0) > 0))
  sele.peaks  <- intersect(sele.peaks, filtered.peaks)

  ep_positive_subset <- ep_positive_subset[enhancer_peak %in% sele.peaks]
  ep_negative_subset <- ep_negative_subset[enhancer_peak %in% sele.peaks]
  
  # --------------------------------------------------------------------------
  # STEP 5: Build Activator TF Regulons (Positive E-P + Up DEGs)
  # --------------------------------------------------------------------------
  cat("\n--- Processing ACTIVATOR TFs ---\n")

  tf_regulons_activator <- list()
  open.frac.pks0 <- open.frac.pks[, cell_state0]
  names(open.frac.pks0) <- rownames(open.frac.pks)

  for (TF0 in interested_tfs) {
    peaks0 <- names(which(sele.tf.mat[, TF0] > 0))
    ep0 <- ep_positive_subset[enhancer_peak %in% peaks0]

    if (nrow(ep0) > 0) {
      ep0 <- subset(ep0, select = c("gene_name", "Estimate", "P_value",
                                     "fdr", "enhancer_peak"))
      ep0$peak_strength <- open.frac.pks0[ep0$enhancer_peak]
      ep0[, "score" := -log10(fdr)]
      ep0$TF <- TF0
      ep0[, "edge_strength" := sum(Estimate * peak_strength), by = gene_name]
      ep0[, "Estimate" := max(Estimate), by = gene_name]
      ep0[, "score" := mean(score), by = gene_name]
      ep0[, "peaks" := paste0(enhancer_peak, collapse = ","), by = gene_name]
      ep0[, "npeaks" := .N, by = gene_name]
      ep0 <- subset(ep0, select = c("TF", "gene_name", "Estimate", "score",
                                     "peaks", "npeaks", "edge_strength"))
      ep0 <- ep0[Estimate > Estimate_cutoff]
      ep0$regulation_type <- "activator"
      tf_regulons_activator[[TF0]] <- ep0[!duplicated(ep0)]
    }
  }

  tf_regulons_activator_comb <- do.call("rbind", tf_regulons_activator)
  if (is.null(tf_regulons_activator_comb)) {
    tf_regulons_activator_comb <- data.table()
  }
  cat("Activator TF-gene links:", nrow(tf_regulons_activator_comb), "\n")
  if (nrow(tf_regulons_activator_comb) > 0) {
    cat("  Unique activator TFs:", length(unique(tf_regulons_activator_comb$TF)), "\n")
    cat("  Unique target genes:", length(unique(tf_regulons_activator_comb$gene_name)), "\n")
  }

  # --------------------------------------------------------------------------
  # STEP 6: Build Repressor TF Regulons (Negative E-P + Down DEGs)
  # --------------------------------------------------------------------------
  cat("\n--- Processing REPRESSOR TFs ---\n")

  tf_regulons_repressor <- list()

  for (TF0 in interested_tfs) {
    peaks0 <- names(which(sele.tf.mat[, TF0] > 0))
    ep0 <- ep_negative_subset[enhancer_peak %in% peaks0]

    if (nrow(ep0) > 0) {
      ep0 <- subset(ep0, select = c("gene_name", "Estimate", "P_value",
                                     "fdr", "enhancer_peak"))
      ep0$peak_strength <- open.frac.pks0[ep0$enhancer_peak]
      ep0[, "score" := -log10(fdr)]
      ep0$TF <- TF0
      ## Key differences from activators:
      ##   - edge_strength uses abs(Estimate) (negative values made positive)
      ##   - min(Estimate) instead of max(Estimate)
      ep0[, "edge_strength" := sum(abs(Estimate) * peak_strength), by = gene_name]
      ep0[, "Estimate" := min(Estimate), by = gene_name]
      ep0[, "score" := mean(score), by = gene_name]
      ep0[, "peaks" := paste0(enhancer_peak, collapse = ","), by = gene_name]
      ep0[, "npeaks" := .N, by = gene_name]
      ep0 <- subset(ep0, select = c("TF", "gene_name", "Estimate", "score",
                                     "peaks", "npeaks", "edge_strength"))
      ep0 <- ep0[Estimate < -Estimate_cutoff]
      ep0$regulation_type <- "repressor"
      tf_regulons_repressor[[TF0]] <- ep0[!duplicated(ep0)]
    }
  }

  tf_regulons_repressor_comb <- do.call("rbind", tf_regulons_repressor)
  if (is.null(tf_regulons_repressor_comb)) {
    tf_regulons_repressor_comb <- data.table()
  }
  cat("Repressor TF-gene links:", nrow(tf_regulons_repressor_comb), "\n")
  if (nrow(tf_regulons_repressor_comb) > 0) {
    cat("  Unique repressor TFs:", length(unique(tf_regulons_repressor_comb$TF)), "\n")
    cat("  Unique target genes:", length(unique(tf_regulons_repressor_comb$gene_name)), "\n")
  }

  # --------------------------------------------------------------------------
  # STEP 7: Combine Activators and Repressors
  # --------------------------------------------------------------------------
  tf_regulons.comb <- rbind(tf_regulons_activator_comb, tf_regulons_repressor_comb)

  if (nrow(tf_regulons.comb) > 0) {
    tf_regulons.comb <- tf_regulons.comb[order(-score)]
  }

  cat("\n=== COMBINED REGULONS ===\n")
  cat("Total TF-gene links:", nrow(tf_regulons.comb), "\n")
  if (nrow(tf_regulons.comb) > 0) {
    cat("  Activator links:", sum(tf_regulons.comb$regulation_type == "activator"), "\n")
    cat("  Repressor links:", sum(tf_regulons.comb$regulation_type == "repressor"), "\n")
  }

  # --------------------------------------------------------------------------
  # STEP 8: Save Per-TAM Regulons
  # --------------------------------------------------------------------------
  cell_state1 <- gsub("/", "-", cell_state0, fixed = TRUE)
  cell_state1 <- gsub(" ", "-", cell_state1, fixed = TRUE)

  tf_regulon_fname <- file.path(OUTPUT_DIR,
    paste0("TF_regulons_", cell_state1, ".tsv"))
  write.table(tf_regulons.comb, file = tf_regulon_fname,
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat("Saved regulons to:", tf_regulon_fname, "\n")

  ## Add to combined data
  tf_regulons.comb$cell_state <- cell_state0
  tf_regulons.comb_all <- rbind(tf_regulons.comb_all, tf_regulons.comb)

  ## Summary data for combined output
  if (nrow(tf_regulons.comb) > 0) {
    pdata <- data.table(
      "TF"       = names(sort(table(tf_regulons.comb$TF))),
      "nTargets" = as.numeric(sort(table(tf_regulons.comb$TF))))
    pdata$TF <- factor(pdata$TF,
      levels = names(sort(table(tf_regulons.comb$TF), decreasing = FALSE)))
    pdata$Prop_Target <- pdata$nTargets /
      length(unique(tf_regulons.comb$gene_name))

    tf_reg_type <- tf_regulons.comb %>%
      group_by(TF) %>%
      summarise(
        has_activator = any(regulation_type == "activator"),
        has_repressor = any(regulation_type == "repressor")
      ) %>%
      mutate(
        TF_type = case_when(
          has_activator & has_repressor ~ "both",
          has_activator                 ~ "activator",
          has_repressor                 ~ "repressor"
        )
      )
    pdata <- pdata %>% left_join(tf_reg_type %>% select(TF, TF_type), by = "TF")
    pdata$cell_state <- cell_state0
    pdata_all <- rbind(pdata_all, pdata)
  }
}

# ==============================================================================
# SAVE COMBINED RESULTS
# ==============================================================================
cat("\n==========================================\n")
cat("Saving Combined Results\n")
cat("==========================================\n")

## Combined regulons (RDS + CSV)
saveRDS(tf_regulons.comb_all,
  file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".rds")))
write.csv(tf_regulons.comb_all,
  file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".csv")),
  row.names = FALSE)
cat("Saved combined regulons\n")

## Summary statistics
if (!is.null(pdata_all) && nrow(pdata_all) > 0) {
  pdata_all <- pdata_all[order(pdata_all$cell_state, -pdata_all$nTargets), ]
  saveRDS(pdata_all,
    file.path(OUTPUT_DIR, paste0("Summary_", OUTPUT_STEM, ".rds")))
  write.csv(pdata_all,
    file.path(OUTPUT_DIR, paste0("Summary_", OUTPUT_STEM, ".csv")),
    row.names = FALSE)
  cat("Saved summary statistics\n")
}



