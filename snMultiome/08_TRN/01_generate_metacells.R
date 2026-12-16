library(Seurat)
library(Signac)
library(tidyverse)
library(cowplot)
library(patchwork)
library(WGCNA)
library(hdWGCNA)
library(pheatmap)
library(dplyr)
library(RColorBrewer)

enableWGCNAThreads(nThreads = 8)

# -- Configuration -----------------------------------------------------------
BASE_DIR        <- "/path/to/your/snMultiome"
SARCOMA_DIR     <- "/path/to/your/Sarcoma"     # parent sarcoma directory
TRN_RESULTS_DIR <- file.path(BASE_DIR, "Script/TRN_analysis/Results/TRN")

METACELL_K          <- 10
METACELL_MAX_SHARED <- 2
METACELL_MIN_CELLS  <- 10
GENE_FRACTION       <- 0.02

# -- Helper: Build metacells for one cell group --------------------------------
build_metacells <- function(seurat_obj, group_by, reduction, assay_rna = "RNA",
                            assay_atac = "ATAC") {
  seurat_obj <- SetupForWGCNA(
    seurat_obj,
    gene_select = "fraction",
    fraction    = GENE_FRACTION,
    wgcna_name  = "EP_meta"
  )

  # ATAC metacells
  DefaultAssay(seurat_obj) <- assay_atac
  seurat_atac <- MetacellsByGroups(
    seurat_obj = seurat_obj,
    min_cells   = METACELL_MIN_CELLS,
    group.by    = group_by,
    reduction   = reduction,
    k           = METACELL_K,
    max_shared  = METACELL_MAX_SHARED,
    ident.group = group_by
  )
  metacell_atac <- GetMetacellObject(seurat_atac)

  # RNA metacells
  DefaultAssay(seurat_obj) <- assay_rna
  seurat_rna <- MetacellsByGroups(
    seurat_obj = seurat_obj,
    min_cells   = METACELL_MIN_CELLS,
    group.by    = group_by,
    reduction   = reduction,
    k           = METACELL_K,
    max_shared  = METACELL_MAX_SHARED,
    ident.group = group_by
  )
  metacell_rna <- GetMetacellObject(seurat_rna)

  return(list(rna = metacell_rna, atac = metacell_atac))
}

# ==============================================================================
# 1. TAMs Metacells
# ==============================================================================
TAMs_multiome <- readRDS(file.path(
  BASE_DIR, "SeuratObj",
  "(RNA+ATAC)_TAMs_sarcoma_integrated.rds"
))

mc_TAMs <- build_metacells(TAMs_multiome, group_by = "Ctype.TAMs",
                           reduction = "UMAP_rna_atac_int")
metacell_rna0  <- mc_TAMs$rna
metacell_atac0 <- mc_TAMs$atac

# ==============================================================================
# 2. Other Immune Cells Metacells
# ==============================================================================
Immune_multiome <- readRDS(file.path(
  BASE_DIR, "SeuratObj",
  "(RNA+ATAC)_Immune_integrated.rds"
))

Idents(Immune_multiome) <- "Ctype.Immune"
Immune_multiome_sub <- subset(Immune_multiome,
                               idents = c("B_cells", "cDC", "NK_cells",
                                          "pDC", "CD4+T", "CD8+T", "Treg"))

mc_Immune <- build_metacells(Immune_multiome_sub, group_by = "Ctype.Immune",
                             reduction = "UMAP_rna_atac_int")
metacell_rna1  <- mc_Immune$rna
metacell_atac1 <- mc_Immune$atac

# ==============================================================================
# 3. Normal Cell Metacells
# ==============================================================================
normal_multiome <- readRDS(file.path(
  SARCOMA_DIR,
  "Script/TRN_analysis/pre_process",
  "(RNA+ATAC)_combine_Normal_integrated.rds"
))

Idents(normal_multiome) <- "Ctype.all"
normal_multiome_sub <- subset(normal_multiome,
                               idents = c("Endothelial_cells", "Fibroblast"))

mc_Normal <- build_metacells(normal_multiome_sub, group_by = "Ctype.all",
                             reduction = "umap_int")
metacell_rna2  <- mc_Normal$rna
metacell_atac2 <- mc_Normal$atac

# ==============================================================================
# 4. Tumor Cells Metacells
# ==============================================================================
Tumor_multiome_sub <- readRDS(file.path(
  SARCOMA_DIR,
  "Script/TRN_analysis/pre_process",
  "(RNA+ATAC)_combine_Tumor_integrated.rds"
))

mc_Tumor <- build_metacells(Tumor_multiome_sub, group_by = "Ctype.all",
                            reduction = "umap_int")
metacell_rna3  <- mc_Tumor$rna
metacell_atac3 <- mc_Tumor$atac

# ==============================================================================
# 5. Merge All Metacells
# ==============================================================================
metacell_rna_merged  <- merge(metacell_rna0,
                               c(metacell_rna1, metacell_rna2, metacell_rna3))
metacell_atac_merged <- merge(metacell_atac0,
                               c(metacell_atac1, metacell_atac2, metacell_atac3))

stopifnot(all(colnames(metacell_rna_merged) == colnames(metacell_atac_merged)))

# Normalize
metacell_atac_merged <- RunTFIDF(metacell_atac_merged)
metacell_rna_merged  <- NormalizeData(metacell_rna_merged)

smooth_rna  <- as.matrix(metacell_rna_merged@assays$RNA@data)
smooth_atac <- as.matrix(metacell_atac_merged@assays$ATAC@data)
stopifnot(all(colnames(smooth_rna) == colnames(smooth_atac)))

# ==============================================================================
# 6. Save RNA and ATAC metacell objects
# ==============================================================================
saveRDS(smooth_rna,  file.path(TRN_RESULTS_DIR,
        "TAMs_multiome_rna_metacell_expr_latest.rds"))
saveRDS(smooth_atac, file.path(TRN_RESULTS_DIR,
        "TAMs_multiome_atac_metacell_access_latest.rds"))
