library(Seurat)
library(tidyverse)
library(patchwork)
library(readr)
library(dplyr)
library(ggrepel)
library(ggplot2)

# -- Configuration ---------------------
BASE_DIR   <- "/path/to/your/"

# -- Parameters ----------------------------------------------------------------
NORMALIZATION_OPTION <- 1
SAMPLE_NAMES <- c("ER15", "ER7", "ER11", "ER2D", "AR1D", "AR12", "AR10", "AR2M1")

# -- Derived paths -------------------------------------------------------------
INPUT_DIR  <- file.path(BASE_DIR, "SeuratObj_Processed")
OUTPUT_DIR <- file.path(BASE_DIR, "SeuratObj")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -- CODEX marker panel --------------------------------------------------------
ALL_FEATURES <- c("CD8", "CD31", "CD45", "CD3e", "CD163", "CD4",
                   "PD-1", "Ki67", "NKG2A", "CD68", "CD206", "ASMA",
                   "IFIT1", "SPP1", "CD44", "NRP1", "VECadherin", "TOX",
                   "CD79a", "Gal-3", "ISG15", "TIM3", "MDK", "MYOD",
                   "LRP1", "CD83", "DES", "F13A1", "HIF1A", "LYVE1",
                   "CD109", "CXCL10", "MYOG", "FOXP3")

# ==============================================================================
# 1. Load Per-Sample Seurat Objects
# ==============================================================================

ob.list <- lapply(SAMPLE_NAMES, function(s) {
  readRDS(file.path(INPUT_DIR, paste0(s, "_CODEX_Mesmer_Processed.rds")))
})
names(ob.list) <- SAMPLE_NAMES

# ==============================================================================
# 2. Normalize, Scale, Reduce, and Cluster Each Sample Independently
# ==============================================================================

for (i in seq_along(ob.list)) {
  DefaultAssay(ob.list[[i]]) <- "CODEX"
  ob.list[[i]] <- NormalizeData(ob.list[[i]], normalization.method = "CLR",
                                 margin = NORMALIZATION_OPTION)
  ob.list[[i]] <- ScaleData(ob.list[[i]])
  ob.list[[i]] <- RunPCA(ob.list[[i]], features = ALL_FEATURES, approx = FALSE)
  ob.list[[i]] <- RunUMAP(ob.list[[i]], dims = 1:20,
                            reduction.name = "UMAP_dim20",
                            reduction.key = "UMAP_dim20_")
  ob.list[[i]] <- FindNeighbors(ob.list[[i]], features = ALL_FEATURES, k.param = 30)
  ob.list[[i]] <- FindClusters(ob.list[[i]], algorithm = 2, resolution = 1)
}

# ==============================================================================
# 3. Merge and Integrate Samples Using RPCA
# ==============================================================================

combined <- merge(x = ob.list[[1]],
                  y = ob.list[-1],
                  add.cell.ids = SAMPLE_NAMES)

allcells.anchors  <- FindIntegrationAnchors(object.list = ob.list,
                                           anchor.features = ALL_FEATURES,
                                           reduction = "rpca")
allcells.combined <- IntegrateData(anchorset = allcells.anchors)

# ==============================================================================
# 4. Dimensionality Reduction on Integrated Data
# ==============================================================================

DefaultAssay(allcells.combined) <- "integrated"
allcells.combined <- ScaleData(allcells.combined, verbose = FALSE)
allcells.combined <- RunPCA(allcells.combined, features = ALL_FEATURES,
                           npcs = 30, verbose = FALSE)
allcells.combined <- RunUMAP(allcells.combined, reduction = "pca", dims = 1:20)

# ==============================================================================
# 5. Save Integrated Object
# ==============================================================================

output_file <- file.path(OUTPUT_DIR, "RMS_RPCA_Integrated.rds")
saveRDS(immune.combined, output_file)
