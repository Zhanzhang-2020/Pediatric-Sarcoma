# -- Configuration -----------------------------------------------------------

# ==== USER-DEFINED PATHS (must be set by user) ====
BASE_DIR <- "/path/to/your/project"       # Project data root

OUTDIR <- file.path(BASE_DIR, "snMultiome", "SeuratObj")

RNA_OBJ_FILE  <- file.path(OUTDIR, "RNA_integrated.rds")
ATAC_OBJ_FILE <- file.path(OUTDIR, "ATAC_combine.rds")

# Multiome samples (those with paired RNA+ATAC data)
MULTIOME_SAMPLES <- c(
  "SS1", "SS3", "OS12", "OS13", "OS2D", "OS3D",
  "EW10", "EW12", "EW13", "EW14", "EW2D", "EW3D", "EW4D", "EW5D", "EW6D",
  "AR10", "AR11", "AR12", "AR1D", "AR2D", "AR2M1", "AR3D", "AR4D",
  "ER11", "ER15", "ER1D", "ER2D", "ER4D", "ER7D"
)

# -- Load libraries ----------------------------------------------------------
library(Seurat)
library(data.table)

# -- Load objects ------------------------------------------------------------
rna_data   <- readRDS(RNA_OBJ_FILE)
atac_merge <- readRDS(ATAC_OBJ_FILE)

# -- Subset to multiome samples ---------------------------------------------
Idents(rna_data) <- "sample.name"
rna_data_sub <- subset(rna_data, idents = MULTIOME_SAMPLES)

Idents(atac_merge) <- "sample.name"
atac_merge_sub <- subset(atac_merge, idents = MULTIOME_SAMPLES)

# -- Intersect barcodes and subset -------------------------------------------
meta_rna  <- rna_data_sub@meta.data
meta_rna$barcode <- rownames(meta_rna)
meta_atac <- atac_merge_sub@meta.data

shared_barcodes <- intersect(meta_rna$barcode, meta_atac$barcode)

# Subset RNA to shared barcodes
meta_rna_sub <- meta_rna[meta_rna$barcode %in% shared_barcodes, ]
rna_data_intersect <- AddMetaData(rna_data_sub, metadata = meta_rna_sub)
Idents(rna_data_intersect) <- "sample.name"
rna_data_intersect <- subset(rna_data_intersect, idents = MULTIOME_SAMPLES)

# Subset ATAC to shared barcodes
meta_atac_sub <- meta_atac[rownames(meta_atac) %in% shared_barcodes, ]
atac_merge_intersect <- AddMetaData(atac_merge_sub, metadata = meta_atac_sub)
Idents(atac_merge_intersect) <- "sample.name"
atac_merge_intersect <- subset(atac_merge_intersect, idents = MULTIOME_SAMPLES)

# Save intersection subsets
saveRDS(rna_data_intersect,
        file = file.path(OUTDIR, "RNA_integrated_intersect.rds"))
saveRDS(atac_merge_intersect,
        file = file.path(OUTDIR, "ATAC_combine_intersect.rds"))
