library(Biobase)
library(liana)
library(Seurat)
library(data.table)
library(dplyr)
library(patchwork)
library(tidyverse)
library(magrittr)

BASE_DIR <- "/path/to/your/"
OUTPUT_DIR <- file.path(BASE_DIR, "snMultiome/Results/L_R_Interaction/LIANA")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

ANNOTATION_COL <- "Ctype.all"

# ==============================================================================
# 1. Load Seurat object (snRNA input)
# ==============================================================================

seurat_obj <- readRDS(file.path(BASE_DIR,
  "snMultiome/SeuratObj",
  "RNA_integrated_sarcoma.rds"))

print(table(seurat_obj[[ANNOTATION_COL]]))
Idents(seurat_obj) <- ANNOTATION_COL

# ==============================================================================
# 2. Run LIANA with multiple methods
# ==============================================================================

liana_results <- liana_wrap(
  seurat_obj,
  idents_col = ANNOTATION_COL,
  resource = "Consensus",
  method = c("natmi", "connectome", "logfc", "sca", "cellphonedb")
)

# ==============================================================================
# 3. Save results
# ==============================================================================

saveRDS(liana_results,
        file.path(OUTPUT_DIR, "Sarcoma_output_Liana.rds"))

