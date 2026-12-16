library(Seurat)
library(Signac)
library(data.table)
library(dplyr)
library(ggplot2)

BASE_DIR <- "/path/to/your/snMultiome"
OUTPUT_DIR <- file.path(BASE_DIR, "Results/DEG")

TAMS_MULTIOME_PATH <- file.path(BASE_DIR, "SeuratObj",
                                "(RNA+ATAC)_TAMs_sarcoma_integrated.rds")
folders <- c(
  "Multiome_DEGs",
)

for (folder in folders) {
  dir.create(file.path(OUTPUT_DIR, folder), recursive = TRUE, showWarnings = FALSE)
}

TAMs_multiome <- readRDS(TAMS_MULTIOME_PATH)

# ==============================================================================
# DEG Calling Function
# ==============================================================================

run_deg_analysis <- function(seurat_obj,
                             ident_column,
                             assay = "RNA",
                             min.pct = 0.1,
                             logfc.threshold = 0,
                             only.pos = FALSE,
                             max.cells.per.ident = 500,
                             min.cells.group = 10) {

  Idents(seurat_obj) <- ident_column

  DefaultAssay(seurat_obj) <- assay

    de.marker <- FindAllMarkers(seurat_obj, assay = assay,
                                only.pos = only.pos,
                                min.pct = min.pct,
                                logfc.threshold = logfc.threshold,
                                return.thresh = 0.05,
                                slot = "data",
                                max.cells.per.ident = max.cells.per.ident,
                                min.cells.group = min.cells.group)
    
  de.marker <- de.marker[order(de.marker$cluster, -de.marker$avg_log2FC), ]
  
  return(de.marker)
}

set_dir <- file.path(OUTPUT_DIR, folders)

deg <- run_deg_analysis(TAMs_multiome, "Ctype.TAMs",
                                     min.pct = 0.1, logfc.threshold = 0, only.pos = FALSE)
saveRDS(deg, file.path(set_dir, ".rds"))
