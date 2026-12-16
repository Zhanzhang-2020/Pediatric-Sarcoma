BASE_DIR <- "/path/to/your/snMultiome"

library(Seurat)
library(Signac)
library(data.table)
library(RColorBrewer)
library(R.utils)
library(ggplot2)
library(limma)
library(openxlsx)
library(AUCell)
library(infercnv)
library(dplyr)

RESULTS_DIR <- file.path(BASE_DIR, "../snMultiome/Results/Cell_type_annotation/")

# ---- 1. Prepare per-sample objects for inferCNV ----

seurat.rna_filtered_full <- readRDS(
  file = file.path(BASE_DIR, "SeuratObj/RNA_combine_sarcoma.rds"))

# Split and save per sample
seurat.rna_list <- SplitObject(seurat.rna_filtered_full, split.by = "sample.name")
for (sample0 in names(seurat.rna_list)) {
  saveRDS(seurat.rna_list[[sample0]],
          file = file.path(BASE_DIR,
                           paste0("SeuratObj/ForInferCNV_Bysample_AllCells/RNA_",
                                  sample0, ".rds")))
}
