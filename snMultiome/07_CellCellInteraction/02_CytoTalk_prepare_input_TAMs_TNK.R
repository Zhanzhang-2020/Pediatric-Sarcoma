library(Seurat)
library(CytoTalk)

BASE_DIR <- "/path/to/your/"     # parent sarcoma directory
ANNOTATION_COL <- "Ctype.all"
MIN_CELLS <- 50
SUBSAMPLING <- FALSE

OUTPUT_DIR <- file.path(BASE_DIR, "snMultiome/Results/L_R_Interaction/cytotalk/TAMs_TNK/Subset")
dir.create(file.path(OUTPUT_DIR, "Input"), recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. Load Seurat object
# ==============================================================================

seurat_obj <- readRDS(file.path(BASE_DIR,
  "snMultiome/SeuratObj",
  "RNA_integrated_sarcoma.rds"))

print(table(seurat_obj[[ANNOTATION_COL]]))

# ==============================================================================
# 2. Identify cell types with sufficient cells
# ==============================================================================

cluster_cell_counts <- unlist(table(seurat_obj[[ANNOTATION_COL]][, 1]))
clusters_of_interest <- names(cluster_cell_counts[cluster_cell_counts > MIN_CELLS])

# ==============================================================================
# 3. Split object and generate per-cell-type expression matrices
# ==============================================================================

list_seurat_objects <- SplitObject(seurat_obj, split.by = ANNOTATION_COL)

for (cluster in clusters_of_interest) {

  seurat_ct <- list_seurat_objects[[cluster]]
  num_cells <- ncol(seurat_ct)

  # Re-create and normalize to get clean expression matrix
  seurat_new <- CreateSeuratObject(seurat_ct@assays$RNA@counts, names.delim = "___")
  seurat_new <- NormalizeData(seurat_new)

  log_norm_data <- seurat_new@assays$RNA$data


  # Write CSV
  csv_file <- file.path(OUTPUT_DIR, "Input", paste0("scRNAseq_", cluster, ".csv"))
  write.csv(log_norm_data, csv_file, quote = FALSE, row.names = TRUE, col.names = TRUE)
}
