library(Seurat)
library(CytoTalk)

BASE_DIR       <- "/path/to/your/"
ANNOTATION_COL <- "Ctype.all"
SUBTYPE_COL    <- "subtype"
MIN_CELLS      <- 5
MAX_CELLS      <- 5000

TUMOR_TYPES <- c("ARMS_tumor", "ERMS_tumor", "Ewing_tumor",
                  "OS_tumor", "SS_tumor")

OUTPUT_DIR <- file.path(BASE_DIR, "snMultiome/Results/L_R_Interaction/cytotalk")

# ==============================================================================
# 1. Load Seurat object (snRNA input)
# ==============================================================================

seurat_obj <- readRDS(file.path(BASE_DIR,
  "snMultiome/SeuratObj",
  "RNA_integrated_sarcoma.rds"))

# ==============================================================================
# 2. Downsample tumor cells
# ==============================================================================

meta <- seurat_obj@meta.data
meta$selection <- "keep"

for (tumor_type in TUMOR_TYPES) {
  tumor_cells <- rownames(meta[meta[[ANNOTATION_COL]] == tumor_type, ])
  n_tumor <- length(tumor_cells)

  if (n_tumor > MAX_CELLS) {
    meta[tumor_cells, "selection"] <- "removed"
    keep_idx <- sample(tumor_cells, MAX_CELLS)
    meta[keep_idx, "selection"] <- "keep"
  } else {
  }
}

seurat_obj <- AddMetaData(seurat_obj, meta)
Idents(seurat_obj) <- "selection"
seurat_obj <- subset(seurat_obj, idents = "keep")
seurat_obj <- NormalizeData(seurat_obj)

saveRDS(seurat_obj, file.path(OUTPUT_DIR, "seurat_TumorDownsample.rds"))

# ==============================================================================
# 3. Generate per-subtype, per-cell-type expression CSVs (input for CytoTalk)
# ==============================================================================

SUBTYPES <- unique(seurat_obj[[SUBTYPE_COL]][, 1])

for (subtype in SUBTYPES) {

  # Subset to this subtype
  Idents(seurat_obj) <- SUBTYPE_COL
  seurat_sub <- subset(seurat_obj, idents = subtype)

  # Identify cell types with sufficient cells
  cluster_counts <- unlist(table(seurat_sub[[ANNOTATION_COL]][, 1]))
  clusters_of_interest <- names(cluster_counts[cluster_counts > MIN_CELLS])

  # Split by cell type
  list_seurat_objects <- SplitObject(seurat_sub, split.by = ANNOTATION_COL)

  # Create output directory for this subtype
  subtype_input_dir <- file.path(OUTPUT_DIR, subtype, "Subset", "Input")
  dir.create(subtype_input_dir, recursive = TRUE, showWarnings = FALSE)

  for (cluster in clusters_of_interest) {

    seurat_ct <- list_seurat_objects[[cluster]]
    num_cells <- ncol(seurat_ct)

    # Re-create and normalize to get clean expression matrix
    seurat_new <- CreateSeuratObject(seurat_ct@assays$RNA@counts,
                                      names.delim = "___")
    seurat_new <- NormalizeData(seurat_new)

    log_norm_data <- seurat_new@assays$RNA$data

    # Write CSV
    csv_file <- file.path(subtype_input_dir,
                           paste0("scRNAseq_", cluster, ".csv"))
    write.csv(log_norm_data, csv_file,
              quote = FALSE, row.names = TRUE, col.names = TRUE)
  }
}
