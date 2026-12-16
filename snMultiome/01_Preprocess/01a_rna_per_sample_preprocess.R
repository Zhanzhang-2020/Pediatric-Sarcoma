# -- Configuration -----------------------------------------------------------

# ==== USER-DEFINED PATHS (must be set by user) ====
BASE_DIR <- "/path/to/your/project"       # Project data root

# ==== REPOSITORY PATHS (relative to this script repo) ====
SCRIPT_DIR <- "/path/to/Scripts"           # Root of the deposited Scripts/ folder

# Derived data paths (adjust if your directory layout differs)
CELLRANGER_DIR <- file.path(BASE_DIR, "snMultiome", "CellrangerResult", "data", "RNA")
METADATA_DIR   <- file.path(BASE_DIR, "Seurat_obj", "metadata")
OUTPUT_DIR     <- file.path(BASE_DIR, "Seurat_obj", "BySample", "Filtered_Obj_rna")
FIGURE_DIR     <- file.path(BASE_DIR, "Seurat_obj", "figures")

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

# -- Load libraries ----------------------------------------------------------
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(data.table)
library(RColorBrewer)
library(R.utils)
library(ggplot2)
library(limma)
library(dplyr)
library(plyr)

source(file.path(SCRIPT_DIR, "Utilities", "Integration_RPCA.R"))
source(file.path(SCRIPT_DIR, "Utilities", "scDataAnalysis_Utilities.R"))
source(file.path(SCRIPT_DIR, "Utilities", "DF.R"))

# -- Define sample names -----------------------------------------------------
# All sarcoma samples across batches
sample_names <- c(
  "AR597", "ER918", "EW662",
  "AR10", "AR11", "AR12", "ER11", "ER15",
  "EW10", "EW12", "EW13", "EW14",
  "OS12", "OS13", "SS1", "SS3",
  "ER1D", "ER2D", "ER4D", "ER7D",
  "AR1D", "AR2D", "AR2M1", "AR3D", "AR4D",
  "EW6D", "EW5D", "EW4D", "EW3D", "EW2D",
  "OS2D", "OS3D"
)


# -- Build data path table ---------------------------------------------------
data.path <- data.table()
for (sample1 in sample_names) {
  dir.cellranger0 <- file.path(CELLRANGER_DIR, sample1)
  patientID0 <- unlist(strsplit(sample1, "_"))[1]
  data.path.tmp <- data.table(
    "sample.name"     = sample1,
    "patient.ID"      = patientID0,
    "cellranger.path" = dir.cellranger0
  )
  data.path <- rbind(data.path, data.path.tmp)
}

saveRDS(data.path, file = file.path(METADATA_DIR, "AllDataPath.rds"))

# -- Process each sample -----------------------------------------------------
use_multiome <- TRUE

for (sample0 in sample_names) {

  # Read 10X data
  counts <- Read10X(paste0(
    data.path[data.path$sample.name == sample0, ]$cellranger.path,
    "/outs/filtered_feature_bc_matrix/"
  ))

  # Remove doublets
  RNA.bc <- FindDoublets(counts, multiome = use_multiome)
  filtered.bc <- RNA.bc

  # Extract RNA counts
  if (use_multiome) {
    RNA.count.filter.mtx <- counts$`Gene Expression`[, filtered.bc]
  } else {
    RNA.count.filter.mtx <- counts[, filtered.bc]
  }

  # Create Seurat object
  seurat.combine <- CreateSeuratObject(RNA.count.filter.mtx, assay = "RNA")
  seurat.combine[["percent.mt"]] <- PercentageFeatureSet(seurat.combine, pattern = "^MT-")
  seurat.combine <- RenameCells(seurat.combine, add.cell.id = sample0)

  # Add metadata
  seurat.combine$patientID <- data.path[data.path$sample.name == sample0, ]$patient.ID

  # QC filtering
  seurat.combine <- subset(
    x = seurat.combine,
    subset = nFeature_RNA < 7000 &
             nFeature_RNA > 400 &
             percent.mt < 10
  )

  # RNA preprocessing
  DefaultAssay(seurat.combine) <- "RNA"
  seurat.combine <- NormalizeData(seurat.combine)
  seurat.combine <- FindVariableFeatures(seurat.combine, selection.method = "vst", nfeatures = 2000)
  seurat.combine <- ScaleData(seurat.combine)
  seurat.combine <- RunPCA(seurat.combine, npcs = 50, verbose = FALSE)
  seurat.combine <- RunUMAP(seurat.combine, dims = 1:50, reduction.name = "pca50_")
  seurat.combine <- FindNeighbors(seurat.combine, dims = 1:50)
  seurat.combine <- FindClusters(seurat.combine, resolution = 0.4)

  # Save UMAP plot
  Idents(seurat.combine) <- "patientID"
  pp1 <- DimPlot(seurat.combine, label = TRUE, repel = TRUE,
                 reduction = "pca50_") + NoLegend()
  ggsave(pp1,
         filename = file.path(FIGURE_DIR, paste0(sample0, "defaultUMAP.eps")),
         device = "eps", width = 9, height = 7)

  # Save per-sample Seurat object
  saveRDS(seurat.combine,
          file = file.path(OUTPUT_DIR, paste0(sample0, "_rnaSeuratObj.rds")))

}


