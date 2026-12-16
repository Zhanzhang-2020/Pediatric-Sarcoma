# -- Configuration -----------------------------------------------------------

# ==== USER-DEFINED PATHS (must be set by user) ====
BASE_DIR <- "/path/to/your/project"       # Project data root

# ==== REPOSITORY PATHS (relative to this script repo) ====
SCRIPT_DIR <- "/path/to/Scripts"           # Root of the deposited Scripts/ folder

# Derived data paths
SAMPLE_OBJ_DIR <- file.path(BASE_DIR, "Seurat_obj", "BySample", "Filtered_Obj_rna")
OUTPUT_DIR     <- file.path(BASE_DIR, "Seurat_obj")

# Reference data (bundled in repository)
CELL_CYCLE_FILE  <- file.path(SCRIPT_DIR, "reference_data", "regev_lab_cell_cycle_genes.txt")
HEAT_SHOCK_FILE  <- file.path(SCRIPT_DIR, "reference_data", "heat_shock_geneList.txt")

# -- Load libraries ----------------------------------------------------------
library(Seurat)
library(Signac)
library(data.table)
library(R.utils)
library(ggplot2)
library(Matrix)

# -- Combine per-sample objects ----------------------------------------------
seurat.file <- dir(SAMPLE_OBJ_DIR, pattern = "\\.rds$")

# Initialize with first sample
seurat.combine <- readRDS(file.path(SAMPLE_OBJ_DIR, seurat.file[1]))
sample.name <- paste0(unique(seurat.combine$patientID))
seurat.combine$sample.name <- sample.name
meta <- seurat.combine@meta.data
rna.mtx <- seurat.combine[["RNA"]]@counts

# Iteratively merge remaining samples
for (file0 in seurat.file[-1]) {
  seurat.combine <- readRDS(file.path(SAMPLE_OBJ_DIR, file0))
  sample.name <- paste0(unique(seurat.combine$patientID))
  seurat.combine$sample.name <- sample.name
  meta0 <- seurat.combine@meta.data
  meta <- rbind(meta, meta0)

  rna.mtx0 <- seurat.combine[["RNA"]]@counts
  rna.mtx <- t(Matrix.utils::rBind.fill(t(rna.mtx), t(rna.mtx0), fill = 0))
}

# -- Create combined Seurat object ------------------------------------------
seurat.rna <- CreateSeuratObject(rna.mtx)
seurat.rna <- NormalizeData(seurat.rna)
seurat.rna <- AddMetaData(seurat.rna, metadata = meta)
seurat.rna$percent.mt <- seurat.rna$percent.mt / 100

# -- Variable feature selection (filter <1% expressed genes) -----------------
DefaultAssay(seurat.rna) <- "RNA"
seurat.rna <- FindVariableFeatures(seurat.rna, nfeatures = 1500)

cell.express.perc <- rowSums(seurat.rna@assays$RNA@counts >= 1) / ncol(seurat.rna@assays$RNA@counts)
sel.features <- setdiff(
  VariableFeatures(seurat.rna),
  names(cell.express.perc)[cell.express.perc < 0.01]
)
VariableFeatures(seurat.rna) <- sel.features

# -- Cell cycle scoring ------------------------------------------------------
cycle3 <- fread(CELL_CYCLE_FILE, header = FALSE)$V1
s.genes   <- cycle3[1:43]
g2m.genes <- cycle3[44:97]
seurat.rna <- CellCycleScoring(
  object = seurat.rna,
  s.features = s.genes,
  g2m.features = g2m.genes,
  set.ident = TRUE
)

# -- Heat shock scoring ------------------------------------------------------
heat_shock_gene <- fread(HEAT_SHOCK_FILE)$`Approved symbol`
seurat.rna <- AddModuleScore(
  seurat.rna,
  features = list(heat_shock_gene),
  name = "HeatShock.Score"
)

# -- Scale data with covariate regression ------------------------------------
seurat.rna <- ScaleData(
  seurat.rna,
  features = VariableFeatures(seurat.rna),
  vars.to.regress = c("percent.mt", "HeatShock.Score", "nCount_RNA", "nFeature_RNA", "S.Score", "G2M.Score")
)

# -- Dimensionality reduction and clustering ---------------------------------
seurat.rna <- RunPCA(seurat.rna, npc = 50, verbose = FALSE,
                     features = VariableFeatures(seurat.rna))

seurat.rna <- RunUMAP(seurat.rna, dims = 1:50, reduction.name = "pc50_")

seurat.rna <- FindNeighbors(seurat.rna, dims = 1:50, reduction = "pca", graph.name = "knn50_")
seurat.rna <- FindClusters(seurat.rna, res = c(0.2, 0.4, 0.6, 0.8),graph.name = "knn50_")

# -- Save combined object ----------------------------------------------------
saveRDS(seurat.rna,
        file = file.path(OUTPUT_DIR, "RNA_combine_sarcoma.rds"))
