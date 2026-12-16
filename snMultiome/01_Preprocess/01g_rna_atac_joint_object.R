# -- Configuration -----------------------------------------------------------

# ==== USER-DEFINED PATHS (must be set by user) ====
BASE_DIR <- "/path/to/your/project"       # Project data root

OUTDIR <- file.path(BASE_DIR, "snMultiome", "SeuratObj")

RNA_INTERSECT_FILE <- file.path(OUTDIR, "RNA_integrated_intersect.rds")
ATAC_INTERSECT_FILE  <- file.path(OUTDIR, "ATAC_combine_intersect.rds")

# -- Load libraries ----------------------------------------------------------
library(Seurat)
library(Signac)
library(data.table)

# -- Load intersected objects ------------------------------------------------
atac_merge_sub <- readRDS(ATAC_INTERSECT_FILE)
rna_data_sub   <- readRDS(RNA_INTERSECT_FILE)

# -- Prepare joint metadata --------------------------------------------------
meta_atac <- atac_merge_sub@meta.data
meta_rna  <- rna_data_sub@meta.data

meta_joint <- meta_rna

meta_joint$nCount_ATAC   <- meta_atac$nCount_ATAC
meta_joint$nFeature_ATAC <- meta_atac$nFeature_ATAC

# -- Create joint Seurat object ----------------------------------------------
joint_obj <- CreateSeuratObject(counts = rna_data_sub@assays$RNA@counts)

atac_assay <- CreateChromatinAssay(
  counts = atac_merge_sub@assays$ATAC@counts,
  sep = c(":", "-"),
  genome = "hg38",
  min.cells = 10
)
joint_obj[["ATAC"]] <- atac_assay
joint_obj <- AddMetaData(joint_obj, metadata = meta_joint)

meta_tmp <- joint_obj@meta.data
joint_obj <- AddMetaData(joint_obj, meta_tmp)

# -- RNA processing ----------------------------------------------------------
DefaultAssay(joint_obj) <- "RNA"
joint_obj <- NormalizeData(joint_obj)
joint_obj <- FindVariableFeatures(joint_obj, nfeatures = 1500)

# Filter genes expressed in <1% of cells
cell.express.perc <- rowSums(joint_obj@assays$RNA@counts >= 1) / ncol(joint_obj@assays$RNA@counts)
sel.features <- setdiff(
  VariableFeatures(joint_obj),
  names(cell.express.perc)[cell.express.perc < 0.01]
)
VariableFeatures(joint_obj) <- sel.features

joint_obj <- ScaleData(
  joint_obj,
  features = VariableFeatures(joint_obj),
  vars.to.regress = c("percent.mt", "nCount_RNA", "nFeature_RNA",
                       "HeatShock.Score1", "S.Score", "G2M.Score")
)
joint_obj <- RunPCA(joint_obj, npc = 50, verbose = FALSE,
                    features = VariableFeatures(joint_obj))
joint_obj <- RunUMAP(joint_obj, reduction = "pca", dims = 1:30,
                     reduction.name = "pca30", return.model = TRUE)

# -- ATAC processing ---------------------------------------------------------
DefaultAssay(joint_obj) <- "ATAC"
joint_obj <- FindTopFeatures(joint_obj, min.cutoff = 5)
joint_obj <- RunTFIDF(joint_obj)
joint_obj <- RunSVD(joint_obj)
joint_obj <- RunUMAP(joint_obj, reduction = "lsi", dims = 1:30,
                     reduction.name = "lsi30", return.model = TRUE)

# -- Save joint object -------------------------------------------------------
saveRDS(joint_obj,
        file = file.path(OUTDIR, "(RNA+ATAC)_combine_sarcoma.rds"))
