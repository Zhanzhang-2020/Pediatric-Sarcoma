library(Seurat)
library(Signac)
library(data.table)
library(ggplot2)
library(R.utils)

BASE_DIR    <- "/path/to/your/snMultiome"
SCRIPT_DIR  <- "/path/to/your/Scripts"   
source(file.path(SCRIPT_DIR, "Utilities", "Integration_RPCA.R"))

OUTPUT_DIR  <- "/path/to/your/output_dir"  # directory for integrated malignant objects
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# Define subtype-specific parameters
# ============================================================================

subtype_params <- list(
  RMS = list(
    input_path = file.path(BASE_DIR, "SeuratObj/RNA_combine_RMS.rds"),
    ctype_col = "Ctype.1_2",
    malignant_ident = "Malignant_cells",
    k.anchor = 15,
    output_path = file.path(OUTPUT_DIR, "RMS/RNA_combine_RMS_integrated_onlyTumor.rds")
  ),
  EWS = list(
    input_path = file.path(BASE_DIR, "SeuratObj/RNA_combine_EWS.rds"),  # NOTE: Update if EWS data is stored elsewhere
    ctype_col = "Ctype.1_2",
    malignant_ident = "Malignant_cells",
    k.anchor = 15,
    output_path = file.path(OUTPUT_DIR, "EWS/RNA_combine_EWS_integrated_onlyTumor.rds")
  ),
  OS = list(
    input_path = file.path(BASE_DIR, "SeuratObj/RNA_combine_OS.rds"),  # NOTE: Update if OS data is stored elsewhere
    ctype_col = "Ctype.1_2",
    malignant_ident = "Malignant cells",
    k.anchor = 15,
    output_path = file.path(OUTPUT_DIR, "OS/RNA_combine_OS_integrated_onlyTumor.rds")
  ),
  SS = list(
    input_path = file.path(BASE_DIR, "SeuratObj/RNA_combine_SS.rds"),
    ctype_col = "Ctype.1_2",
    malignant_ident = "Malignant_cells",
    k.anchor = 15,
    output_path = file.path(OUTPUT_DIR, "SS/RNA_combine_SS_integrated_onlyTumor.rds")
  )
)

# ============================================================================
# Run RPCA integration for each subtype
# ============================================================================
# Select which subtype to process (modify as needed)
SUBTYPE <- "RMS"  # Change to: "RMS", "EWS", "OS", or "SS"

params <- subtype_params[[SUBTYPE]]

# --- Step 1: Load and subset malignant cells ---
seurat.rna <- readRDS(params$input_path)

# Subset to malignant cells
Idents(seurat.rna) <- params$ctype_col
seurat.rna_sub <- subset(seurat.rna, idents = params$malignant_ident)
rm(seurat.rna); gc()

# --- Step 2: RPCA integration by sample ---
DefaultAssay(seurat.rna_sub) <- "RNA"
Idents(seurat.rna_sub) <- "sample.name"

seurat.rna_sub <- Integration_RPCA(
  seurat.rna_sub,
  split = "sample.name",
  k.anchor = params$k.anchor
)
seurat.rna_sub <- seurat.rna_sub$Integrated_obj

# --- Step 3: Scale data with covariate regression ---
seurat.rna_sub <- ScaleData(
  seurat.rna_sub,
  features = VariableFeatures(seurat.rna_sub),
  vars.to.regress = c("nCount_RNA", "percent.mt", "nFeature_RNA",
                       "S.Score", "G2M.Score", "HeatShock.Score1")
)

# --- Step 4: Dimensionality reduction ---
seurat.rna_sub <- RunPCA(seurat.rna_sub, npcs = 50, verbose = FALSE)
seurat.rna_sub <- RunUMAP(seurat.rna_sub, dims = 1:30,
                           reduction.name = "umap_int", return.model = TRUE)

# --- Step 5: Clustering at multiple resolutions ---
seurat.rna_sub <- FindNeighbors(seurat.rna_sub, dims = 1:30,
                                 reduction = "pca", graph.name = "knn30_int",
                                 force.recalc = TRUE)
seurat.rna_sub <- FindClusters(seurat.rna_sub,
                                res = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1),
                                graph.name = "knn30_int")

# --- Step 6: Diagnostic plots ---
p1 <- DimPlot(seurat.rna_sub, group.by = "sample.name", label = TRUE,
              repel = TRUE, reduction = "umap_int", label.size = 3.5, raster = FALSE)
p2 <- DimPlot(seurat.rna_sub, group.by = "knn30_int_res.0.4", label = TRUE,
              repel = TRUE, reduction = "umap_int", label.size = 3.5, raster = FALSE)

dir.create(dirname(params$output_path), recursive = TRUE, showWarnings = FALSE)
ggsave(p1, filename = file.path(dirname(params$output_path),
       paste0("umap_int_sample_Kanchor", params$k.anchor, "_onlyTumor.pdf")),
       device = "pdf", width = 8, height = 6)
ggsave(p2, filename = file.path(dirname(params$output_path),
       paste0("umap_int_clusters_res04_Kanchor", params$k.anchor, "_onlyTumor.pdf")),
       device = "pdf", width = 8, height = 6)

# --- Step 7: Save integrated object ---
saveRDS(seurat.rna_sub, file = params$output_path)
