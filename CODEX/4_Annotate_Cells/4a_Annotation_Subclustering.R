library(Seurat)
library(tidyverse)
library(patchwork)
library(readr)
library(dplyr)
library(ggrepel)
library(ggplot2)
library(RColorBrewer)
library(cowplot)
library(circlize)
library(ComplexHeatmap)

# ==============================================================================
# Configuration
# ==============================================================================
BASE_DIR    <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"
source(file.path(SCRIPT_DIR, "Utilities", "CODEX_Functions.R"))

Normalization_option  <- 1

# Derived paths
SEURAT_DIR  <- file.path(BASE_DIR, "SeuratObj")
QC_DIR      <- file.path(BASE_DIR,
                         paste0("QC_image_Normalization", Normalization_option),
                         "RMS")
RESULTS_DIR <- file.path(BASE_DIR, "Results")

# CODEX marker panel
all_features <- c(
  "CD8", "CD31", "CD45", "CD3e", "CD163", "CD4",
  "PD-1", "Ki67", "NKG2A", "CD68", "CD206", "ASMA", "IFIT1", "SPP1",
  "CD44", "NRP1", "VECadherin", "TOX", "CD79a", "Gal-3", "ISG15", "TIM3", "MDK",
  "MYOD", "LRP1", "CD83", "DES", "F13A1", "HIF1A", "LYVE1", "CD109",
  "CXCL10", "MYOG", "FOXP3"
)

# Key lineage markers used in dot/violin plots throughout
lineage_markers <- paste0("codex_", c(
  "CD45",
  "CD68", "CD163",
  "CD3e", "CD8", "CD4", "NKG2A", "FOXP3",
  "CD79a",
  "CD31", "VECadherin", "ASMA",
  "MYOG", "MYOD", "DES"
))

rms_obj_path <- file.path(SEURAT_DIR)

# ==============================================================================
# 1. Initial Annotation
# ==============================================================================

allcells.combined <- readRDS(rms_obj_path)
DefaultAssay(allcells.combined) <- "integrated"

# Downsample for visualization
downsample_Integration <- allcells.combined[,
  sample(colnames(allcells.combined), size = 500000, replace = FALSE)]

# Clustering UMAP at resolution 0.6
pdf(file.path(QC_DIR, "Clustering_plots_Integration_Downsample500000_res06.pdf"),
    width = 10, height = 8)
DimPlot(downsample_Integration, reduction = "umap", raster = FALSE,
        group.by = "integrated_snn_res.0.6", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

# Marker dot plot at resolution 0.6
res <- "integrated_snn_res.0.6"

pdf(file.path(QC_DIR, paste0("Dotplot_", res, "_Integration.pdf")),
    width = 10, height = 10)
DefaultAssay(allcells.combined) <- "CODEX"
Idents(allcells.combined) <- res
DotPlot(allcells.combined,
        features = paste0("codex_", c("CD45", "CD68", "CD163",
                                      "CD3e", "CD8", "CD4", "NKG2A", "FOXP3",
                                      "CD31", "VECadherin", "ASMA", "CD79a",
                                      "DES", "MYOG", "MYOD")),
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
dev.off()

# Violin and full-panel dot plots at resolution 0.6
all_features2 <- paste0("codex_", all_features)

pdf(file.path(QC_DIR, paste0("Violin_Integration_", res, ".pdf")),
    width = 18, height = 12)
VlnPlot(allcells.combined, group.by = res, assay = "CODEX",
        features = paste0("codex_", all_features[1:9]),
        slot = "data", pt.size = 0)
VlnPlot(allcells.combined, group.by = res, assay = "CODEX",
        features = paste0("codex_", all_features[10:17]),
        slot = "data", pt.size = 0)
VlnPlot(allcells.combined, group.by = res, assay = "CODEX",
        features = paste0("codex_", all_features[18:25]),
        slot = "data", pt.size = 0)
VlnPlot(allcells.combined, group.by = res, assay = "CODEX",
        features = paste0("codex_", all_features[26:34]),
        slot = "data", pt.size = 0)

DefaultAssay(allcells.combined) <- "CODEX"
Idents(allcells.combined) <- res
DotPlot(allcells.combined, features = all_features2[1:17],
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
DotPlot(allcells.combined, features = all_features2[18:34],
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
dev.off()

# Marker expression at resolution 0.6
pdf(file.path(QC_DIR, "RMS_RPCA_Integrated_MarkerExpression.pdf"),
    width = 18, height = 12)
DefaultAssay(allcells.combined) <- "CODEX"
Idents(allcells.combined) <- "integrated_snn_res.0.6"
DotPlot(allcells.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.3, col.max = 1.3, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(allcells.combined, group.by = "integrated_snn_res.0.6", assay = "CODEX",
        features = lineage_markers, layer = "data", pt.size = 0)
dev.off()

# --- Assign initial cell type annotations (Round 1) ---
# Mapping: cluster IDs at res 0.6 --> broad cell types
meta <- allcells.combined@meta.data
meta$New_Annotation <- as.character(meta$integrated_snn_res.0.6)

meta[meta$integrated_snn_res.0.6 %in%
       c("0","1","10","23","11","13","15","16",
         "2","20","21","22","23","27","28","3","7","9"),]$New_Annotation <- "Malignant_cells"
meta[meta$integrated_snn_res.0.6 %in% c("24","26","6"),]$New_Annotation <- "TAMs"
meta[meta$integrated_snn_res.0.6 %in% c("14"),]$New_Annotation <- "Endothelial_cells"
meta[meta$integrated_snn_res.0.6 %in% c("18","8"),]$New_Annotation <- "ASMAhigh"
meta[meta$integrated_snn_res.0.6 %in% c("12","17"),]$New_Annotation <- "T_cells"
meta[meta$integrated_snn_res.0.6 %in% c("25"),]$New_Annotation <- "B_cells"
meta[meta$integrated_snn_res.0.6 %in% c("19","4","5"),]$New_Annotation <- "Unknown"

allcells.combined <- AddMetaData(allcells.combined, meta)
saveRDS(allcells.combined, rms_obj_path)

# ==============================================================================
# 2. Subcluster Ambiguous Populations
# ==============================================================================

allcells.combined <- readRDS(rms_obj_path)
DefaultAssay(allcells.combined) <- "integrated"

other.combined <- subset(allcells.combined,
                         subset = New_Annotation %in% c("Unknown", "ASMAhigh"))
DefaultAssay(other.combined) <- "integrated"
other.combined <- ScaleData(other.combined)
other.combined <- RunPCA(other.combined, features = all_features,
                         approx = FALSE, reduction.name = "pca_new")
other.combined <- RunUMAP(other.combined, reduction = "pca_new", dims = 1:20,
                          reduction.name = "umap_new")
other.combined <- FindNeighbors(other.combined, reduction = "pca_new", dims = 1:20)
other.combined <- FindClusters(other.combined, algorithm = 2,
                               resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1))

# Visualize ambiguous subclusters
pdf(file.path(QC_DIR, "Clustering_plots_Integration_AmbiguousClusters_1.pdf"),
    width = 10, height = 8)
DimPlot(other.combined, reduction = "umap_new", raster = FALSE,
        group.by = "New_Annotation", label = TRUE,
        label.box = TRUE) + coord_fixed()
DimPlot(other.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.3", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR,
              "Clustering_plots_Integration_AmbiguousClusters_1_Dot_Vln.pdf"),
    width = 18, height = 12)
DefaultAssay(other.combined) <- "CODEX"
Idents(other.combined) <- "integrated_snn_res.0.3"
DotPlot(other.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(other.combined, group.by = "integrated_snn_res.0.3", assay = "CODEX",
        features = lineage_markers, layer = "data", pt.size = 0)
dev.off()

allcells.combined$New_Annotation_2 <- as.character(allcells.combined$New_Annotation)

Ambiguous_ids <- colnames(subset(other.combined,
  subset = integrated_snn_res.0.3 == 0 | integrated_snn_res.0.3 == 1 |
           integrated_snn_res.0.3 == 2 | integrated_snn_res.0.3 == 4 |
           integrated_snn_res.0.3 == 5 | integrated_snn_res.0.3 == 7 |
           integrated_snn_res.0.3 == 8))
SMCs_ids <- colnames(subset(other.combined,
  subset = integrated_snn_res.0.3 == 3 | integrated_snn_res.0.3 == 6))

allcells.combined$New_Annotation_2 <- as.character(allcells.combined$New_Annotation)
allcells.combined$New_Annotation_2[Ambiguous_ids] <- "Unknown"
allcells.combined$New_Annotation_2[SMCs_ids]      <- "SMCs"

pdf(file.path(QC_DIR, "Integration_Updated_1.pdf"), width = 10, height = 8)
DimPlot(allcells.combined, reduction = "umap", raster = FALSE,
        group.by = "New_Annotation_2", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

saveRDS(allcells.combined, rms_obj_path)

# ==============================================================================
# 3. Subcluster Each Cell Type to Correct Spill-Over
# ==============================================================================

allcells.combined <- readRDS(rms_obj_path)

# --- 3a. TAMs subclustering ---
TAMs.combined <- subset(allcells.combined, subset = New_Annotation_2 == "TAMs")
DefaultAssay(TAMs.combined) <- "integrated"
TAMs.combined <- ScaleData(TAMs.combined)
TAMs.combined <- RunPCA(TAMs.combined, features = all_features,
                        approx = FALSE, reduction.name = "pca_new")
TAMs.combined <- RunUMAP(TAMs.combined, reduction = "pca_new", dims = 1:20,
                         reduction.name = "umap_new")
TAMs.combined <- FindNeighbors(TAMs.combined, reduction = "pca_new", dims = 1:20)
TAMs.combined <- FindClusters(TAMs.combined, algorithm = 2,
                              resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_TAMs_2.pdf"),
    width = 10, height = 8)
DimPlot(TAMs.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.4", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR, "Clustering_plots_Integration_TAMs_Dot_Vln_2.pdf"),
    width = 18, height = 12)
DefaultAssay(TAMs.combined) <- "CODEX"
Idents(TAMs.combined) <- "integrated_snn_res.0.4"
DotPlot(TAMs.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(TAMs.combined, group.by = "integrated_snn_res.0.4", assay = "CODEX",
        features = lineage_markers, layer = "data", pt.size = 0)
dev.off()

Malignant_TAMs_ids <- colnames(subset(TAMs.combined,
  subset = integrated_snn_res.0.4 == 0 | integrated_snn_res.0.4 == 1))
allcells.combined$New_Annotation_2[Malignant_TAMs_ids] <- "Malignant_TAMs"

SMCs_TAMs_ids <- colnames(subset(TAMs.combined,
  subset = integrated_snn_res.0.4 == 8))
allcells.combined$New_Annotation_2[SMCs_TAMs_ids] <- "SMCs_TAMs"

Undetermined_ids <- colnames(subset(TAMs.combined,
  subset = integrated_snn_res.0.4 == 12))
allcells.combined$New_Annotation_2[Undetermined_ids] <- "Undetermined"

# --- 3b. Endothelial cells subclustering ---
Endothelial.combined <- subset(allcells.combined,
                               subset = New_Annotation_2 == "Endothelial_cells")
DefaultAssay(Endothelial.combined) <- "integrated"
Endothelial.combined <- ScaleData(Endothelial.combined)
Endothelial.combined <- RunPCA(Endothelial.combined, features = all_features,
                               approx = FALSE, reduction.name = "pca_new")
Endothelial.combined <- RunUMAP(Endothelial.combined, reduction = "pca_new",
                                dims = 1:20, reduction.name = "umap_new")
Endothelial.combined <- FindNeighbors(Endothelial.combined,
                                      reduction = "pca_new", dims = 1:20)
Endothelial.combined <- FindClusters(Endothelial.combined, algorithm = 2,
                                     resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_Endo_1.pdf"),
    width = 10, height = 8)
DimPlot(Endothelial.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.5", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR, "Clustering_plots_Integration_Endo_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(Endothelial.combined) <- "CODEX"
Idents(Endothelial.combined) <- "integrated_snn_res.0.5"
DotPlot(Endothelial.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(Endothelial.combined, group.by = "integrated_snn_res.0.5",
        assay = "CODEX", features = lineage_markers,
        layer = "data", pt.size = 0)
dev.off()

Endothelial_TAMs_ids <- colnames(subset(Endothelial.combined,
  subset = integrated_snn_res.0.5 == 11))
allcells.combined$New_Annotation_2[Endothelial_TAMs_ids] <- "Endothelial_TAMs"

Endothelial_T_ids <- colnames(subset(Endothelial.combined,
  subset = integrated_snn_res.0.5 == 10))
allcells.combined$New_Annotation_2[Endothelial_T_ids] <- "Endothelial_T"

Endothelial_Malignant_ids <- colnames(subset(Endothelial.combined,
  subset = integrated_snn_res.0.5 == 6 | integrated_snn_res.0.5 == 8 |
           integrated_snn_res.0.4 == 9))
allcells.combined$New_Annotation_2[Endothelial_Malignant_ids] <- "Endothelial_Malignant"

saveRDS(allcells.combined, rms_obj_path)

# --- 3c. T cells subclustering ---
T_cells.combined <- subset(allcells.combined,
                           subset = New_Annotation_2 == "T_cells")
DefaultAssay(T_cells.combined) <- "integrated"
T_cells.combined <- ScaleData(T_cells.combined)
T_cells.combined <- RunPCA(T_cells.combined, features = all_features,
                           approx = FALSE, reduction.name = "pca_new")
T_cells.combined <- RunUMAP(T_cells.combined, reduction = "pca_new",
                            dims = 1:20, reduction.name = "umap_new")
T_cells.combined <- FindNeighbors(T_cells.combined, reduction = "pca_new",
                                  dims = 1:20)
T_cells.combined <- FindClusters(T_cells.combined, algorithm = 2,
                                 resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_T_1.pdf"),
    width = 10, height = 8)
DimPlot(T_cells.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.3", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR, "Clustering_plots_Integration_T_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(T_cells.combined) <- "CODEX"
Idents(T_cells.combined) <- "integrated_snn_res.0.3"
DotPlot(T_cells.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(T_cells.combined, group.by = "integrated_snn_res.0.3", assay = "CODEX",
        features = lineage_markers, layer = "data", pt.size = 0)
dev.off()

Bcells_ids <- colnames(subset(T_cells.combined,
  subset = integrated_snn_res.0.3 == 9))
allcells.combined$New_Annotation_2[Bcells_ids] <- "B_cells"

Malignant_ids <- colnames(subset(T_cells.combined,
  subset = integrated_snn_res.0.3 == 0 | integrated_snn_res.0.3 == 1 |
           integrated_snn_res.0.3 == 2 | integrated_snn_res.0.3 == 3 |
           integrated_snn_res.0.3 == 6))
allcells.combined$New_Annotation_2[Malignant_ids] <- "Malignant_cells"

T_Malignant_ids <- colnames(subset(T_cells.combined,
  subset = integrated_snn_res.0.3 == 7))
allcells.combined$New_Annotation_2[T_Malignant_ids] <- "T_Malignant"

CD8T_ids <- colnames(subset(T_cells.combined,
  subset = integrated_snn_res.0.3 == 5))
allcells.combined$New_Annotation_2[CD8T_ids] <- "CD8T"

CD4T_ids <- colnames(subset(T_cells.combined,
  subset = integrated_snn_res.0.3 == 4))
allcells.combined$New_Annotation_2[CD4T_ids] <- "CD4T"

NK_ids <- colnames(subset(T_cells.combined,
  subset = integrated_snn_res.0.3 == 8))
allcells.combined$New_Annotation_2[NK_ids] <- "NK"

Undetermined_ids <- colnames(subset(T_cells.combined,
  subset = integrated_snn_res.0.3 == 10))
allcells.combined$New_Annotation_2[Undetermined_ids] <- "Undetermined"

# --- 3d. B cells subclustering ---
B_cells.combined <- subset(allcells.combined,
                           subset = New_Annotation_2 == "B_cells")
DefaultAssay(B_cells.combined) <- "integrated"
B_cells.combined <- ScaleData(B_cells.combined)
B_cells.combined <- RunPCA(B_cells.combined, features = all_features,
                           approx = FALSE, reduction.name = "pca_new")
B_cells.combined <- RunUMAP(B_cells.combined, reduction = "pca_new",
                            dims = 1:20, reduction.name = "umap_new")
B_cells.combined <- FindNeighbors(B_cells.combined, reduction = "pca_new",
                                  dims = 1:20)
B_cells.combined <- FindClusters(B_cells.combined, algorithm = 2,
                                 resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_B_1.pdf"),
    width = 10, height = 8)
DimPlot(B_cells.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.3", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR, "Clustering_plots_Integration_B_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(B_cells.combined) <- "CODEX"
Idents(B_cells.combined) <- "integrated_snn_res.0.3"
DotPlot(B_cells.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(B_cells.combined, group.by = "integrated_snn_res.0.3", assay = "CODEX",
        features = lineage_markers, layer = "data", pt.size = 0)
dev.off()

saveRDS(allcells.combined, rms_obj_path)

# --- 3e. Malignant cells subclustering ---
Malignant_cells.combined <- subset(allcells.combined,
                                   subset = New_Annotation_2 == "Malignant_cells")
DefaultAssay(Malignant_cells.combined) <- "integrated"
Malignant_cells.combined <- ScaleData(Malignant_cells.combined)
Malignant_cells.combined <- RunPCA(Malignant_cells.combined,
                                   features = all_features,
                                   approx = FALSE, reduction.name = "pca_new")
Malignant_cells.combined <- RunUMAP(Malignant_cells.combined,
                                    reduction = "pca_new", dims = 1:20,
                                    reduction.name = "umap_new")
Malignant_cells.combined <- FindNeighbors(Malignant_cells.combined,
                                          reduction = "pca_new", dims = 1:20)
Malignant_cells.combined <- FindClusters(Malignant_cells.combined, algorithm = 2,
                                         resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_Malignant_1.pdf"),
    width = 10, height = 8)
DimPlot(Malignant_cells.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.3", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR, "Clustering_plots_Integration_Malignant_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(Malignant_cells.combined) <- "CODEX"
Idents(Malignant_cells.combined) <- "integrated_snn_res.0.3"
DotPlot(Malignant_cells.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(Malignant_cells.combined, group.by = "integrated_snn_res.0.3",
        assay = "CODEX", features = lineage_markers,
        layer = "data", pt.size = 0)
dev.off()

Undetermined_ids <- colnames(subset(Malignant_cells.combined,
  subset = integrated_snn_res.0.3 == 11 | integrated_snn_res.0.3 == 4 |
           integrated_snn_res.0.3 == 13 | integrated_snn_res.0.3 == 14 |
           integrated_snn_res.0.3 == 12))
allcells.combined$New_Annotation_2[Undetermined_ids] <- "Undetermined"

saveRDS(allcells.combined, rms_obj_path)

# ==============================================================================
# 4. Round 3 -- Subcluster Mixed/Spill-Over Populations
# ==============================================================================

allcells.combined <- readRDS(rms_obj_path)
allcells.combined$New_Annotation_3 <- allcells.combined$New_Annotation_2

# --- 4a. Endothelial_TAMs subclustering ---
Endothelial_TAMs.combined <- subset(allcells.combined,
  subset = New_Annotation_2 == "Endothelial_TAMs")
DefaultAssay(Endothelial_TAMs.combined) <- "integrated"
Endothelial_TAMs.combined <- ScaleData(Endothelial_TAMs.combined)
Endothelial_TAMs.combined <- RunPCA(Endothelial_TAMs.combined,
  features = all_features, approx = FALSE, reduction.name = "pca_new")
Endothelial_TAMs.combined <- RunUMAP(Endothelial_TAMs.combined,
  reduction = "pca_new", dims = 1:20, reduction.name = "umap_new")
Endothelial_TAMs.combined <- FindNeighbors(Endothelial_TAMs.combined,
  reduction = "pca_new", dims = 1:20)
Endothelial_TAMs.combined <- FindClusters(Endothelial_TAMs.combined,
  algorithm = 2, resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_Endothelial_TAMs_1.pdf"),
    width = 10, height = 8)
DimPlot(Endothelial_TAMs.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.4", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR,
              "Clustering_plots_Integration_Endothelial_TAMs_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(Endothelial_TAMs.combined) <- "CODEX"
Idents(Endothelial_TAMs.combined) <- "integrated_snn_res.0.4"
DotPlot(Endothelial_TAMs.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(Endothelial_TAMs.combined, group.by = "integrated_snn_res.0.4",
        assay = "CODEX", features = lineage_markers,
        layer = "data", pt.size = 0)
dev.off()

Endothelial_ids <- colnames(subset(Endothelial_TAMs.combined,
  subset = integrated_snn_res.0.8 == 2 | integrated_snn_res.0.8 == 6 |
           integrated_snn_res.0.8 == 7))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "Endothelial_cells"

Endothelial_ids <- colnames(subset(Endothelial_TAMs.combined,
  subset = integrated_snn_res.0.8 == 0 | integrated_snn_res.0.8 == 1 |
           integrated_snn_res.0.8 == 3 | integrated_snn_res.0.8 == 4 |
           integrated_snn_res.0.8 == 5))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "Endothelial_TAMs"

# --- 4b. Endothelial_T cells subclustering ---
Endothelial_Tcells.combined <- subset(allcells.combined,
  subset = New_Annotation_3 == "Endothelial_T")
DefaultAssay(Endothelial_Tcells.combined) <- "integrated"
Endothelial_Tcells.combined <- ScaleData(Endothelial_Tcells.combined)
Endothelial_Tcells.combined <- RunPCA(Endothelial_Tcells.combined,
  features = all_features, approx = FALSE, reduction.name = "pca_new")
Endothelial_Tcells.combined <- RunUMAP(Endothelial_Tcells.combined,
  reduction = "pca_new", dims = 1:20, reduction.name = "umap_new")
Endothelial_Tcells.combined <- FindNeighbors(Endothelial_Tcells.combined,
  reduction = "pca_new", dims = 1:20)
Endothelial_Tcells.combined <- FindClusters(Endothelial_Tcells.combined,
  algorithm = 2, resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_Endothelial_T_1.pdf"),
    width = 10, height = 8)
DimPlot(Endothelial_Tcells.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.3", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR,
              "Clustering_plots_Integration_Endothelial_T_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(Endothelial_Tcells.combined) <- "CODEX"
Idents(Endothelial_Tcells.combined) <- "integrated_snn_res.0.3"
DotPlot(Endothelial_Tcells.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(Endothelial_Tcells.combined, group.by = "integrated_snn_res.0.3",
        assay = "CODEX", features = lineage_markers,
        layer = "data", pt.size = 0)
dev.off()

Endothelial_ids <- colnames(subset(Endothelial_Tcells.combined,
  subset = integrated_snn_res.0.3 == 0 | integrated_snn_res.0.3 == 2))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "Endothelial_TAMs"

Endothelial_ids <- colnames(subset(Endothelial_Tcells.combined,
  subset = integrated_snn_res.0.3 == 3))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "Endothelial_cells"

Endothelial_ids <- colnames(subset(Endothelial_Tcells.combined,
  subset = integrated_snn_res.0.3 == 1))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "Endothelial_T"

# --- 4c. SMCs_TAMs subclustering ---
SMCs_TAMs.combined <- subset(allcells.combined,
  subset = New_Annotation_3 == "SMCs_TAMs")
DefaultAssay(SMCs_TAMs.combined) <- "integrated"
SMCs_TAMs.combined <- ScaleData(SMCs_TAMs.combined)
SMCs_TAMs.combined <- RunPCA(SMCs_TAMs.combined, features = all_features,
  approx = FALSE, reduction.name = "pca_new")
SMCs_TAMs.combined <- RunUMAP(SMCs_TAMs.combined, reduction = "pca_new",
  dims = 1:20, reduction.name = "umap_new")
SMCs_TAMs.combined <- FindNeighbors(SMCs_TAMs.combined, reduction = "pca_new",
  dims = 1:20)
SMCs_TAMs.combined <- FindClusters(SMCs_TAMs.combined, algorithm = 2,
  resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_SMCs_TAMs_1.pdf"),
    width = 10, height = 8)
DimPlot(SMCs_TAMs.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.6", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR,
              "Clustering_plots_Integration_SMCs_TAMs_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(SMCs_TAMs.combined) <- "CODEX"
Idents(SMCs_TAMs.combined) <- "integrated_snn_res.0.6"
DotPlot(SMCs_TAMs.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(SMCs_TAMs.combined, group.by = "integrated_snn_res.0.6",
        assay = "CODEX", features = lineage_markers,
        layer = "data", pt.size = 0)
dev.off()

Endothelial_ids <- colnames(subset(SMCs_TAMs.combined,
  subset = integrated_snn_res.0.6 == 6))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "SMCs_TAMs"

# --- 4d. Malignant_TAMs subclustering ---
Malignant_TAMs.combined <- subset(allcells.combined,
  subset = New_Annotation_3 == "Malignant_TAMs")
DefaultAssay(Malignant_TAMs.combined) <- "integrated"
Malignant_TAMs.combined <- ScaleData(Malignant_TAMs.combined)
Malignant_TAMs.combined <- RunPCA(Malignant_TAMs.combined,
  features = all_features, approx = FALSE, reduction.name = "pca_new")
Malignant_TAMs.combined <- RunUMAP(Malignant_TAMs.combined,
  reduction = "pca_new", dims = 1:20, reduction.name = "umap_new")
Malignant_TAMs.combined <- FindNeighbors(Malignant_TAMs.combined,
  reduction = "pca_new", dims = 1:20)
Malignant_TAMs.combined <- FindClusters(Malignant_TAMs.combined, algorithm = 2,
  resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_Malignant_TAMs_1.pdf"),
    width = 10, height = 8)
DimPlot(Malignant_TAMs.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.6", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR,
              "Clustering_plots_Integration_Malignant_TAMs_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(Malignant_TAMs.combined) <- "CODEX"
Idents(Malignant_TAMs.combined) <- "integrated_snn_res.0.6"
DotPlot(Malignant_TAMs.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(Malignant_TAMs.combined, group.by = "integrated_snn_res.0.6",
        assay = "CODEX", features = lineage_markers,
        layer = "data", pt.size = 0)
dev.off()

Endothelial_ids <- colnames(subset(Malignant_TAMs.combined,
  subset = integrated_snn_res.0.6 == 1 | integrated_snn_res.0.6 == 6 |
           integrated_snn_res.0.6 == 7))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "Malignant_cells"

# --- 4e. T_Malignant subclustering ---
T_Malignant.combined <- subset(allcells.combined,
  subset = New_Annotation_3 == "T_Malignant")
DefaultAssay(T_Malignant.combined) <- "integrated"
T_Malignant.combined <- ScaleData(T_Malignant.combined)
T_Malignant.combined <- RunPCA(T_Malignant.combined, features = all_features,
  approx = FALSE, reduction.name = "pca_new")
T_Malignant.combined <- RunUMAP(T_Malignant.combined, reduction = "pca_new",
  dims = 1:20, reduction.name = "umap_new")
T_Malignant.combined <- FindNeighbors(T_Malignant.combined,
  reduction = "pca_new", dims = 1:20)
T_Malignant.combined <- FindClusters(T_Malignant.combined, algorithm = 2,
  resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_T_Malignant_1.pdf"),
    width = 10, height = 8)
DimPlot(T_Malignant.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.4", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR,
              "Clustering_plots_Integration_T_Malignant_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(T_Malignant.combined) <- "CODEX"
Idents(T_Malignant.combined) <- "integrated_snn_res.0.4"
DotPlot(T_Malignant.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(T_Malignant.combined, group.by = "integrated_snn_res.0.4",
        assay = "CODEX", features = lineage_markers,
        layer = "data", pt.size = 0)
dev.off()

saveRDS(allcells.combined, rms_obj_path)

# --- 4f. Endothelial_Malignant subclustering ---
Endothelial_Malignant.combined <- subset(allcells.combined,
  subset = New_Annotation_3 == "Endothelial_Malignant")
DefaultAssay(Endothelial_Malignant.combined) <- "integrated"
Endothelial_Malignant.combined <- ScaleData(Endothelial_Malignant.combined)
Endothelial_Malignant.combined <- RunPCA(Endothelial_Malignant.combined,
  features = all_features, approx = FALSE, reduction.name = "pca_new")
Endothelial_Malignant.combined <- RunUMAP(Endothelial_Malignant.combined,
  reduction = "pca_new", dims = 1:20, reduction.name = "umap_new")
Endothelial_Malignant.combined <- FindNeighbors(Endothelial_Malignant.combined,
  reduction = "pca_new", dims = 1:20)
Endothelial_Malignant.combined <- FindClusters(Endothelial_Malignant.combined,
  algorithm = 2, resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR,
              "Clustering_plots_Integration_Endothelial_Malignant_1.pdf"),
    width = 10, height = 8)
DimPlot(Endothelial_Malignant.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.4", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR,
              "Clustering_plots_Integration_Endothelial_Malignant_Dot_Vln_1.pdf"),
    width = 18, height = 12)
DefaultAssay(Endothelial_Malignant.combined) <- "CODEX"
Idents(Endothelial_Malignant.combined) <- "integrated_snn_res.0.4"
DotPlot(Endothelial_Malignant.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(Endothelial_Malignant.combined, group.by = "integrated_snn_res.0.4",
        assay = "CODEX", features = lineage_markers,
        layer = "data", pt.size = 0)
dev.off()

Endothelial_ids <- colnames(subset(Endothelial_Malignant.combined,
  subset = integrated_snn_res.0.4 == 6))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "Endothelial_cells"

# Relabel remaining Unknown as Undetermined
Unknown_ids <- colnames(subset(allcells.combined,
  subset = New_Annotation_3 == "Unknown"))
allcells.combined$New_Annotation_3[Unknown_ids] <- "Undetermined"

# --- 4g. Undetermined subclustering ---
Undetermined.combined <- subset(allcells.combined,
  subset = New_Annotation_3 == "Undetermined")
DefaultAssay(Undetermined.combined) <- "integrated"
Undetermined.combined <- ScaleData(Undetermined.combined)
Undetermined.combined <- RunPCA(Undetermined.combined, features = all_features,
  approx = FALSE, reduction.name = "pca_new")
Undetermined.combined <- RunUMAP(Undetermined.combined, reduction = "pca_new",
  dims = 1:20, reduction.name = "umap_new")
Undetermined.combined <- FindNeighbors(Undetermined.combined,
  reduction = "pca_new", dims = 1:20)
Undetermined.combined <- FindClusters(Undetermined.combined, algorithm = 2,
  resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))

pdf(file.path(QC_DIR, "Clustering_plots_Integration_Undetermined_Final.pdf"),
    width = 10, height = 8)
DimPlot(Undetermined.combined, reduction = "umap_new", raster = FALSE,
        group.by = "integrated_snn_res.0.5", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

pdf(file.path(QC_DIR,
              "Clustering_plots_Integration_Undetermined_Dot_Vln_Final.pdf"),
    width = 18, height = 12)
DefaultAssay(Undetermined.combined) <- "CODEX"
Idents(Undetermined.combined) <- "integrated_snn_res.0.5"
DotPlot(Undetermined.combined, features = lineage_markers,
        scale = TRUE, col.min = -1.5, col.max = 1.5, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
VlnPlot(Undetermined.combined, group.by = "integrated_snn_res.0.5",
        assay = "CODEX", features = lineage_markers,
        layer = "data", pt.size = 0)
dev.off()

Endothelial_ids <- colnames(subset(Undetermined.combined,
  subset = integrated_snn_res.0.5 == 17))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "TAMs"

Endothelial_ids <- colnames(subset(Undetermined.combined,
  subset = integrated_snn_res.0.5 == 4 | integrated_snn_res.0.5 == 16))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "SMCs"

Endothelial_ids <- colnames(subset(Undetermined.combined,
  subset = integrated_snn_res.0.5 == 19 | integrated_snn_res.0.5 == 15 |
           integrated_snn_res.0.5 == 5  | integrated_snn_res.0.5 == 3  |
           integrated_snn_res.0.5 == 11 | integrated_snn_res.0.5 == 8  |
           integrated_snn_res.0.5 == 9  | integrated_snn_res.0.5 == 10))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "Malignant_cells"

Endothelial_ids <- colnames(subset(Undetermined.combined,
  subset = integrated_snn_res.0.5 == 18))
allcells.combined$New_Annotation_3[Endothelial_ids] <- "CD8T"

saveRDS(allcells.combined, rms_obj_path)

# ==============================================================================
# 5. Save object
# ==============================================================================
# Rename SMCs to Fibroblast for consistency
CD163_ids <- colnames(subset(allcells.combined,
                             subset = New_Annotation_3 == "SMCs"))
allcells.combined$New_Annotation_3[CD163_ids] <- "SMC/Fibroblast"

# Filter to confident cell types only
Idents(allcells.combined) <- "New_Annotation_3"
allcells.combined_sub <- subset(allcells.combined,
  idents = c("B_cells", "CD4T", "CD8T", "Endothelial_cells",
             "Malignant_cells", "NK", "SMC/Fibroblast", "TAMs", "Treg"))

rms_sub_path <- file.path(SEURAT_DIR,
                          paste0("RMS_RPCA_Integrated_SUB.rds"))

downsample_Integration <- allcells.combined_sub[,
  sample(colnames(allcells.combined_sub), size = 800000, replace = FALSE)]
pp1 <- DimPlot(downsample_Integration, reduction = "umap", raster = TRUE,
               group.by = "New_Annotation_3", label = TRUE, repel = TRUE) +
  coord_fixed()
ggsave(pp1,
       filename = file.path(BASE_DIR,
         paste0("RMS_Reintegration_RPCA_Annotation3_Rasterized.pdf")),
       device = "pdf", width = 9, height = 7)

saveRDS(allcells.combined, rms_obj_path)
saveRDS(allcells.combined_sub, rms_sub_path)


# ==============================================================================
# 6. CODEX Expression Heatmap
# ==============================================================================

allcells.combined_sub <- readRDS(rms_sub_path)

avg <- AverageExpression(object = allcells.combined_sub,
                         group.by = "New_Annotation_3",
                         slot = "data",
                         features = rownames(allcells.combined_sub))

col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "white", "red"))

cell_order_2 <- c("TAMs", "CD8T", "NK", "CD4T", "Treg", "B_cells",
                  "Endothelial_cells", "Fibroblast", "Malignant_cells")
cal2_cols <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#A65628",
               "#FF7F00", "#FFFF33", "#F781BF", "#B3B3B3")
names(cal2_cols) <- cell_order_2

cell_counts <- as.numeric(table(factor(allcells.combined_sub$New_Annotation_3,
                                       levels = cell_order_2)))
anno_df <- data.frame(cell_order)
ha <- HeatmapAnnotation(annotation_label = "Cell Type", df = anno_df,
                        border = TRUE, which = "col",
                        col = list(cell_order = cal2_cols))
avg <- as.data.frame(avg$CODEX)

Marker_order <- c("CD45",
                   "CD68", "CD163", "F13A1",
                   "CD3e", "CD8", "CD4",
                   "CD79a",
                   "CD31", "VECadherin", "ASMA",
                   "DES")

pdf(file.path(BASE_DIR,
     paste0("RMS_RPCA_Integrated_HeatMAP.pdf")),
    width = 5, height = 5)
Heatmap(t(scale(t(avg[Marker_order, cell_order]))),
        name = "mat", rect_gp = gpar(col = "black", lwd = 0),
        col = col_fun, column_order = cell_order,
        row_order = Marker_order,
        column_title = "CODEX Average Scaled Cell Type Marker Expression",
        show_row_names = TRUE,
        row_names_gp = grid::gpar(fontsize = 8),
        top_annotation = ha)
dev.off()

# ==============================================================================
# 7. Cell Type Frequency Barplots
# ==============================================================================

Meta <- allcells.combined_sub@meta.data

Meta$New_Annotation_3 <- factor(Meta$New_Annotation_3,
  levels = c("TAMs", "CD8T", "NK", "CD4T", "Treg", "B_cells",
             "Endothelial_cells", "Fibroblast", "Malignant_cells"))

cell_counts_coarse <- as.data.frame(table(Meta$New_Annotation_3,
                                          Meta$Sample))

col_coarse <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#A65628",
                "#FF7F00", "#FFFF33", "#F781BF", "#B3B3B3")
names(col_coarse) <- c("TAMs", "CD8T", "NK", "CD4T", "Treg",
                        "B_cells", "Endothelial_cells", "Fibroblast",
                        "Malignant_cells")

pp1 <- ggplot(data = cell_counts_coarse,
              aes(x = Var2, y = Freq, fill = Var1)) +
  geom_bar(position = "fill", stat = "identity") +
  theme_bw() +
  labs(x = "Sample", y = "Cell Type") +
  scale_fill_manual(values = col_coarse) +
  theme(axis.text = element_text(size = 12)) +
  ggtitle("CODEX Cell Type Frequencies Per Sample") +
  RotatedAxis()
ggsave(pp1,
       filename = file.path(BASE_DIR,
         paste0("RMS_RPCA_Integrated_StackedBar.pdf")),
       device = "pdf", width = 5, height = 7)
