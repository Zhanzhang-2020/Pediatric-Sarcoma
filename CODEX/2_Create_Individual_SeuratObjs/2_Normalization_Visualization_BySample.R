library(Seurat)
library(tidyverse)
library(patchwork)
library(readr)
library(dplyr)
library(ggrepel)
library(ggplot2)
library(RColorBrewer)

# -- Configuration (edit these paths for your environment) ---------------------
BASE_DIR   <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"

source(file.path(SCRIPT_DIR, "Utilities", "CODEX_Functions.R"))

# -- Parameters ----------------------------------------------------------------
SAMPLE_LIST          <- c("AR2M1", "AR10", "AR12", "AR1D")
NORMALIZATION_OPTION <- 1

# -- Derived paths -------------------------------------------------------------
INPUT_DIR  <- file.path(BASE_DIR, "SeuratObj")
OUTPUT_DIR <- file.path(BASE_DIR, "SeuratObj_Processed")
QC_BASE    <- file.path(BASE_DIR, "QC_image")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -- CODEX marker panel --------------------------------------------------------
ALL_FEATURES <- c("CD8", "CD31", "CD45", "CD3e", "CD163", "CD4",
                   "PD-1", "Ki67", "NKG2A", "CD68", "CD206", "ASMA",
                   "IFIT1", "SPP1", "CD44", "NRP1", "VECadherin", "TOX",
                   "CD79a", "Gal-3", "ISG15", "TIM3", "MDK", "MYOD",
                   "LRP1", "CD83", "DES", "F13A1", "HIF1A", "LYVE1",
                   "CD109", "CXCL10", "MYOG", "FOXP3")

# ==============================================================================
# 1. Main Processing Loop
# ==============================================================================

for (Sample in SAMPLE_LIST) {


  # Load Seurat object
  codex_H10 <- readRDS(file.path(INPUT_DIR,
                        paste0(Sample, "_SeuratObj.rds")))

  # -- Normalization and Dimensionality Reduction ------------------------------
  codex_H10 <- NormalizeData(object = codex_H10,
                              normalization.method = "CLR",
                              margin = NORMALIZATION_OPTION)
  codex_H10 <- ScaleData(codex_H10, verbose = FALSE)
  codex_H10 <- RunPCA(codex_H10, approx = FALSE, features = ALL_FEATURES)

  # -- Create output directories -----------------------------------------------
  qc_dir <- file.path(QC_BASE, Sample)
  dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

  # -- QC Plots: Counts and Features -------------------------------------------
  pdf(file.path(qc_dir, "check_CODEX_Count_Features.pdf"))
  VlnPlot(codex_H10, features = c("nCount_CODEX", "nFeature_CODEX"), pt.size = 0)
  dev.off()

  # -- QC Plots: Marker Distribution Histograms --------------------------------
  downsample <- subset(codex_H10, downsample = 20000)
  data <- data.frame(t(downsample@assays$CODEX@layers$data))
  data <- data %>% gather(key = "text", value = "value")

  pdf(file.path(qc_dir, "check_dist_of_CODEX_featuresDownsample_20k.pdf"),
      width = 12, height = 15)
  graph <- data %>%
    ggplot(aes(x = value, color = text, fill = text)) +
    geom_histogram(binwidth = 0.05) +
    theme(legend.position = "none",
          panel.spacing = unit(0.1, "lines"),
          strip.text.x = element_text(size = 8)) +
    xlab("") + ylab("frequency") +
    facet_wrap(~text, scales = "free")
  print(graph)
  dev.off()

  # -- QC Plots: PCA Elbow Plot ------------------------------------------------
  pdf(file.path(qc_dir, "check_CODEX_PCA.pdf"))
  ElbowPlot(codex_H10, ndims = 50, reduction = "pca")
  dev.off()

  # -- UMAP, Neighbor Finding, and Clustering ----------------------------------
  codex_H10 <- RunUMAP(codex_H10, dims = 1:20,
                        reduction.name = "UMAP_dim20",
                        reduction.key = "UMAP_dim20_",
                        return.model = TRUE)
  codex_H10 <- FindNeighbors(codex_H10, reduction = "pca", dims = 1:20)
  codex_H10 <- FindClusters(codex_H10, algorithm = 2,
                             resolution = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1))

  # Save processed Seurat object
  saveRDS(codex_H10, file.path(OUTPUT_DIR,
          paste0(Sample, "_CODEX_Mesmer_Processed.rds")))

  # -- Clustering Plots (UMAP at Multiple Resolutions) -------------------------
  pdf(file.path(qc_dir, "Clustering_plots.pdf"), width = 10, height = 8)
  for (res_col in c("orig.ident",
                     paste0("CODEX_snn_res.", c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1)))) {
    show_labels <- res_col != "orig.ident"
    print(DimPlot(codex_H10, reduction = "UMAP_dim20", raster = FALSE,
                  group.by = res_col, label = show_labels,
                  label.box = show_labels) + coord_fixed())
  }
  dev.off()

  # -- Visualization Plots at Multiple Resolutions -----------------------------
  Res <- paste0("CODEX_snn_res.", c(0.2, 0.3, 0.4, 0.5, 0.6))

  for (res in Res) {
    # Dot plot with key lineage markers
    pdf(file.path(qc_dir, paste0("Dotplot_", res, ".pdf")),
        width = 10, height = 10)
    DefaultAssay(codex_H10) <- "CODEX"
    Idents(codex_H10) <- res
    print(DotPlot(codex_H10,
            features = paste0("codex_", c("CD45", "CD68", "CD3e", "CD8", "CD4",
                                          "NKG2A", "CD31", "VECadherin", "ASMA",
                                          "CD79a", "DES", "MYOG", "MYOD")),
            scale = TRUE, col.min = -2, col.max = 2, scale.by = "radius") +
      RotatedAxis() +
      scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu"))))
    dev.off()

    # Violin and ridge plots for all features
    pdf(file.path(qc_dir, paste0("Violin_and_Ridge_", res, ".pdf")),
        width = 18, height = 12)
    for (feat_range in list(1:9, 10:18, 19:28, 29:length(ALL_FEATURES))) {
      print(VlnPlot(codex_H10, group.by = res, assay = "CODEX",
              features = paste0("codex_", ALL_FEATURES[feat_range]),
              slot = "data", pt.size = 0))
      print(RidgePlot(codex_H10, group.by = res, assay = "CODEX",
                features = paste0("codex_", ALL_FEATURES[feat_range]),
                slot = "data"))
    }

    # Dot plots with all available features
    all_features2 <- paste0("codex_", rownames(codex_H10))
    DefaultAssay(codex_H10) <- "CODEX"
    Idents(codex_H10) <- res
    print(DotPlot(codex_H10, features = all_features2[1:17],
            scale = TRUE, col.min = -2, col.max = 2, scale.by = "radius") +
      RotatedAxis() +
      scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu"))))
    print(DotPlot(codex_H10, features = all_features2[18:length(all_features2)],
            scale = TRUE, col.min = -2, col.max = 2, scale.by = "radius") +
      RotatedAxis() +
      scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu"))))
    dev.off()
  }

}

