library(Seurat)
library(tidyverse)
library(patchwork)
library(readr)
library(dplyr)
library(ggrepel)
library(ggplot2)
library(RColorBrewer)

# ==============================================================================
# Configuration
# ==============================================================================
BASE_DIR    <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"
source(file.path(SCRIPT_DIR, "Utilities", "CODEX_Functions.R"))

SEURAT_DIR   <- file.path(BASE_DIR, "SeuratObj")
RESULTS_DIR  <- file.path(BASE_DIR, "Results", "TAMs_Reintegration")

all_features_TAM <- c(
  "CD163", "Ki67", "CD68", "CD206", "IFIT1", "SPP1",
  "TOX", "Gal-3", "ISG15", "PD-1",
  "LRP1", "F13A1", "HIF1A", "LYVE1", "CD109",
  "CXCL10"
)

# Heatmap marker order
Marker_order <- c(
  "ISG15", "IFIT1",
  "SPP1", "Gal-3",
  "F13A1", "CD163", "LYVE1", "CD206",
  "Ki67", "HIF1A"
)

# Input/output object paths
merged_obj_path <- file.path(SEURAT_DIR,
  "RMS_RPCA_Integrated_SUB.rds")
reintegrated_obj_path <- file.path(SEURAT_DIR,
  "TAMs_RMS_ReIntegrated.rds")

# ==============================================================================
# 1.RPCA Re-Integration of TAMs
# ==============================================================================

allcells.combined_sub <- readRDS(file.path(SEURAT_DIR, "RMS_RPCA_Integrated_SUB.rds"))
Idents(allcells.combined_sub) <- 'New_Annotation_3'
TAMs <- subset(allcells.combined_sub, idents = 'TAMs')

DefaultAssay(TAMs) <- 'CODEX'
TAMs[["integrated"]] <- NULL
TAMs <- JoinLayers(TAMs)
TAMs@assays$CODEX@layers$scale.data <- NULL
TAMs@assays$CODEX@layers$data <- NULL
counts <- GetAssayData(TAMs, assay = "CODEX", layer = "counts")
TAMs[["CODEX"]] <- CreateAssay5Object(counts = counts)

# Split by sample and process each
TAMs.list <- SplitObject(TAMs, split.by = "Sample")
for (i in 1:length(TAMs.list)) {
  DefaultAssay(TAMs.list[[i]]) <- 'CODEX'
  TAMs.list[[i]] <- NormalizeData(object = TAMs.list[[i]], normalization.method = "CLR", margin = 1)
  TAMs.list[[i]] <- ScaleData(TAMs.list[[i]])
  TAMs.list[[i]] <- RunPCA(TAMs.list[[i]], features = all_features_TAM, approx = FALSE)
}

# RPCA integration
immune.anchors <- FindIntegrationAnchors(object.list = TAMs.list, dims = 1:15,
                                         anchor.features = all_features_TAM, reduction = "rpca")
immune.combined <- IntegrateData(anchorset = immune.anchors,  dims = 1:15,  k.weight = 30)

DefaultAssay(immune.combined) <- "integrated"
immune.combined <- ScaleData(immune.combined, verbose = FALSE)
immune.combined <- RunPCA(immune.combined, features = all_features_TAM, npcs = 30, verbose = FALSE)
immune.combined <- RunUMAP(immune.combined, reduction = "pca", dims = 1:15, reduction.name = "umap.rpca")

saveRDS(immune.combined, file.path(SEURAT_DIR, "TAMs_RMS_ReIntegrated.rds"))

# ==============================================================================
# 2.Clustering and Annotation Refinement
# ==============================================================================

DefaultAssay(immune.combined) <- "integrated"
immune.combined <- FindNeighbors(immune.combined, reduction = "pca", dims = 1:15)
immune.combined <- FindClusters(immune.combined, algorithm = 2,
                                    resolution = c(0.2, 0.3, 0.4, 0.5, 0.6))

pdf(file.path(RESULTS_DIR, "ReIntegration_TAMs_res04.pdf"),
    width = 10, height = 8)
DimPlot(immune.combined, reduction = "umap.rpca", raster = FALSE,
        group.by = "integrated_snn_res.0.4", label = TRUE,
        label.box = TRUE) + coord_fixed()
dev.off()

ids <- colnames(subset(immune.combined, subset = integrated_snn_res.0.4 == 7))
immune.combined$Annotation_TAMs[ids] <- "ISG15+TAMs"
ids <- colnames(subset(immune.combined, subset = integrated_snn_res.0.4 == 1 | integrated_snn_res.0.4 == 9))
immune.combined$Annotation_TAMs[ids] <- "Gal3+TAMs"
ids <- colnames(subset(immune.combined, subset = integrated_snn_res.0.4 == 0 | integrated_snn_res.0.4 == 10 | integrated_snn_res.0.4 == 5))
immune.combined$Annotation_TAMs[ids] <- "F13A1+TAMs"
ids <- colnames(subset(immune.combined, subset = integrated_snn_res.0.4 == 8))
immune.combined$Annotation_TAMs[ids] <- "SPP1+TAMs"
ids <- colnames(subset(immune.combined, subset = integrated_snn_res.0.4 == 6))
immune.combined$Annotation_TAMs[ids] <- "HIF1A+TAMs"
ids <- colnames(subset(immune.combined, subset = integrated_snn_res.0.4 == 4))
immune.combined$Annotation_TAMs[ids] <- "Ki67+TAMs"
ids <- colnames(subset(immune.combined, subset = integrated_snn_res.0.4 == 2 | integrated_snn_res.0.4 == 3))
immune.combined$Annotation_TAMs[ids] <- "Unclassified_TAMs"

pdf(file.path(RESULTS_DIR, "ReIntegration_TAMs.pdf"), width=10, height=8)
DimPlot(immune.combined, reduction = "umap.rpca", raster=FALSE,
        group.by = "Annotation_TAMs", label = T,
        label.box = T) + coord_fixed()
dev.off()

saveRDS(immune.combined, file.path(SEURAT_DIR, "TAMs_RMS_ReIntegrated.rds"))

# ==============================================================================
# 3.Re-Integration Heatmap
# ==============================================================================

DefaultAssay(immune.combined) <- "CODEX"
avg <- AverageExpression(object = immune.combined,
  group.by = "Annotation_TAMs",
  slot = "data", features = rownames(immune.combined))
col_fun <- colorRamp2(c(-1.5, 0, 1.5), c("blue", "white", "red"))

cell_order <- c("ISG15+TAMs", "SPP1+TAMs", "Gal3+TAMs",
                "F13A1+TAMs",
                "Ki67+TAMs", "HIF1A+TAMs", "Unclassified-TAMs")

Marker_order_reint <- c("ISG15", "IFIT1", "SPP1", "Gal-3",
                        "F13A1", "CD206", "CD163", "LYVE1",
                        "Ki67", "HIF1A")
avg <- as.data.frame(avg$CODEX)

pdf(file.path(RESULTS_DIR, "Heatmap_ReIntegration_TAMs.pdf"),
    width = 5, height = 5)
Heatmap(t(scale(t(avg[Marker_order_reint, cell_order]))),
        name = "mat", rect_gp = gpar(col = "black", lwd = 0),
        col = col_fun, column_order = cell_order, row_order = Marker_order_reint,
        column_title = "CODEX Average Scaled Cell Type Marker Expression",
        show_row_names = TRUE, row_names_gp = grid::gpar(fontsize = 8))
dev.off()

# ==============================================================================
# 4.TAM Frequency Barplot
# ==============================================================================

immune.combined$Annotation_TAMs <- factor(
  immune.combined$Annotation_TAMs,
  levels = c("ISG15+TAMs", "SPP1+TAMs", "Gal3+TAMs",
             "F13A1+TAMs",
             "Ki67+TAMs", "HIF1A+TAMs", "Unclassified_TAMs"))

cell_counts_coarse <- as.data.frame(
  table(immune.combined$Annotation_TAMs,immune.combined$Sample))
col_coarse <- brewer.pal(8, "Set3")
names(col_coarse) <- c("ISG15+TAMs", "SPP1+TAMs", "Gal3+TAMs",
                        "F13A1+TAMs",
                        "Ki67+TAMs", "HIF1A+TAMs", "Unclassified_TAMs")

pp1 <- ggplot(data = cell_counts_coarse, aes(x = Var2, y = Freq, fill = Var1)) +
  geom_bar(position = "fill", stat = "identity") +
  theme_bw() + labs(x = "Sample", y = "Cell Type") +
  scale_fill_manual(values = col_coarse) +
  theme(axis.text = element_text(size = 12)) +
  ggtitle("CODEX Cell Type Frequencies Per Sample") + RotatedAxis()
ggsave(pp1, filename = file.path(RESULTS_DIR, "Proportion_TAMs_ReIntegration.pdf"),
       device = "pdf", width = 5, height = 7)



