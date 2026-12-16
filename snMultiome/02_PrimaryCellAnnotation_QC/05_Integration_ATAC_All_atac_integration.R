BASE_DIR    <- "/path/to/your/snMultiome"
SCRIPT_DIR  <- "/path/to/your/Scripts"   # path to the publication Scripts/ directory

library(data.table)
library(Seurat)
library(Signac)
library(magrittr)
library(GenomicRanges)
library(openxlsx)
library(dplyr)
library(RColorBrewer)
library(ggplot2)
source(file.path(SCRIPT_DIR, "Utilities", "scDataAnalysis_Utilities.R"))

# ---- 1. Filter ATAC cells to those present in RNA (multiome overlap) ----
seurat.atac <- readRDS(file = file.path(BASE_DIR, "SeuratObj/ATAC_combine.rds"))
meta1 <- seurat.atac@meta.data

RMS_joint <- readRDS(file = file.path(BASE_DIR, "SeuratObj/(RNA+ATAC)_combine.rds"))
meta2 <- RMS_joint@meta.data

target_cells <- intersect(rownames(meta1), rownames(meta2))
meta1$filter <- 'filter'
meta1[target_cells, ]$filter <- 'keep'
seurat.atac <- AddMetaData(seurat.atac, meta1)

Idents(seurat.atac) <- 'filter'
seurat.atac_sub <- subset(seurat.atac, idents = c('keep'))

# ---- 2. Unintegrated ATAC processing ----
DefaultAssay(seurat.atac_sub) <- 'ATAC'
seurat.atac_sub <- FindTopFeatures(seurat.atac_sub, min.cutoff = 5)
seurat.atac_sub <- RunTFIDF(seurat.atac_sub)
seurat.atac_sub <- RunSVD(seurat.atac_sub)
seurat.atac_sub <- RunUMAP(object = seurat.atac_sub, reduction = 'lsi',
                           dims = 2:30, reduction.name = 'lsi30_')
seurat.atac_sub <- FindNeighbors(object = seurat.atac_sub, reduction = 'lsi',
                                 dims = 2:30, graph.name = 'knn30')
seurat.atac_sub <- FindClusters(object = seurat.atac_sub,
                                res = c(0.2, 0.4, 0.6, 0.8),
                                verbose = FALSE, algorithm = 3,
                                graph.name = 'knn30')

pp1 <- DimPlot(seurat.atac_sub, group.by = 'Ctype.1', label = TRUE,
               repel = TRUE, reduction = "lsi30_", label.size = 3.5, raster = FALSE)
ggsave(pp1,
       filename = file.path(BASE_DIR, "SeuratObj/ATAC_combine_filteredByRNA_unintegrated.pdf"),
       width = 12, height = 9)

saveRDS(seurat.atac_sub,
        file = file.path(BASE_DIR, "SeuratObj/ATAC_combine_filteredByRNA_unintegrated.rds"))

# ---- 3. rLSI integration by sample ----
DefaultAssay(seurat.atac_sub) <- "ATAC"
skm.list <- SplitObject(seurat.atac_sub, split.by = "sample.name")

for (sample0 in names(skm.list)) {
  skm.list[[sample0]] <- FindTopFeatures(skm.list[[sample0]],
                                         min.cutoff = as.integer(0.01 * ncol(skm.list[[sample0]])))
  skm.list[[sample0]] <- RunTFIDF(skm.list[[sample0]])
  skm.list[[sample0]] <- RunSVD(skm.list[[sample0]])
}

seurat.merged <- merge(skm.list[[1]], skm.list[-1])
seurat.merged <- FindTopFeatures(seurat.merged, min.cutoff = 100)

# Select anchor features (filter peaks present in <3% of any sample)
mtx <- seurat.merged@assays$ATAC@counts
sele_features <- rownames(mtx)
sIDs <- seurat.merged$sample.name
mtx_pbulk <- sapply(unique(sIDs), function(x) {
  rowMeans(mtx[, sIDs == x] > 0)
})
rmaxs <- apply(mtx_pbulk, 1, max)
filtered_peaks1 <- names(which(rmaxs < 0.03))
sele_features <- setdiff(sele_features, filtered_peaks1)
sele_features <- intersect(sele_features, VariableFeatures(seurat.merged))

VariableFeatures(seurat.merged) <- sele_features
seurat.merged <- RunTFIDF(seurat.merged)
seurat.merged <- RunSVD(seurat.merged)

# Find integration anchors and integrate
integration.anchors <- FindIntegrationAnchors(
  object.list = skm.list,
  anchor.features = sele_features,
  reduction = "rlsi",
  dims = 2:30
)

seurat.integrated_new <- IntegrateEmbeddings(
  anchorset = integration.anchors,
  reductions = seurat.merged[["lsi"]],
  new.reduction.name = "integrated_lsi",
  dims.to.integrate = 1:30
  )

seurat.integrated_new <- RunUMAP(seurat.integrated_new,
                                 reduction = "integrated_lsi", dims = 2:30)

# Add grouped cell type column
meta <- seurat.integrated_new@meta.data
meta$Ctype.1_2 <- meta$Ctype.1
meta[meta$Ctype.1_2 %in% c('ARMS_tumor', 'ERMS_tumor', 'Ewing_tumor',
                                   'OS_tumor', 'SS_tumor'), ]$Ctype.1 <- 'Malignant_Cell'
seurat.integrated_new <- AddMetaData(seurat.integrated_new, meta)

saveRDS(seurat.integrated_new,
        file = file.path(BASE_DIR, "SeuratObj/ATAC_combine_filteredByRNA_integrated.rds"))


colorSet <- c("#BC71BC", "#0075DC", "#31a354", "#993F00", "#BA8E23")
col_order_1 <- c('Malignant_Cell', 'T_NK_cells', 'Myeloid_cells', 'Endothelial_cells', 'Fibroblast')
seurat.integrated_new$Ctype.1_2 <- factor(seurat.integrated_new$Ctype.1_2, levels = col_order_1)

pp1 <- DimPlot(seurat.integrated_new,
               group.by = 'Ctype.1_2',
               label = TRUE, repel = TRUE, reduction = "umap",
               label.size = 3.5, raster = FALSE, cols = colorSet)
ggsave(pp1,
       filename = file.path(BASE_DIR, "SeuratObj/ATAC_combine_integrated.pdf"),
       width = 12, height = 9)
