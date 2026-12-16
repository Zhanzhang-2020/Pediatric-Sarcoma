BASE_DIR    <- "/path/to/your/snMultiome"
SCRIPT_DIR  <- "/path/to/your/Scripts"   # path to the publication Scripts/ directory

source(file.path(SCRIPT_DIR, "Utilities", "Integration_RPCA.R"))
library(Seurat)
library(Signac)
library(data.table)
library(RColorBrewer)
library(R.utils)
library(ggplot2)
library(limma)
library(scCustomize)
library(dplyr)

# ---- 1. Merge subtype-specific objects ----
seurat.rna_sub_SS  <- readRDS(file = file.path(BASE_DIR, "SeuratObj/RNA_combine_SS.rds"))
seurat.rna_sub_OS  <- readRDS(file = file.path(BASE_DIR, "SeuratObj/RNA_combine_OS.rds"))
seurat.rna_sub_Ewing <- readRDS(file = file.path(BASE_DIR, "SeuratObj/RNA_combine_EWS.rds"))
seurat.rna_sub_RMS <- readRDS(file = file.path(BASE_DIR, "SeuratObj/RNA_combine_RMS.rds"))

object_list <- list(seurat.rna_sub_SS, seurat.rna_sub_OS, seurat.rna_sub_Ewing, seurat.rna_sub_RMS)
seurat.rna <- Merge_Seurat_List(list_seurat = object_list)

# ---- 2. Feature selection and filtering ----
seurat.rna <- FindVariableFeatures(seurat.rna, nfeatures = 2000)
cell.express.perc <- rowSums(seurat.rna@assays$RNA@counts >= 1) / ncol(seurat.rna@assays$RNA@counts)

sel.features <- setdiff(VariableFeatures(seurat.rna),
                        names(cell.express.perc)[cell.express.perc < 0.01])
VariableFeatures(seurat.rna) <- sel.features

# ---- 3. scaling ----
seurat.rna <- ScaleData(seurat.rna,
                                   features = VariableFeatures(seurat.rna),
                                   vars.to.regress = c("percent.mt", "HeatShock.Score", "nCount_RNA", "nFeature_RNA", "S.Score", "G2M.Score"))

seurat.rna <- RunPCA(seurat.rna, npc = 50, verbose = FALSE,
                                features = VariableFeatures(seurat.rna))

# ---- 4. RPCA integration (split by sample.name, k.anchor=5) ----
DefaultAssay(seurat.rna) <- "RNA"
Idents(seurat.rna) <- "sample.name"
seurat.integrated <- Integration_RPCA(seurat.rna,
                                      split = "sample.name",
                                      k.anchor = 5,
                                      hvgs = 2000,
                                      nfeatures = 2000,
                                      method = "rpca")

# ---- 5. Post-integration processing ----
DefaultAssay(seurat.integrated) <- "RNA"
seurat.integrated <- NormalizeData(seurat.integrated)

seurat.integrated <- FindVariableFeatures(seurat.integrated, nfeatures = 2000)
cell.express.perc <- rowSums(seurat.integrated@assays$RNA@counts >= 1) / ncol(seurat.integrated@assays$RNA@counts)
sel.features <- setdiff(VariableFeatures(seurat.integrated),
                        names(cell.express.perc)[cell.express.perc < 0.01])
VariableFeatures(seurat.integrated) <- sel.features

seurat.integrated <- ScaleData(seurat.integrated,
                               features = VariableFeatures(seurat.integrated),
                               vars.to.regress = c("percent.mt", "HeatShock.Score", "nCount_RNA", "nFeature_RNA", "S.Score", "G2M.Score"))

seurat.integrated <- RunPCA(seurat.integrated, npc = 50, verbose = FALSE,
                            features = VariableFeatures(seurat.integrated))

# ---- 6. Dimensionality reduction ----
seurat.integrated <- RunUMAP(seurat.integrated, dims = 1:50, reduction.name = 'pca50')

# ---- 7. Clustering ----
seurat.integrated <- FindNeighbors(seurat.integrated, dims = 1:50,
                                   reduction = 'pca', graph.name = 'knn50_')
seurat.integrated <- FindClusters(seurat.integrated,
                                  res = c(0.2, 0.4, 0.6, 0.8),
                                  graph.name = 'knn50_')

# ---- 8. Marker DotPlot visualization ----
t_nk_CELL <- c('PTPRC', 'CD3E', 'CD3D', 'IL7R')
Endothelial_cells <- c('VWF', 'CDH5', "PECAM1")
Fibroblast <- c('ACTA2', 'POSTN', 'TAGLN')
Myeloid <- c('CD68', 'CD14', "ITGAM")
RMS <- c('MYOG', 'MYOD1', 'DES')
Ewing <- c("NKX2-2", "NR0B1", "LIPI")
Osteoblastic <- c("IBSP", "SP7", "ALPL")
FP <- c('TFAP2B', 'ABAT', 'ASTN2')
FN <- c('GAS2', 'HIF3A', 'HMGA2')
SS <- c('TLE1', 'PRAME', 'BMP7')

tumor <- c(SS, Osteoblastic, Ewing, FP, RMS, FN)
normal <- c(t_nk_CELL, Myeloid, Endothelial_cells, Fibroblast)
tumor_normal <- c(tumor, normal)

Idents(seurat.integrated) <- "Ctype.1"
col_order_1 <- c('T/NK_cells', 'Myeloid_cells', 'Endothelial_cells', 'Fibroblast',
                  'SS_tumor', 'OS_tumor', 'Ewing_tumor', 'ARMS_tumor', 'ERMS_tumor')
seurat.integrated@active.ident <- factor(seurat.integrated@active.ident, levels = col_order_1)

p1 <- DotPlot(seurat.integrated, features = unique(tumor_normal), scale = TRUE,
              col.min = -0.7, col.max = 0.7, scale.by = "size",
              scale.min = 0, scale.max = 80) +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
ggsave(p1,
       filename = file.path(BASE_DIR, "../Figures/rna_int_markers_tumor_normal.pdf"),
       device = 'pdf', width = 11, height = 4)

# ---- 9. Save integrated object ----
saveRDS(seurat.integrated,
        file = file.path(BASE_DIR, "SeuratObj/RNA_integrated_sarcoma.rds"))
