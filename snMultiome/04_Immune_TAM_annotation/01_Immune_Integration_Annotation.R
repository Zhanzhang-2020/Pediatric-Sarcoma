library(Seurat)
library(data.table)
library(ggplot2)
library(RColorBrewer)
library(dplyr)
library(patchwork)

BASE_DIR    <- "/path/to/your/snMultiome"
SCRIPT_DIR  <- "/path/to/your/Scripts"   # path to the publication Scripts/ directory
source(file.path(SCRIPT_DIR, "Utilities", "Integration_RPCA.R"))
source(file.path(SCRIPT_DIR, "Utilities", "scDataAnalysis_Utilities.R"))

# ============================================================================
# Step 1: Extract immune cells
# ============================================================================

immune_idents <- c("Myeloid_cells", "T/NK_cells")

seurat.rna <- readRDS(
  file = file.path(BASE_DIR, "SeuratObj/RNA_integrated_sarcoma.rds"))

Idents(seurat.rna) <- "Ctype.1"
Seurat_immune <- subset(seurat.rna, idents = immune_idents)

# ============================================================================
# Step 2: Process combined immune Seurat object
# ============================================================================

DefaultAssay(Seurat_immune) <- "RNA"
Seurat_immune <- NormalizeData(Seurat_immune)
Seurat_immune <- FindVariableFeatures(Seurat_immune, nfeatures = 2000)

# Remove genes expressed in <1% of cells
cell.express.perc <- rowSums(Seurat_immune@assays$RNA@counts >= 1) / ncol(Seurat_immune)
sel.features <- setdiff(VariableFeatures(Seurat_immune),
                        names(cell.express.perc)[cell.express.perc < 0.01])
VariableFeatures(Seurat_immune) <- sel.features

# ============================================================================
# Step 3: Cell cycle and heat shock scoring
# ============================================================================
cycle3 <- fread(file.path(SCRIPT_DIR, "reference_data", "regev_lab_cell_cycle_genes.txt"),
                header = FALSE)$V1
s.genes <- cycle3[1:43]
g2m.genes <- cycle3[44:97]
Seurat_immune <- CellCycleScoring(Seurat_immune, s.features = s.genes,
                                   g2m.features = g2m.genes, set.ident = TRUE)

heat_shock_gene <- fread(file.path(SCRIPT_DIR, "reference_data", "heat_shock_geneList.txt"))$`Approved symbol`
Seurat_immune <- AddModuleScore(Seurat_immune, features = list(heat_shock_gene),
                                 name = "HeatShock.Score")

# Scale with covariate regression
Seurat_immune <- ScaleData(Seurat_immune,
                            features = VariableFeatures(Seurat_immune),
                            vars.to.regress = c("percent.mt", "HeatShock.Score1",
                                                "nCount_RNA", "nFeature_RNA",
                                                "S.Score", "G2M.Score"))
Seurat_immune <- RunPCA(Seurat_immune, npc = 50, verbose = FALSE,
                         features = VariableFeatures(Seurat_immune))

# ============================================================================
# Step 4: RPCA integration by sample
# ============================================================================

DefaultAssay(Seurat_immune) <- "RNA"
Idents(Seurat_immune) <- "sample.name"
Seurat_immune <- Integration_RPCA(
  Seurat_immune,
  split = "sample.name",
  k.weight = 50,
  k.anchor = 5,
  npcs = 30,
  hvgs = 1500,
  nfeatures = 1500,
  method = "rpca",
  remove_rate = 0.01
)

# ============================================================================
# Step 5: Dimensionality reduction and clustering
# ============================================================================
Seurat_immune <- ScaleData(Seurat_immune,
                            features = VariableFeatures(Seurat_immune),
                            vars.to.regress = c("nCount_RNA", "percent.mt",
                                                "nFeature_RNA", "S.Score",
                                                "G2M.Score", "HeatShock.Score1"))
Seurat_immune <- RunPCA(Seurat_immune, npcs = 50, verbose = FALSE)
Seurat_immune <- RunUMAP(Seurat_immune, dims = 1:30,
                          reduction.name = "umap_int", return.model = TRUE)
Seurat_immune <- FindNeighbors(Seurat_immune, dims = 1:30,
                                reduction = "pca", graph.name = "knn30_int",
                                force.recalc = TRUE)
Seurat_immune <- FindClusters(Seurat_immune,
                               res = c(0.3, 0.4, 0.5, 0.6),
                               graph.name = "knn30_int")

# ============================================================================
# Step 6: Immune cell type annotation based on marker expression
# ============================================================================
B_CELL <- c("MS4A1","BANK1","PAX5")
T_CELL <- c('CD3E','CD3D','CD4','CD8A','IL7R')
NK <- c("GNLY","NKG7")
Treg <- c("ICOS",'FOXP3','IL2RA','TNFRSF4')
pDC <- c("TCF4","IRF8","IL3RA","PACSIN1", "LILRA4")
cDC <- c("CD74","HLA-DQB1","LYZ", "LAMP3")
Macrophages <- c('CD68',"CD163","MAFB","FCGR3A","CD14", "APOE",'SPP1')
summary_feature <- unique(c(B_CELL, pDC, T_CELL, NK, Treg, Macrophages, cDC))


Idents(Seurat_immune) <- 'Ctype.Immune'
col_order_1 <- c('B_cells','pDC','CD4+T','CD8+T', 'NK_cells', 'Treg',
                 'Macrophages','cDC')
Seurat_immune@active.ident <- factor(Seurat_immune@active.ident, 
                                       levels=col_order_1)
#,scale.by = "size"
pp1 <- DotPlot(Seurat_immune, features = unique(c(summary_feature)), scale = T, col.min = -0.7,
               col.max = 0.7,  scale.min = 0, scale.max =80, scale.by = "size") + RotatedAxis()+ scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
ggsave(pp1, filename = paste0(BASE_DIR,
                              "Results/Figures/immune_annotation_MarkerExpression.pdf"),
       device = 'pdf', width = 18, height = 7)

# ============================================================================
# Step 7: Save integrated immune object
# ============================================================================
saveRDS(Seurat_immune,
        file = file.path(BASE_DIR, "SeuratObj/RNA_integrated_OnlyImmune.rds"))

# Diagnostic plots
p1 <- DimPlot(Seurat_immune, group.by = "Ctype.Immune",
              label = TRUE, repel = TRUE, reduction = "umap_int",
              label.size = 3.5, raster = FALSE)
ggsave(p1, filename = file.path(BASE_DIR,
       "Results/Figures/immune_annotation_umap.pdf"),
       device = "pdf", width = 12, height = 7)
