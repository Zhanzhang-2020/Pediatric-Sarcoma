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
library(openxlsx)
library(AUCell)
source(file.path(SCRIPT_DIR, "Utilities", "DF.R"))

# ---- 1. Load combined diagnostic object ----
seurat.rna <- readRDS(file = file.path(BASE_DIR, "SeuratObj/RNA_combine_sarcoma.rds"))

meta <- seurat.rna@meta.data
meta$Subtype <- meta$subtype
meta$Subtype[meta$subtype %in% c("ARMS", "ERMS")] <- "RMS"
seurat.rna <- AddMetaData(seurat.rna, meta)

# Mapping from metadata Subtype values to filename labels
subtype_to_filename <- c("Ewing" = "EWS", "RMS" = "RMS", "OS" = "OS", "SS" = "SS")

# ---- 2. Process each subtype individually ----
Subtype <- unique(seurat.rna$Subtype)

for (subtype in Subtype) {
  Idents(seurat.rna) <- "Subtype"
  seurat.rna_sub <- subset(seurat.rna, idents = subtype)
  DefaultAssay(seurat.rna_sub) <- "RNA"

  seurat.rna_sub[["percent.mt"]] <- PercentageFeatureSet(seurat.rna_sub, pattern = "^MT-")
  seurat.rna_sub$percent.mt <- seurat.rna_sub$percent.mt / 100

  # Variable features with gene filtering
  seurat.rna_sub <- FindVariableFeatures(seurat.rna_sub, nfeatures = 1500)
  cell.express.perc <- rowSums(seurat.rna_sub@assays$RNA@counts >= 1) / ncol(seurat.rna_sub@assays$RNA@counts)
  sel.features <- setdiff(VariableFeatures(seurat.rna_sub),
                          names(cell.express.perc)[cell.express.perc < 0.01])
  VariableFeatures(seurat.rna_sub) <- sel.features

  # Cell cycle scoring
  cycle3 <- fread(file.path(SCRIPT_DIR, "reference_data", "regev_lab_cell_cycle_genes.txt"),
                  header = FALSE)$V1
  s.genes <- cycle3[1:43]
  g2m.genes <- cycle3[44:97]
  seurat.rna_sub <- CellCycleScoring(object = seurat.rna_sub,
                                     s.features = s.genes,
                                     g2m.features = g2m.genes,
                                     set.ident = TRUE)

  # Heat shock scoring
  heat_shock_gene <- fread(file.path(SCRIPT_DIR, "reference_data", "heat_shock_geneList.txt"))
  heat_shock_gene <- heat_shock_gene$`Approved symbol`
  seurat.rna_sub <- AddModuleScore(seurat.rna_sub,
                                   features = list(heat_shock_gene),
                                   name = 'HeatShock.Score')

  # Scale data with covariate regression
  seurat.rna_sub <- ScaleData(seurat.rna_sub,
                              features = VariableFeatures(seurat.rna_sub),
                              vars.to.regress = c("percent.mt", "HeatShock.Score1",
                                                  "nCount_RNA", "nFeature_RNA",
                                                  "S.Score", "G2M.Score"))

  # Dimensionality reduction
  seurat.rna_sub <- RunPCA(seurat.rna_sub, npc = 50, verbose = FALSE,
                           features = VariableFeatures(seurat.rna_sub))
  seurat.rna_sub <- RunUMAP(seurat.rna_sub, dims = 1:30, reduction.name = 'umap')

  # Clustering
  seurat.rna_sub <- FindNeighbors(seurat.rna_sub, dims = 1:30,
                                  reduction = 'pca', graph.name = 'knn30_')
  seurat.rna_sub <- FindClusters(seurat.rna_sub,
                                 res = c(0.2, 0.4, 0.6, 0.8, 1),
                                 graph.name = 'knn30_')

  # Save
  file_label <- subtype_to_filename[subtype]
  saveRDS(seurat.rna_sub,
          file = file.path(BASE_DIR,
                           paste0("SeuratObj/RNA_combine_", file_label, ".rds")))
}

# ---- 3. AUCell scoring for RMS ----
subtype <- "RMS"
file_label <- subtype_to_filename[subtype]
seurat.rna_sub <- readRDS(file = file.path(BASE_DIR,
                                           paste0("SeuratObj/RNA_combine_", file_label, ".rds")))

signatures <- read.xlsx(file.path(SCRIPT_DIR, "reference_data", "Signatures.xlsx"))
FN <- signatures$`FN-RMS.Signatures`[!is.na(signatures$`FN-RMS.Signatures`)]
FP <- signatures$`FP-RMS.Signatures`[!is.na(signatures$`FP-RMS.Signatures`)]
RMS_marker_list <- list(
  `Immune` = c('PTPRC', 'CD3E', 'CD3D', 'IL7R', "ITGAM", 'FCGR3A', 'CD163', "CD19", "MS4A1", "BANK1", "PAX5", 'GNLY'),
  `Myeloid` = c('CD68', 'CD163', 'CD14', 'FCGR3A', 'CSF1R', 'ITGAM',
                'MAFB', 'APOE', 'SPP1', 'HLA-DQB1', 'LYZ', 'LAMP3'),
  `T_cells` = c('PTPRC', 'CD3D', 'TRAC', 'IL32', 'CD3E', 'CD3G', 'IL7R', 'CD4', 'CD8A'),
  `NK_cells` = c('GNLY', 'NCAM1'),
  `B_cells` = c("PTPRC", "CD19", "MS4A1", "FCER2", "CD69"),
  `Endothelial_cells` = c('VWF', 'CDH5', "PECAM1", "EGFL7"),
  `Fibroblast` = c('ACTA2', 'NTRK2', 'C1S', 'POSTN', 'TAGLN'),
  `Myocytes` = c('MYOG', 'DES', 'MYOD1'),
  `ERMS_Oncogenes` = c('ZFHX4', 'KRAS', 'YAP1', 'IGF2', 'SLC6A15', 'ERI1', 'HAS2', 'SCARA3',
                       'RAD54B', 'WRN', 'TRIP13', 'CDCA2', 'KIF18A', 'PTN', 'RIPK2', 'SNAI2', 'EZH2'),
  `FN-Signatures` = FN,
  `FP-Signatures` = FP
)

DefaultAssay(seurat.rna_sub) <- "RNA"
seurat.rna_sub_ds <- seurat.rna_sub[, sample(colnames(seurat.rna_sub), size = 20000, replace = FALSE)]

cells_rankings <- AUCell_buildRankings(seurat.rna_sub_ds@assays$RNA@counts)
cells_AUC <- AUCell_calcAUC(RMS_marker_list, cells_rankings,
                            aucMaxRank = nrow(cells_rankings) * 0.05)
seurat.rna_sub_ds[['RMS_signatures']] <- CreateAssayObject(cells_AUC@assays@data$AUC)
cells_AUC_df <- data.frame(t(cells_AUC@assays@data$AUC))
names(cells_AUC_df) <- paste0(names(cells_AUC_df), '.AUCellScore')
seurat.rna_sub_ds <- AddMetaData(seurat.rna_sub_ds, metadata = cells_AUC_df)

saveRDS(seurat.rna_sub_ds,
        file = file.path(BASE_DIR,
                         paste0("SeuratObj/RNA_combine_", file_label, "_AUC.rds")))

# ---- 4. AUCell scoring for Ewing ----
subtype <- "Ewing"
file_label <- subtype_to_filename[subtype]
seurat.rna_sub <- readRDS(file = file.path(BASE_DIR,
                                           paste0("SeuratObj/RNA_combine_", file_label, ".rds")))

Ewing_marker_list <- list(
  `Immune` = c('PTPRC', 'CD3E', 'CD3D', 'IL7R', "ITGAM", 'FCGR3A', 'CD163', "CD19", "MS4A1", "BANK1", "PAX5", 'GNLY'),
  `Myeloid` = c('CD68', 'CD163', 'CD14', 'FCGR3A', 'CSF1R', 'ITGAM',
                'MAFB', 'APOE', 'SPP1', 'HLA-DQB1', 'LYZ', 'LAMP3'),
  `T_cells` = c('PTPRC', 'CD3D', 'TRAC', 'IL32', 'CD3E', 'CD3G', 'IL7R', 'CD4', 'CD8A'),
  `NK_cells` = c('GNLY', 'NCAM1'),
  `B_cells` = c("PTPRC", "CD19", "MS4A1", "FCER2", "CD69"),
  `Endothelial_cells` = c('VWF', 'CDH5', "PECAM1", "EGFL7"),
  `Fibroblast` = c('ACTA2', 'NTRK2', 'C1S', 'POSTN', 'TAGLN'),
  `Myocytes` = c('MYOG', 'DES', 'MYOD1'),
  `Ewing` = c('CD99', 'NKX2-2', 'ATP1A1', 'BCL11B', 'B3GAT1', 'GLG1', 'NR0B1', 'LIPI')
)

DefaultAssay(seurat.rna_sub) <- "RNA"
cells_rankings <- AUCell_buildRankings(seurat.rna_sub@assays$RNA@counts)
cells_AUC <- AUCell_calcAUC(Ewing_marker_list, cells_rankings,
                            aucMaxRank = nrow(cells_rankings) * 0.05)
seurat.rna_sub[['Ewing_signatures']] <- CreateAssayObject(cells_AUC@assays@data$AUC)
cells_AUC_df <- data.frame(t(cells_AUC@assays@data$AUC))
names(cells_AUC_df) <- paste0(names(cells_AUC_df), '.AUCellScore')
seurat.rna_sub <- AddMetaData(seurat.rna_sub, metadata = cells_AUC_df)
saveRDS(seurat.rna_sub,
        file = file.path(BASE_DIR,
                         paste0("SeuratObj/RNA_combine_", file_label, "_AUC.rds")))

# ---- 5. AUCell scoring for OS ----
subtype <- "OS"
file_label <- subtype_to_filename[subtype]
seurat.rna_sub <- readRDS(file = file.path(BASE_DIR,
                                           paste0("SeuratObj/RNA_combine_", file_label, ".rds")))

OS_marker_list <- list(
  `Immune` = c('PTPRC', 'CD3E', 'CD3D', 'IL7R', "ITGAM", 'FCGR3A', 'CD163', "CD19", "MS4A1", "BANK1", "PAX5", 'GNLY'),
  `Myeloid` = c('CD68', 'CD163', 'CD14', 'FCGR3A', 'CSF1R', 'ITGAM',
                'MAFB', 'APOE', 'SPP1', 'HLA-DQB1', 'LYZ', 'LAMP3'),
  `T_cells` = c('PTPRC', 'CD3D', 'TRAC', 'IL32', 'CD3E', 'CD3G', 'IL7R', 'CD4', 'CD8A'),
  `NK_cells` = c('GNLY', 'NCAM1'),
  `B_cells` = c("PTPRC", "CD19", "MS4A1", "FCER2", "CD69"),
  `Endothelial_cells` = c('VWF', 'CDH5', "PECAM1", "EGFL7"),
  `Fibroblast` = c('ACTA2', 'NTRK2', 'C1S', 'POSTN', 'TAGLN'),
  `Osteoblastic` = c('SP7', 'CDH11', 'IBSP', 'ALPL', 'RUNX2', 'SATB2'),
  `Chondroblastic` = c("SOX9", "ACAN", "PTH1R")
)

DefaultAssay(seurat.rna_sub) <- "RNA"
cells_rankings <- AUCell_buildRankings(seurat.rna_sub@assays$RNA@counts)
cells_AUC <- AUCell_calcAUC(OS_marker_list, cells_rankings,
                            aucMaxRank = nrow(cells_rankings) * 0.05)
seurat.rna_sub[['OS_signatures']] <- CreateAssayObject(cells_AUC@assays@data$AUC)
cells_AUC_df <- data.frame(t(cells_AUC@assays@data$AUC))
names(cells_AUC_df) <- paste0(names(cells_AUC_df), '.AUCellScore')
seurat.rna_sub <- AddMetaData(seurat.rna_sub, metadata = cells_AUC_df)
saveRDS(seurat.rna_sub,
        file = file.path(BASE_DIR,
                         paste0("SeuratObj/RNA_combine_", file_label, "_AUC.rds")))

# ---- 6. AUCell scoring for SS ----
subtype <- "SS"
file_label <- subtype_to_filename[subtype]
seurat.rna_sub <- readRDS(file = file.path(BASE_DIR,
                                           paste0("SeuratObj/RNA_combine_", file_label, ".rds")))

ss_signatures <- read.csv(file.path(SCRIPT_DIR, "reference_data", "SS_markers.csv"))
SS_marker_list <- list(
  `Myeloid` = ss_signatures$Macrophage,
  `T_cells` = ss_signatures$T.cell[1:60],
  `NK_cells` = ss_signatures$NK.cell[1:37],
  `B_cells` = ss_signatures$B.cell[1:59],
  `Endothelial_cells` = ss_signatures$Endothelial.cell[1:217],
  `Fibroblast` = ss_signatures$CAF[1:172],
  `SS1` = ss_signatures$Malignant.cell[1:261]
)

DefaultAssay(seurat.rna_sub) <- "RNA"
cells_rankings <- AUCell_buildRankings(seurat.rna_sub@assays$RNA@counts)
cells_AUC <- AUCell_calcAUC(SS_marker_list, cells_rankings,
                            aucMaxRank = nrow(cells_rankings) * 0.05)
seurat.rna_sub[['SS_signatures']] <- CreateAssayObject(cells_AUC@assays@data$AUC)
cells_AUC_df <- data.frame(t(cells_AUC@assays@data$AUC))
names(cells_AUC_df) <- paste0(names(cells_AUC_df), '.AUCellScore')
seurat.rna_sub <- AddMetaData(seurat.rna_sub, metadata = cells_AUC_df)
saveRDS(seurat.rna_sub,
        file = file.path(BASE_DIR,
                         paste0("SeuratObj/RNA_combine_", file_label, "_AUC.rds")))

