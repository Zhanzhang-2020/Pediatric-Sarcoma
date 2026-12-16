BASE_DIR    <- "/path/to/your/snMultiome"
SCRIPT_DIR  <- "/path/to/your/Scripts"   # path to the publication Scripts/ directory

source(file.path(SCRIPT_DIR, "Utilities", "Integration_RPCA.R"))
library(Seurat)
library(Signac)
library(data.table)
library(RColorBrewer)
library(ggplot2)
library(limma)
library(dplyr)
library(plyr)
library(openxlsx)
library(AUCell)

# ---- 1. Load data ----
seurat.rna_rpca_filtered <- readRDS(
  file = file.path(BASE_DIR, "SeuratObj/RNA_integrated_sarcoma.rds"))

# ---- 2. Build curated signature gene sets ----
signatures <- read.csv(file.path(SCRIPT_DIR, "reference_data", "Primary_cell_type_signatures.csv"))

FN <- signatures$FN.RMS.Signatures
FN <- FN[!FN %in% c('FBLN1', 'COL6A3', 'COL3A1', 'COL5A2', 'COL1A2', 'COL5A1',
                     'ACTA2', 'NTRK2', 'C1S')]

Sarcoma_marker_list <- list(
  `ERMS_Oncogenes` = unique(signatures$ERMS.Oncogenes)[unique(signatures$ERMS.Oncogenes) != ""],
  `Myeloid` = unique(signatures$Myeloid.cells)[unique(signatures$Myeloid.cells) != ""],
  `Endothelial_cells` = unique(signatures$Endothelial.cells)[unique(signatures$Endothelial.cells) != ""],
  `T_NK_cells` = unique(signatures$T.NK.cells)[unique(signatures$T.NK.cells) != ""],
  `Fibroblast` = unique(signatures$Fibroblast)[unique(signatures$Fibroblast) != ""],
  `FN-Signatures` = unique(FN)[unique(FN) != ""],
  `FP-Signatures` = unique(signatures$FP.RMS.Signatures)[unique(signatures$FP.RMS.Signatures) != ""],
  `Ewing` = unique(signatures$EWS.malignant.cell)[unique(signatures$EWS.malignant.cell) != ""],
  `Osteoblastic` = unique(signatures$OS.malignant.cell)[unique(signatures$OS.malignant.cell) != ""],
  `SS1` = unique(signatures$SS.malignant.cell)[unique(signatures$SS.malignant.cell) != ""]
)

# ---- 3. AUCell scoring (full dataset) ----
DefaultAssay(seurat.rna_rpca_filtered) <- "RNA"
cells_rankings <- AUCell_buildRankings(seurat.rna_rpca_filtered@assays$RNA@counts)
cells_AUC <- AUCell_calcAUC(Sarcoma_marker_list, cells_rankings,
                            aucMaxRank = nrow(cells_rankings) * 0.05)
seurat.rna_rpca_filtered[['Sarcoma_signatures']] <-
  CreateAssayObject(cells_AUC@assays@data$AUC)

cells_AUC_df <- data.frame(t(cells_AUC@assays@data$AUC))
names(cells_AUC_df) <- paste0(names(cells_AUC_df), '.AUCellScore')
seurat.rna_rpca_filtered <- AddMetaData(seurat.rna_rpca_filtered,
                                                   metadata = cells_AUC_df)

saveRDS(seurat.rna_rpca_filtered,
        file = file.path(BASE_DIR, "SeuratObj/RNA_integrated_sarcoma.rds"))

# ---- 4. Signature DotPlot (all cell types) ----
Features <- c('SS1.AUCellScore', 'Osteoblastic.AUCellScore', 'Ewing.AUCellScore',
              'FP.Signatures.AUCellScore', 'FN.Signatures.AUCellScore',
              'ERMS_Oncogenes.AUCellScore', 'T_NK_cells.AUCellScore',
              'Myeloid.AUCellScore', 'Endothelial_cells.AUCellScore',
              'Fibroblast.AUCellScore')

Idents(seurat.rna_rpca_filtered) <- "Ctype.1"
TargetID <- unique(seurat.rna_rpca_filtered$Ctype.1)

col_order_1 <- c('SS_Malignant', 'OS_Malignant', 'EWS_Malignant',
                  'ARMS_Malignant', 'ERMS_Malignant',
                  'T_NK_cells', 'Myeloid_cells', 'Endothelial_cells',
                  'Fibroblast')
seurat.rna_rpca_filtered$Ctype.1 <-
  factor(seurat.rna_rpca_filtered$Ctype.1,
         levels = col_order_1)

p1 <- DotPlot(seurat.rna_rpca_filtered,
              group.by = 'Ctype.1',
              features = Features, scale = TRUE, col.min = -1, col.max = 1) +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))
ggsave(p1,
       filename = file.path(BASE_DIR, "../All_primary_cell_type_signatures.pdf"),
       device = 'pdf', width = 8, height = 6)
