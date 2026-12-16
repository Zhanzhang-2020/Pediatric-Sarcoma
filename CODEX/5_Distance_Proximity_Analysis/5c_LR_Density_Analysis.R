library(Seurat)
library(tidyverse)
library(patchwork)
library(readr)
library(dplyr)
library(ggrepel)
library(ggplot2)
library(RColorBrewer)
library(ggrastr)
library(SingleCellExperiment)
library(ggpubr)

# ==============================================================================
# Configuration
# ==============================================================================

BASE_DIR    <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"

SEURAT_DIR   <- file.path(BASE_DIR, "SeuratObj")
DISTANCE_DIR <- file.path(BASE_DIR, "Distance_Analysis", "Distance_Results")
RESULTS_DIR  <- file.path(DISTANCE_DIR, "results")
PROX_DIR     <- file.path(RESULTS_DIR, "proximity_analysis")
DIST_PLOT_DIR <- file.path(RESULTS_DIR, "distance_analysis")
DENSITY_DIR  <- file.path(BASE_DIR, "Results", "Density_calculation")

# ==============================================================================
# 1: Load CODEX Object
# ==============================================================================

LR.combined_mapped <- readRDS(file.path(SEURAT_DIR, "RMS_RPCA_Integrated_SUB.rds"))

# ==============================================================================
# 2: Convert to h5ad
# ==============================================================================

library(Seurat)
library(SeuratDisk)
DefaultAssay(LR.combined_mapped) <- 'CODEX'

LR.combined_mapped[['integrated']] <- NULL
LR.combined_mapped <- JoinLayers(LR.combined_mapped)

VariableFeatures(LR.combined_mapped) <- rownames(LR.combined_mapped)

LR.combined_mapped[["CODEX2"]] <- as(object = LR.combined_mapped[["CODEX"]], Class = "Assay")
DefaultAssay(LR.combined_mapped) <- "CODEX2"
LR.combined_mapped[["CODEX"]] <- NULL
LR.combined_mapped <- RenameAssays(object = LR.combined_mapped, CODEX2 = 'CODEX')

SaveH5Seurat(LR.combined_mapped, filename = file.path(SEURAT_DIR, "RMS_RPCA_Integrated_SUB.h5Seurat"))
Convert(file.path(SEURAT_DIR, "RMS_RPCA_Integrated_SUB.h5Seurat"), dest = "h5ad", overwrite = T)


# ==============================================================================
# 3: Summarize Per-Cell Density Results
# ==============================================================================

LR.combined_mapped <- readRDS(file.path(SEURAT_DIR, "RMS_RPCA_Integrated_SUB.rds"))
Idents(LR.combined_mapped) <- 'New_Annotation_merged'

LR.combined_mapped_TAMs <- subset(LR.combined_mapped, idents = 'CD8+T')

SampleList <- c('AR12', 'ER11', 'AR1D', 'AR2M1_Region1', 'AR2M1_Region2', 'AR2M1_Region3',
                'AR10_Region1', 'AR10_Region2', 'ER2D_Region1', 'ER2D_Region2',
                'ER7', 'ER15_Region1', 'ER15_Region2')

combined_df <- NULL

for (sample0 in SampleList) {
  Density <- read.csv(file.path(DENSITY_DIR, paste0(sample0, "_density_SPP1_CD8+T.csv")))
  
  # Map sample region to sample ID and create unique Cell_ID_2
  if (sample0 == 'ER15_Region1' | sample0 == 'ER15_Region2') {
    Density$sample <- 'ER15'
    Density$Cell_ID_2 <- paste0(Density$sample_2, '_', Density$Cell_ID, '_1')
  } else if (sample0 == 'ER7') {
    Density$sample <- 'ER7'
    Density$Cell_ID_2 <- paste0(Density$sample_2, '_', Density$Cell_ID, '_2')
  } else if (sample0 == 'ER11') {
    Density$sample <- 'ER11'
    Density$Cell_ID_2 <- paste0(Density$sample_2, '_', Density$Cell_ID, '_3')
  } else if (sample0 == 'ER2D_Region1' | sample0 == 'ER2D_Region2') {
    Density$sample <- 'ER2D'
    Density$Cell_ID_2 <- paste0(Density$sample_2, '_', Density$Cell_ID, '_4')
  } else if (sample0 == 'AR1D') {
    Density$sample <- 'AR1D'
    Density$Cell_ID_2 <- paste0(Density$sample_2, '_', Density$Cell_ID, '_5')
  } else if (sample0 == 'AR12') {
    Density$sample <- 'AR12'
    Density$Cell_ID_2 <- paste0(Density$sample_2, '_', Density$Cell_ID, '_6')
  } else if (sample0 == 'AR10_Region1' | sample0 == 'AR10_Region2') {
    Density$sample <- 'AR10'
    Density$Cell_ID_2 <- paste0(Density$sample_2, '_', Density$Cell_ID, '_7')
  } else if (sample0 == 'AR2M1_Region1' | sample0 == 'AR2M1_Region2' | sample0 == 'AR2M1_Region3') {
    Density$sample <- 'AR2M1'
    Density$Cell_ID_2 <- paste0(Density$sample_2, '_', Density$Cell_ID, '_8')
  }
  combined_df <- rbind(combined_df, Density)
}

saveRDS(combined_df, file.path(DENSITY_DIR, "SPP1_Density_ByCell_All_CD8T.rds"))


# ==============================================================================
# 4: Ligand Density vs Receptor Expression
# ==============================================================================

library(effsize)

LR.combined_mapped <- readRDS(file.path(SEURAT_DIR, "RMS_RPCA_Integrated_SUB.rds"))
assay5 <- as(LR.combined_mapped[["CODEX"]], Class = "Assay5")
LR.combined_mapped_2 <- CreateSeuratObject(assay5, meta.data = LR.combined_mapped@meta.data)
LR.combined_mapped_2 <- JoinLayers(LR.combined_mapped_2)

LR.combined_mapped_2$Cell_ID_3 <- LR.combined_mapped_2$CellID_2

# Build unique Cell_ID_3 identifiers per sample
meta <- LR.combined_mapped_2@meta.data
meta[meta$Sample == 'ER15', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'ER15', ]$Sample_2, '_', meta[meta$Sample == 'ER15', ]$CellID, '_1')
meta[meta$Sample == 'ER7', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'ER7', ]$Sample_2, '_', meta[meta$Sample == 'ER7', ]$CellID, '_2')
meta[meta$Sample == 'ER11', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'ER11', ]$Sample_2, '_', meta[meta$Sample == 'ER11', ]$CellID, '_3')
meta[meta$Sample == 'ER2D', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'ER2D', ]$Sample_2, '_', meta[meta$Sample == 'ER2D', ]$CellID, '_4')
meta[meta$Sample == 'AR1D', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'AR1D', ]$Sample_2, '_', meta[meta$Sample == 'AR1D', ]$CellID, '_5')
meta[meta$Sample == 'AR12', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'AR12', ]$Sample_2, '_', meta[meta$Sample == 'AR12', ]$CellID, '_6')
meta[meta$Sample == 'AR10', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'AR10', ]$Sample_2, '_', meta[meta$Sample == 'AR10', ]$CellID, '_7')
meta[meta$Sample == 'AR2M1', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'AR2M1', ]$Sample_2, '_', meta[meta$Sample == 'AR2M1', ]$CellID, '_8')
LR.combined_mapped_2 <- AddMetaData(LR.combined_mapped_2, meta)

Idents(LR.combined_mapped_2) <- 'New_Annotation_merged'

Col_order <- c('Malignant_cells', 'Ki67+TAMs', 'Unclassified_TAMs',
               'ISG15+TAMs',
               'Treg', 'CD4+T', 'NK', 'CD8+T',
               'B_cells',
               'F13A1+TAMs', 'SPP1+TAMs', 'Gal3+TAMs', 'HIF1A+TAMs',
               'Endothelial_cells', 'Fibroblast/SMCs')
LR.combined_mapped_2 <- subset(LR.combined_mapped_2, idents = Col_order)

# Parameters - modify as needed
Target_CT <- c('CD8+T')
Target_ligand <- 'SPP1'
Target_receptor <- 'CD44'
mode <- 'Median'

combined_df <- readRDS(file.path(DENSITY_DIR, "SPP1_Density_ByCell_All_CD8T.rds"))

Density <- combined_df
Distance_list <- unique(Density$dist)

for (i in 1:length(Target_CT)) {
  Target_CT_i <- Target_CT[i]
  ligand <- Target_ligand
  receptor <- Target_receptor
  
  for (distance in Distance_list) {
    # Load ligand density
    test_sub <- combined_df[(combined_df$celltype == Target_CT_i) & (combined_df$dist == distance), ]
    density_sub1 <- as.data.frame(test_sub)
    rownames(density_sub1) <- as.character(density_sub1$Cell_ID_2)
    
    id <- as.character(unique(density_sub1$Cell_ID_2))
    target_cell <- subset(LR.combined_mapped_2, subset = New_Annotation_merged == Target_CT_i)
    id_target <- intersect(density_sub1$Cell_ID_2, unname(target_cell$Cell_ID_3))
    
    Idents(target_cell) <- 'Cell_ID_3'
    meta0 <- target_cell@meta.data
    meta0$filter <- 'Remove'
    meta0[meta0$Cell_ID_3 %in% id_target, ]$filter <- 'Keep'
    target_cell <- AddMetaData(target_cell, meta0)
    Idents(target_cell) <- 'filter'
    LR.combined_mapped_sub3 <- subset(target_cell, idents = 'Keep')
    
    density_sub1 <- density_sub1[(LR.combined_mapped_sub3$Cell_ID_3), ]
    LR.combined_mapped_sub3$ligand_density <- density_sub1$density
    expression <- LR.combined_mapped_sub3@assays$RNA$data
    
    if (mode == 'Median') {
      expression_cell <- as.vector(expression[receptor, ])
      median_val <- quantile(expression_cell, probs = 0.5)
      
      exp_matrix <- LR.combined_mapped_sub3@assays$RNA$data[receptor, ]
      LR.combined_mapped_sub3$Level <- paste0(receptor, " expression Low")
      Pos_ids <- names(exp_matrix[exp_matrix > median_val])
      LR.combined_mapped_sub3$Level[Pos_ids] <- paste0(receptor, " expression High")
      
      target_cell_ligand_density <- subset(LR.combined_mapped_sub3,
                                           subset = New_Annotation_merged == Target_CT_i)
      target_cell_ligand_density$Level <- factor(target_cell_ligand_density$Level,
                                                 levels = c(paste0(receptor, " expression High"),
                                                            paste0(receptor, " expression Low")))
      
      percentile_99 <- target_cell_ligand_density@meta.data %>%
        group_by(Level) %>%
        summarise(dist_to_Source_99 = quantile(ligand_density, 0.99))
      
      filtered_data <- target_cell_ligand_density@meta.data %>%
        left_join(percentile_99, by = "Level") %>%
        filter(ligand_density <= dist_to_Source_99)
      
      high_group <- filtered_data[filtered_data$Level == paste0(receptor, " expression High"), "ligand_density"]
      low_group <- filtered_data[filtered_data$Level == paste0(receptor, " expression Low"), "ligand_density"]
      
      p1 <- ggplot(filtered_data, aes(x = Level, y = ligand_density, fill = Level)) +
        geom_violin(scale = "width", color = NA) +
        geom_boxplot(width = 0.2, fill = "NA", outlier.shape = NA) +
        theme_bw() +
        guides(fill = "none") +
        theme(axis.text.x = element_text(angle = 90)) +
        stat_compare_means(comparisons = list(c(paste0(receptor, " expression High"),
                                                paste0(receptor, " expression Low"))),
                           method.args = list(alternative = "greater")) +
        ggtitle(paste0(ligand, '-', Target_CT_i, "_", receptor)) +
        labs(x = paste0(Target_CT_i, "_", receptor), y = paste0("Density of ", ligand)) +
        scale_fill_manual(values = c("steelblue", "#F3D4FE", "#DC143C")) +
        coord_cartesian(ylim = c(0, max(filtered_data$ligand_density) + 2000)) +
        annotate("text", x = 1.5, y = max(filtered_data$ligand_density) + 1500,
                 size = 3, hjust = 0.5)
      
      out_dir <- file.path(DIST_PLOT_DIR, paste0("LigandExpression_Median_", ligand, "-", Target_CT_i, "_", receptor))
      dir.create(out_dir, showWarnings = F, recursive = T)
      ggsave(p1, filename = file.path(out_dir, paste0("AllCells_", ligand, "-", Target_CT_i, "_", receptor, "_Median.pdf")),
             device = "pdf", width = 7, height = 9)
    }
  }
}
