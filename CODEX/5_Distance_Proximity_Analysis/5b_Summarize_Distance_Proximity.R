library(spatstat)
library(Seurat)
library(png)
library(stringr)
library(foreach)
library(doParallel)
library(parallel)
library(dplyr)
library(ggplot2)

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
# 1: Summarize Proximity Results (Normalized Ranks Between TAMs)
# ==============================================================================

target_cell <- c('CD4+T', 'Endothelial_cells', 'CD8+T', 'Malignant_cells',
                 'Treg', 'NK', 'B_cells', 'Fibroblast/SMCs')
target_cell_2 <- c('CD4+T', 'Endothelial_cells', 'CD8+T', 'Malignant_cells',
                    'Treg', 'NK', 'B_cells', 'Fibroblast/SMCs')

TAMs <- c('ISG15+TAMs', 'SPP1+TAMs', 'Gal3+TAMs',
          'F13A1+TAMs',
          'Ki67+TAMs', 'HIF1A+TAMs', 'Unclassified_TAMs')

Primary_CT <- c('CD4+T', 'Endothelial_cells', 'CD8+T', 'Malignant_cells',
                'Treg', 'NK', 'B_cells', 'Fibroblast/SMCs')

combined_df <- NULL

for (i in 1:length(target_cell)) {
  target_cell_prefix <- target_cell[i]
  target_cell_prefix_2 <- target_cell_2[i]

  # Read proximity statistics from text files
  coefficients_list_1_vector <- read.table(file.path(DISTANCE_DIR, paste0("coefficients_list_1_", target_cell_prefix, ".txt")), sep = "\t", header = F)
  coefficients_list_2_vector <- read.table(file.path(DISTANCE_DIR, paste0("coefficients_list_2_", target_cell_prefix, ".txt")), sep = "\t", header = F)
  sample_vector <- read.table(file.path(DISTANCE_DIR, paste0("sample_list_", target_cell_prefix, ".txt")), sep = "\t", header = F)
  celltype_vector <- read.table(file.path(DISTANCE_DIR, paste0("celltype_list_", target_cell_prefix, ".txt")), sep = "\t", header = F)
  pop_vector <- read.table(file.path(DISTANCE_DIR, paste0("pop_list_", target_cell_prefix, ".txt")), sep = "\t", header = F)
  distance_median_vector <- read.table(file.path(DISTANCE_DIR, paste0("distance_median_list_", target_cell_prefix, ".txt")), sep = "\t", header = F)
  distance_sd_vector <- read.table(file.path(DISTANCE_DIR, paste0("distance_sd_list_", target_cell_prefix, ".txt")), sep = "\t", header = F)
  pvalue_vector <- read.table(file.path(DISTANCE_DIR, paste0("pvalue_list_", target_cell_prefix, ".txt")), sep = "\t", header = F)
  iqr_vector <- read.table(file.path(DISTANCE_DIR, paste0("iqr_list_", target_cell_prefix, ".txt")), sep = "\t", header = F)

  # Assemble into data frame (convert pixel distances to microns)
  Dist_to_CD8T <- data.frame(
    coefficients_1 = as.numeric(coefficients_list_1_vector$V1),
    coefficients_2 = as.numeric(coefficients_list_2_vector$V1),
    sample = sample_vector$V1,
    celltype = celltype_vector$V1,
    pop_size = as.numeric(pop_vector$V1),
    distance_median = as.numeric(distance_median_vector$V1) * 0.5069,
    distance_sd = as.numeric(distance_sd_vector$V1) * 0.5069,
    pvalue = as.numeric(pvalue_vector$V1),
    iqr = as.numeric(iqr_vector$V1) * 0.5069
  )
  colnames(Dist_to_CD8T) <- c('coefficients_1', 'coefficients_2', 'sample', 'celltype',
                                'pop_size', 'distance_median', 'distance_sd', 'pvalue',
                                'interquartile_range')

  # Remove self-comparisons and keep only TAM subtypes
  Dist_to_CD8T <- Dist_to_CD8T[!Dist_to_CD8T$celltype == target_cell_prefix_2, ]
  Dist_to_CD8T <- Dist_to_CD8T[Dist_to_CD8T$celltype %in% TAMs, ]

  # Compute negative coefficients for ranking (higher = closer proximity)
  Dist_to_CD8T$NegCoefficients_2 <- -Dist_to_CD8T$coefficients_2

  # Rank TAM subtypes within each sample
  Dist_to_CD8T <- Dist_to_CD8T %>%
    group_by(sample) %>%
    mutate(rank = rank(-NegCoefficients_2, ties.method = "first"))

  # Normalize ranks to [0, 1] range within each sample
  Dist_to_CD8T <- Dist_to_CD8T %>%
    group_by(sample) %>%
    mutate(normalized_rank = (rank(rank) - 1) / (n() - 1))

  Dist_to_CD8T$Target_CT <- target_cell_prefix
  combined_df <- rbind(combined_df, Dist_to_CD8T)
}

# Filter: keep only cell type pairs with >= 4 unique samples
cnt <- combined_df %>%
  group_by(Target_CT, celltype) %>%
  summarise(sample_count = n_distinct(sample), .groups = "drop")

cnt <- cnt %>%
  filter(sample_count >= 4) %>%
  select(Target_CT, celltype)

combined_df_2 <- combined_df %>%
  inner_join(cnt, by = c('Target_CT', "celltype"))

saveRDS(combined_df_2, file.path(DISTANCE_DIR, "Proximity_Summary_NormalizedBetweenTAMs.rds"))

# ==============================================================================
# 2: Proximity Boxplots
# ==============================================================================

combined_df <- readRDS(file.path(DISTANCE_DIR, "Proximity_Summary_NormalizedBetweenTAMs.rds"))

TAMs <- c('ISG15+TAMs', 'SPP1+TAMs', 'Gal3+TAMs',
          'F13A1+TAMs',
          'Ki67+TAMs', 'HIF1A+TAMs', 'Unclassified_TAMs')

combined_df_sub <- combined_df[combined_df$celltype %in% TAMs, ]

Target_list <- c('CD4+T', 'Endothelial_cells', 'CD8+T', 'Malignant_cells',
                 'Treg', 'NK', 'B_cells', 'Fibroblast/SMCs')

library(FSA)
library(ggpubr)

# Generate boxplots with Kruskal-Wallis test
for (Target in Target_list) {
  bone_df <- combined_df_sub %>% filter(Target_CT == Target)

  # Order cell types by median normalized rank
  ordered_celltypes <- bone_df %>%
    group_by(celltype) %>%
    summarise(median_rank = median(normalized_rank, na.rm = TRUE)) %>%
    arrange(median_rank) %>%
    pull(celltype)

  kruskal_result <- kruskal.test(normalized_rank ~ celltype, data = bone_df)

  posthoc_result <- dunnTest(normalized_rank ~ celltype, data = bone_df, method = "bh")
  posthoc_result_sub <- posthoc_result$res

  p1 <- ggplot(bone_df, aes(x = factor(celltype, levels = ordered_celltypes),
                             y = normalized_rank, fill = celltype)) +
    geom_boxplot() +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    labs(x = "Cell Type", y = "Normalized Rank",
         title = paste0("Boxplot of Normalized Rank by Cell Type (", Target, ")")) +
    NoLegend() +
    stat_compare_means(method = "kruskal.test", label.y = 0.95) +
    coord_cartesian(ylim = c(0, 1))

  ggsave(p1, filename = file.path(PROX_DIR, paste0("TAMs_ProximityAnalysis_", Target, ".pdf")),
         device = "pdf", width = 6, height = 5)
}


# ==============================================================================
# 3: Proximity Heatmap
# ==============================================================================

library(reshape2)
library(ComplexHeatmap)
library(circlize)

combined_df <- readRDS(file.path(DISTANCE_DIR, "Proximity_Summary_NormalizedBetweenTAMs.rds"))

TAMs <- c('ISG15+TAMs', 'SPP1+TAMs', 'Gal3+TAMs',
          'F13A1+TAMs',
          'Ki67+TAMs', 'HIF1A+TAMs', 'Unclassified_TAMs')

ranks <- combined_df[combined_df$celltype %in% TAMs, ]

ranks$celltype <- as.factor(ranks$celltype)
cell_order <- unique(ranks$celltype)
ranks$celltype <- factor(ranks$celltype, levels = cell_order)
levels(ranks$celltype) <- cell_order

summarized_ranks <- ranks %>%
  group_by(celltype, Target_CT) %>%
  summarise(median_norm_rank = median(normalized_rank))

sum_ranks_ct_mat <- dcast(summarized_ranks, celltype ~ Target_CT, value.var = "median_norm_rank")
rownames(sum_ranks_ct_mat) <- sum_ranks_ct_mat$celltype
sum_ranks_ct_mat$celltype <- NULL

col_fun <- colorRamp2(c(0, 0.5, 1), c("red", "white", "blue"))

pdf(file.path(PROX_DIR, "Proximity_analysis_TAMs.pdf"),
    width = 6, height = 4)
pheatmap(as.matrix(sum_ranks_ct_mat),
         color = col_fun,
         cluster_rows = T,
         cluster_cols = T,
         fontsize_number = 10,
         main = "Cell Type Structural Proximity - Normalized Rank")
dev.off()

# ==============================================================================
# 4: Summarize Per-Cell Distance Results
# ==============================================================================

ranks <- readRDS(file.path(DISTANCE_DIR, "Proximity_Summary_NormalizedBetweenTAMs.rds"))

target_cell <- c('ISG15+TAMs', 'SPP1+TAMs', 'Gal3+TAMs',
                 'F13A1+TAMs',
                 'Ki67+TAMs', 'HIF1A+TAMs', 'Unclassified_TAMs',
                 'CD4+T', 'Endothelial_cells', 'CD8+T', 'Malignant_cells',
                 'Treg', 'NK', 'B_cells', 'Fibroblast/SMCs')

target_cell <- target_cell[target_cell %in% unique(c(ranks$celltype, ranks$Target_CT))]
target_cell_2 <- target_cell

combined_df <- NULL

for (i in 1:length(target_cell)) {
  target_cell_prefix <- target_cell[i]
  target_cell_prefix_2 <- target_cell_2[i]
  df <- readRDS(file.path(DISTANCE_DIR, paste0("Distance_ByCell_", target_cell_prefix, ".rds")))
  combined_df <- rbind(combined_df, df)
}
saveRDS(combined_df, file.path(PROX_DIR, "Distance_ByCell_All.rds"))

# ==============================================================================
# 5: Minimum Distance Boxplots
# ==============================================================================

combined_df <- readRDS(file.path(PROX_DIR, "Distance_ByCell_All.rds"))

TAMs <- c('ISG15+TAMs', 'SPP1+TAMs', 'Gal3+TAMs',
          'F13A1+TAMs',
          'Ki67+TAMs', 'HIF1A+TAMs', 'Unclassified_TAMs')

combined_df_sub <- combined_df[combined_df$source %in% TAMs, ]

Target_list <- c('CD4+T', 'Endothelial_cells', 'CD8+T', 'Malignant_cells',
                 'Treg', 'NK', 'B_cells', 'Fibroblast/SMCs')

library(FSA)
library(ggpubr)

for (Target in Target_list) {
  bone_df <- combined_df_sub %>% filter(target == Target)

  # Order by median minimum distance
  ordered_celltypes <- bone_df %>%
    group_by(source) %>%
    summarise(median_dist = median(distance, na.rm = TRUE)) %>%
    arrange(median_dist) %>%
    pull(source)

  kruskal_result <- kruskal.test(distance ~ source, data = bone_df)

  posthoc_result <- dunnTest(distance ~ source, data = bone_df, method = "bh")

  p1 <- ggplot(bone_df, aes(x = factor(source, levels = ordered_celltypes),
                             y = distance, fill = source)) +
    geom_violin(scale = "width", color = NA) +
    geom_boxplot(width = 0.2, fill = "NA", outlier.shape = NA) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Cell Type", y = "Min distance (um)",
         title = paste0("Boxplot of Minimum distance by Cell Type (", Target, ")")) +
    NoLegend() +
    stat_compare_means(method = "kruskal.test", label.y = 480) +
    coord_cartesian(ylim = c(0, 500))

  ggsave(p1, filename = file.path(DIST_PLOT_DIR, paste0("TAMs_MinDistance_", Target, "_ByCell.pdf")),
         device = "pdf", width = 6, height = 5)
}

# ==============================================================================
# 6: Distance Analysis with Ligand Density
# ==============================================================================

LR.combined_mapped <- readRDS(file.path(SEURAT_DIR, "RMS_RPCA_Integrated_SUB.rds"))

Source_CT <- c('SPP1+TAMs')
Target_CT <- 'CD8+T'
Target_Gene <- 'SPP1'
mode <- 'Median'

test <- readRDS(file.path(PROX_DIR, "Distance_ByCell_All.rds"))

test$source_2 <- test$source
test[test$source %in% c('ISG15+TAMs', 'SPP1+TAMs', 'Gal3+TAMs',
                         'F13A1+TAMs',
                         'Ki67+TAMs', 'HIF1A+TAMs', 'Unclassified_TAMs'), ]$source_2 <- 'TAMs'

combined_df <- readRDS(file.path(DENSITY_DIR, "SPP1_Density_ByCell_All.rds"))

Density <- combined_df
Distance_list <- unique(Density$dist)

for (i in 1:length(Source_CT)) {
  target <- Source_CT[i]
  source <- Target_CT
  targetGene <- Target_Gene

  for (distance in Distance_list) {
    test_sub <- test[test$source_2 == source & test$target == target, ]

    density_sub0 <- Density[Density$celltype == source, ]
    density_sub0 <- density_sub0[density_sub0$dist == distance, ]
    rownames(density_sub0) <- as.character(density_sub0$Cell_ID_2)

    id <- as.character(unique(density_sub0$Cell_ID_2))
    rownames(test_sub) <- test_sub$CellID
    id_target <- intersect(test_sub$CellID, id)

    density_sub0 <- density_sub0[id_target, ]
    distance_sub <- test_sub[id_target, ]$distance
    density_sub0$dist_to_Source <- distance_sub

    if (mode == 'Median') {
      expression_cell <- as.vector(density_sub0$density)
      Median <- quantile(expression_cell, probs = 0.5)

      exp_matrix <- expression_cell
      names(exp_matrix) <- as.character(density_sub0$Cell_ID_2)

      # Split cells by median ligand density
      density_sub0$Level <- paste0(targetGene, " density low")
      Pos_ids <- names(exp_matrix[exp_matrix > Median])
      density_sub0[Pos_ids, ]$Level <- paste0(targetGene, " density high")

      density_sub0$Level <- factor(density_sub0$Level,
                                   levels = c(paste0(targetGene, " density low"),
                                              paste0(targetGene, " density high")))

      # Filter outliers (above 99th percentile per group)
      percentile_99 <- density_sub0 %>%
        group_by(Level) %>%
        summarise(dist_to_Source_99 = quantile(dist_to_Source, 0.99))

      filtered_data <- density_sub0 %>%
        left_join(percentile_99, by = "Level") %>%
        filter(dist_to_Source <= dist_to_Source_99)

      p1 <- ggplot(filtered_data, aes(x = Level, y = dist_to_Source, fill = Level)) +
        geom_violin(scale = "width", color = NA) +
        geom_boxplot(width = 0.2, fill = "NA", outlier.shape = NA) +
        theme_bw() +
        guides(fill = "none") +
        theme(axis.text.x = element_text(angle = 90)) +
        stat_compare_means(comparisons = list(c(paste0(targetGene, " density low"),
                                                paste0(targetGene, " density high"))),
                           method.args = list(alternative = "greater")) +
        ggtitle(paste0(source, " to ", target, " (All Samples)")) +
        labs(x = paste0(targetGene, " Level"),
             y = paste0("Min Distance to ", target, " (um)")) +
        scale_fill_manual(values = c("steelblue", "#DC143C")) +
        coord_cartesian(ylim = c(0, max(filtered_data$dist_to_Source) + 35))

      ggsave(p1, filename = file.path(DIST_PLOT_DIR, paste0("AllSample_", source, "_", targetGene, "_to_", target, "_", distance, "_Median.pdf")),
             device = "pdf", width = 7, height = 8)
    }
  }
}

# ==============================================================================
# 7: Distance Analysis with LR Expression
# ==============================================================================

LR.combined_mapped <- readRDS(file.path(SEURAT_DIR, "RMS_RPCA_Integrated_SUB.rds"))

target_Gene <- c('TOX', 'TOX')
Target_Gene <- c(rep(target_Gene, 2))
Target_CT <- c(rep(c('CD8+T', 'CD8+T'), 2))

Source_CT <- c(rep('SPP1+TAMs', length(target_Gene)),
               rep('F13A1+TAMs', length(target_Gene)))

mode <- 'Median'

test <- readRDS(file.path(PROX_DIR, "Distance_ByCell_All.rds"))

test$source_2 <- test$source
test[test$source %in% c('ISG15+TAMs', 'SPP1+TAMs', 'Gal3+TAMs',
                         'F13A1+TAMs',
                         'Ki67+TAMs', 'HIF1A+TAMs', 'Unclassified_TAMs'), ]$source_2 <- 'TAMs'

# Prepare Seurat object
LR.combined_mapped_sub <- LR.combined_mapped
DefaultAssay(LR.combined_mapped_sub) <- 'CODEX'
LR.combined_mapped_sub[["integrated"]] <- NULL
LR.combined_mapped_sub <- JoinLayers(LR.combined_mapped_sub)

LR.combined_mapped_sub$Cell_ID_3 <- LR.combined_mapped_sub$CellID_2
meta <- LR.combined_mapped_sub@meta.data
meta[meta$Sample == 'ER15', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'ER15', ]$Sample_2, '_', meta[meta$Sample == 'ER15', ]$CellID, '_1')
meta[meta$Sample == 'ER7', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'ER7', ]$Sample_2, '_', meta[meta$Sample == 'ER7', ]$CellID, '_2')
meta[meta$Sample == 'ER11', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'ER11', ]$Sample_2, '_', meta[meta$Sample == 'ER11', ]$CellID, '_3')
meta[meta$Sample == 'ER2D', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'ER2D', ]$Sample_2, '_', meta[meta$Sample == 'ER2D', ]$CellID, '_4')
meta[meta$Sample == 'AR1D', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'AR1D', ]$Sample_2, '_', meta[meta$Sample == 'AR1D', ]$CellID, '_5')
meta[meta$Sample == 'AR12', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'AR12', ]$Sample_2, '_', meta[meta$Sample == 'AR12', ]$CellID, '_6')
meta[meta$Sample == 'AR10', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'AR10', ]$Sample_2, '_', meta[meta$Sample == 'AR10', ]$CellID, '_7')
meta[meta$Sample == 'AR2M1', ]$Cell_ID_3 <- paste0(meta[meta$Sample == 'AR2M1', ]$Sample_2, '_', meta[meta$Sample == 'AR2M1', ]$CellID, '_8')
LR.combined_mapped_sub <- AddMetaData(LR.combined_mapped_sub, meta)


for (i in 1:length(Source_CT)) {
  source <- Source_CT[i]
  target <- Target_CT[i]
  targetGene <- Target_Gene[i]

  Idents(LR.combined_mapped_sub) <- 'New_Annotation_merged'
  LR.combined_mapped_sub2 <- subset(LR.combined_mapped_sub, idents = target)

  if (mode == 'Median') {
    test_sub <- test[test$source_2 == target & test$target == source, ]
    id_target <- intersect(test_sub$CellID, unname(LR.combined_mapped_sub2$Cell_ID_3))

    meta <- LR.combined_mapped_sub2@meta.data
    meta$keep <- 'No'
    meta[meta$Cell_ID_3 %in% id_target, ]$keep <- 'Yes'
    LR.combined_mapped_sub2 <- AddMetaData(LR.combined_mapped_sub2, meta)

    Idents(LR.combined_mapped_sub2) <- 'keep'
    LR.combined_mapped_sub3 <- subset(LR.combined_mapped_sub2, idents = 'Yes')

    rownames(test_sub) <- test_sub$CellID
    test_sub <- test_sub[(LR.combined_mapped_sub3$Cell_ID_3), ]
    LR.combined_mapped_sub3$dist_to_Source <- test_sub$distance

    # Split cells by median expression of target gene
    expression <- LR.combined_mapped_sub3@assays$CODEX$data
    expression_cell <- as.vector(expression[targetGene, ])
    median_val <- quantile(expression_cell, probs = 0.5)

    exp_matrix <- LR.combined_mapped_sub3@assays$CODEX$data[targetGene, ]
    LR.combined_mapped_sub3$Level <- paste0(targetGene, " expression Low")
    Pos_ids <- names(exp_matrix[exp_matrix > median_val])
    LR.combined_mapped_sub3$Level[Pos_ids] <- paste0(targetGene, " expression High")

    target_cell_distance <- subset(LR.combined_mapped_sub3,
                                   subset = New_Annotation_merged == target)
    target_cell_distance$Level <- factor(target_cell_distance$Level,
                                         levels = c(paste0(targetGene, " expression Low"),
                                                    paste0(targetGene, " expression High")))

    # Filter outliers (above 99th percentile per group)
    percentile_99 <- target_cell_distance@meta.data %>%
      group_by(Level) %>%
      summarise(dist_to_Source_99 = quantile(dist_to_Source, 0.99))

    filtered_data <- target_cell_distance@meta.data %>%
      left_join(percentile_99, by = "Level") %>%
      filter(dist_to_Source <= dist_to_Source_99)

    p1 <- ggplot(filtered_data, aes(x = Level, y = dist_to_Source, fill = Level)) +
      geom_violin(scale = "width", color = NA) +
      geom_boxplot(width = 0.2, fill = "NA", outlier.shape = NA) +
      theme_bw() +
      guides(fill = "none") +
      theme(axis.text.x = element_text(angle = 90)) +
      stat_compare_means(comparisons = list(c(paste0(targetGene, " expression Low"),
                                              paste0(targetGene, " expression High"))),
                         method.args = list(alternative = "greater")) +
      ggtitle(paste0(target, " to ", source)) +
      labs(x = paste0(targetGene, " Level"),
           y = paste0("Min Distance to ", source, " (um)")) +
      scale_fill_manual(values = c("steelblue", "#F3D4FE", "#DC143C")) +
      coord_cartesian(ylim = c(0, max(filtered_data$dist_to_Source) + 35))

    ggsave(p1, filename = file.path(DIST_PLOT_DIR, paste0("AllCells_", target, "_", targetGene, "_to_", source, "_LigandExpression_Median.pdf")),
           device = "pdf", width = 7, height = 9)
  }
}
