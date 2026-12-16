library(Seurat)
library(tidyverse)
library(patchwork)
library(readr)
library(dplyr)
library(ggrepel)
library(ggplot2)
library(RColorBrewer)
library(gridExtra)
library(imcRtools)
library(SingleCellExperiment)
library(scales)
library(viridis)
library(ggpubr)
library(ggrastr)
library(pheatmap)
library(cowplot)
library(reshape2)
library(ComplexHeatmap)
library(circlize)
library(ggplotify)
library(sf)
library(jsonlite)
library(sfheaders)
library(FSA)

# ==============================================================================
# 1. Configuration
# ==============================================================================
BASE_DIR    <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"

source(file.path(SCRIPT_DIR, "Utilities", "CODEX_Functions.R"))

neighborhood_dir <- file.path(BASE_DIR, "Results", "Neighborhood_Files")

# ==============================================================================
# 2. Parse command-line arguments
# ==============================================================================
args <- commandArgs(TRUE)
Kval <- as.numeric(args[1])
Nval <- as.numeric(args[2])

# ==============================================================================
# 3. Load and prepare data
# ==============================================================================
immune.combined_sub <- readRDS(file.path(BASE_DIR, "SeuratObj",
  "RMS_RPCA_Integrated_SUB.rds"))

Col_order <- c('Malignant_cells', 'Ki67+TAMs', 'Unclassified_TAMs',
               'ISG15+TAMs',
               'Treg', 'CD4+T', 'NK', 'CD8+T',
               'B_cells',
               'F13A1+TAMs', 'SPP1+TAMs', 'Gal3+TAMs', 'HIF1A+TAMs',
               'Endothelial_cells', 'Fibroblast/SMCs')

Idents(immune.combined_sub) <- 'New_Annotation_merged'
immune.combined_sub <- subset(immune.combined_sub, idents = Col_order)

DefaultAssay(immune.combined_sub) <- 'CODEX'
immune.combined_sub <- JoinLayers(immune.combined_sub)

# Filter cell types present in >= 4 samples
meta <- immune.combined_sub@meta.data
cnt <- meta %>%
  group_by(New_Annotation_merged) %>%
  summarise(sample_count = n_distinct(Sample), .groups = "drop") %>%
  filter(sample_count >= 4) %>%
  select(New_Annotation_merged)

Idents(immune.combined_sub) <- 'New_Annotation_merged'
immune.combined_sub_sub <- subset(immune.combined_sub, idents = unique(cnt$New_Annotation_merged))

# ==============================================================================
# 4. Build spatial graph and identify neighborhoods
# ==============================================================================
HGG.sce <- SingleCellExperiment(immune.combined_sub_sub@assays$CODEX@layers$scale.data,
                                 colData = immune.combined_sub_sub@meta.data)
names(colData(HGG.sce))[which(names(colData(HGG.sce)) == "x.coord")] <- "Pos_X"
names(colData(HGG.sce))[which(names(colData(HGG.sce)) == "y.coord")] <- "Pos_Y"

# Build KNN spatial graph
HGG.sce <- buildSpatialGraph(HGG.sce, img_id = "orig.ident", type = "knn", k = Kval)
HGG.sce <- aggregateNeighbors(HGG.sce, colPairName = "knn_interaction_graph",
                               aggregate_by = "metadata", count_by = "New_Annotation_merged")

# K-means clustering of aggregated neighbor profiles
cn_1 <- kmeans(HGG.sce$aggregatedNeighbors, centers = Nval, nstart = 50, iter.max = 500)
HGG.sce$cn_celltypes1 <- as.factor(cn_1$cluster)

# Save SCE and CN cluster objects
dir.create(neighborhood_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(HGG.sce, file.path(neighborhood_dir,
  paste0("sce_RMS_merged_k", Kval, "_n", Nval, ".RDS")))
saveRDS(HGG.sce$cn_celltypes1, file.path(neighborhood_dir,
  paste0("cn_RMS_CN_annotation_merged_k", Kval, "_n", Nval, ".RDS")))

# ==============================================================================
# 5. Assign CN labels to Seurat object
# ==============================================================================
HGG.sce$cn_celltypes1 <- factor(HGG.sce$cn_celltypes1, levels = 1:Nval)
names(HGG.sce$cn_celltypes1) <- colnames(HGG.sce)

immune.combined_sub_sub$cn_celltypes1 <- HGG.sce$cn_celltypes1[colnames(immune.combined_sub_sub)]

saveRDS(immune.combined_sub_sub, file.path(neighborhood_dir,
  paste0("RMS_CN_annotation_merged_k", Kval, "_n", Nval, ".rds")))

# ==============================================================================
# 6. Raw heatmap of CN composition
# ==============================================================================
Target_folder <- file.path(neighborhood_dir, paste0("k", Kval, "_n", Nval))
dir.create(Target_folder, showWarnings = FALSE)

for_plot <- prop.table(table(immune.combined_sub_sub$cn_celltypes1,
                              immune.combined_sub_sub$New_Annotation_merged),
                        margin = 1)

P1 <- pheatmap(for_plot, color = colorRampPalette(c("dark blue", "white", "dark red"))(100),
               scale = "column", cluster_rows = TRUE, cluster_cols = TRUE)
ggplot_obj <- as.ggplot(P1)
ggsave(filename = file.path(Target_folder, "heatmap_Raw.pdf"),
       plot = ggplot_obj, width = 10, height = 10)

# ==============================================================================
# 7. Frequency plots
# ==============================================================================
meta_sub <- immune.combined_sub_sub@meta.data

# Frequency Plot: CNs by Samples
Row_order_CN <- paste0("CN", 1:Nval)
meta_sub$cn_celltypes1 <- factor(meta_sub$cn_celltypes1, levels = Row_order_CN)

cell_counts_coarse <- as.data.frame(table(meta_sub$cn_celltypes1, meta_sub$Sample))

col_coarse <- brewer.pal(12, "Set3")
col_coarse <- c(col_coarse, brewer.pal(8, "Dark2")[1:8])
col_coarse <- col_coarse[1:Nval]
names(col_coarse) <- Row_order_CN

pp1 <- ggplot(data = cell_counts_coarse, aes(x = Var2, y = Freq, fill = Var1)) +
  geom_bar(position = "fill", stat = "identity") +
  theme_bw() +
  labs(x = 'Sample', y = 'CNs') +
  scale_fill_manual(values = col_coarse) +
  theme(axis.text = element_text(size = 12)) +
  ggtitle("CODEX CNs Frequencies Per Sample") + RotatedAxis()
ggsave(pp1, filename = file.path(Target_folder, "FreqPlot_CNsBySample.pdf"),
       device = 'pdf', width = 9, height = 12)


# Frequency Plot: CNs by Cell Types
meta_sub$New_Annotation_merged <- factor(
  meta_sub$New_Annotation_merged, levels = Col_order)

cell_counts_coarse <- as.data.frame(table(meta_sub$New_Annotation_merged,
                                           meta_sub$cn_celltypes1))

col_coarse_ct <- brewer.pal(12, "Set3")
col_coarse_ct <- c(col_coarse_ct, brewer.pal(8, "Dark2")[1:8])
col_coarse_ct <- col_coarse_ct[1:length(Col_order)]
names(col_coarse_ct) <- Col_order

pp1 <- ggplot(data = cell_counts_coarse, aes(x = Var2, y = Freq, fill = Var1)) +
  geom_bar(position = "fill", stat = "identity") +
  theme_bw() +
  labs(x = 'CNs', y = 'Cell Type') +
  scale_fill_manual(values = col_coarse_ct) +
  theme(axis.text = element_text(size = 12)) +
  ggtitle("CODEX Cell Type Frequencies Per CNs") + RotatedAxis()

ggsave(pp1, filename = file.path(Target_folder, "FreqPlot_CNsByCTs.pdf"),
       device = 'pdf', width = 9, height = 12)

# Frequency Plot: CNs by TAM subtypes only
Target_cls <- c('Ki67+TAMs', 'Unclassified_TAMs', 'ISG15+TAMs',
                'F13A1+TAMs', 'SPP1+TAMs', 'Gal3+TAMs', 'HIF1A+TAMs')
meta_sub_2 <- meta_sub[meta_sub$New_Annotation_merged %in% Target_cls, ]
meta_sub_2$New_Annotation_merged <- factor(
  meta_sub_2$New_Annotation_merged, levels = Target_cls)

cell_counts_coarse <- as.data.frame(table(meta_sub_2$New_Annotation_merged,
                                           meta_sub_2$cn_celltypes1))

col_coarse_tam <- brewer.pal(12, "Set3")
col_coarse_tam <- c(col_coarse_tam, brewer.pal(8, "Dark2")[1:8])
col_coarse_tam <- col_coarse_tam[1:length(Target_cls)]
names(col_coarse_tam) <- Target_cls

pp1 <- ggplot(data = cell_counts_coarse, aes(x = Var2, y = Freq, fill = Var1)) +
  geom_bar(position = "fill", stat = "identity") +
  theme_bw() +
  labs(x = 'CNs', y = 'TAM subtype') +
  scale_fill_manual(values = col_coarse_tam) +
  theme(axis.text = element_text(size = 12)) +
  ggtitle("CODEX TAM subtype Frequencies Per CNs") + RotatedAxis()

ggsave(pp1, filename = file.path(Target_folder, "TAMs_FreqPlot_CNsByCTs.pdf"),
       device = 'pdf', width = 9, height = 12)


# ==============================================================================
# 8. Hypergeometric enrichment test
# ==============================================================================
neighborhoods <- as.character(unique(immune.combined_sub_sub$cn_celltypes1))
annotations <- unique(immune.combined_sub_sub$New_Annotation_merged)
p_value_matrix <- matrix(NA, nrow = length(neighborhoods), ncol = length(annotations),
                          dimnames = list(neighborhoods, annotations))
n <- ncol(immune.combined_sub_sub)

for (i in seq_along(neighborhoods)) {
  for (j in seq_along(annotations)) {
    obs_count <- sum(immune.combined_sub_sub$cn_celltypes1 == neighborhoods[i] &
                       immune.combined_sub_sub$New_Annotation_merged == annotations[j])
    p_value <- phyper(obs_count - 1,
                      sum(immune.combined_sub_sub$New_Annotation_merged == annotations[j]),
                      n - sum(immune.combined_sub_sub$New_Annotation_merged == annotations[j]),
                      sum(immune.combined_sub_sub$cn_celltypes1 == neighborhoods[i]),
                      lower.tail = FALSE)
    p_value_matrix[i, j] <- p_value
  }
}

write.table(p_value_matrix,
            file = file.path(neighborhood_dir,
              paste0("RMS_HeatmapEnrichment_Pvalue_k", Kval, "_n", Nval, ".txt")),
            sep = '\t', quote = FALSE)

# BH-adjusted p-values
long_df <- melt(p_value_matrix, variable.name = "Variable", value.name = "Value")
colnames(long_df) <- c("CN", "Cell", "pval")
long_df$fdr <- p.adjust(long_df$pval, method = "BH")

write.table(long_df,
            file = file.path(neighborhood_dir,
              paste0("RMS_HeatmapEnrichment_Pvalue_k", Kval, "_n", Nval, "_BH_Adjusted.txt")),
            sep = '\t', quote = FALSE)

# ==============================================================================
# 9. Heatmap with Significance values
# ==============================================================================

OE_THRESHOLD <- 1.5
FDR_THRESHOLD <- 0.001
STAR_SIZE <- 20

Col_order <- c('Malignant_cells', 'Ki67+TAMs', 'Unclassified_TAMs',
               'SPP1+TAMs', 'Gal3+TAMs', 'HIF1A+TAMs',
               'Treg', 'CD4+T', 'NK', 'CD8+T',
               'ISG15+TAMs', 'B_cells',
               'F13A1+TAMs', 'Endothelial_cells', 'Fibroblast/SMCs')
Row_order <- as.character(1:Nval)

neighborhoods <- Row_order
annotations <- Col_order
n <- ncol(immune.combined_sub_sub)

p_enrichment_matrix <- matrix(NA, nrow = length(neighborhoods), ncol = length(annotations),
                               dimnames = list(neighborhoods, annotations))
p_depletion_matrix  <- matrix(NA, nrow = length(neighborhoods), ncol = length(annotations),
                               dimnames = list(neighborhoods, annotations))

for (i in seq_along(neighborhoods)) {
  for (j in seq_along(annotations)) {
    obs_count    <- sum(immune.combined_sub_sub$cn_celltypes1 == neighborhoods[i] &
                          immune.combined_sub_sub$New_Annotation_merged == annotations[j])
    total_ct     <- sum(immune.combined_sub_sub$New_Annotation_merged == annotations[j])
    total_cn     <- sum(immune.combined_sub_sub$cn_celltypes1 == neighborhoods[i])
    p_enrichment_matrix[i, j] <- phyper(obs_count - 1, total_ct, n - total_ct, total_cn, lower.tail = FALSE)
    p_depletion_matrix[i, j]  <- phyper(obs_count,     total_ct, n - total_ct, total_cn, lower.tail = TRUE)
  }
}

fdr_enrichment <- matrix(p.adjust(as.vector(p_enrichment_matrix), method = "BH"),
                         nrow = nrow(p_enrichment_matrix), dimnames = dimnames(p_enrichment_matrix))
fdr_depletion  <- matrix(p.adjust(as.vector(p_depletion_matrix), method = "BH"),
                         nrow = nrow(p_depletion_matrix), dimnames = dimnames(p_depletion_matrix))

cell_count  <- table(immune.combined_sub_sub$cn_celltypes1,
                     immune.combined_sub_sub$New_Annotation_merged)
cell_count  <- cell_count[Row_order, Col_order]
row_totals  <- rowSums(cell_count)
col_totals  <- colSums(cell_count)
grand_total <- sum(cell_count)
expected    <- outer(row_totals, col_totals) / grand_total
oe_ratio    <- cell_count / expected

significance_enrichment <- matrix("", nrow = length(neighborhoods), ncol = length(annotations),
                                   dimnames = list(neighborhoods, annotations))

for (i in seq_along(neighborhoods)) {
  for (j in seq_along(annotations)) {
    oe_val <- oe_ratio[i, j]
    if (oe_val >= 1) {
      fdr_val   <- fdr_enrichment[i, j]
      passes_oe <- if (annotations[j] == "Malignant_cells") TRUE else (oe_val >= OE_THRESHOLD)
      if (passes_oe && !is.na(fdr_val) && fdr_val < FDR_THRESHOLD) {
        significance_enrichment[i, j] <- "*"
      }
    }
  }
}

P1 <- pheatmap(for_plot[Row_order, Col_order],
               color = colorRampPalette(c("dark blue", "white", "dark red"))(100),
               scale = "column",
               display_numbers = significance_enrichment,
               number_color = 'black', fontsize_number = STAR_SIZE,
               cluster_rows = FALSE, cluster_cols = FALSE)
ggplot_obj <- as.ggplot(P1)
ggsave(filename = file.path(Target_folder,
         paste0("heatmap_RMS_CNs.pdf")),
       plot = ggplot_obj, width = 10, height = 10)

# ==============================================================================
# 10. TOX expression in heatmap by CN
# ==============================================================================
DefaultAssay(immune.combined_sub_sub) <- 'CODEX'
immune.combined_sub_sub[["integrated"]] <- NULL
immune.combined_sub_sub <- JoinLayers(immune.combined_sub_sub)

Target_CT <- 'CD8+T'
Marker_order <- 'TOX'

  Idents(immune.combined_sub_sub) <- 'New_Annotation_merged'
  TAMs_2 <- subset(immune.combined_sub_sub, idents = Target_CT)

  DefaultAssay(TAMs_2) <- 'CODEX'
  avg <- AverageExpression(object = TAMs_2, group.by = 'cn_celltypes1', slot = 'data',
                           features = rownames(TAMs_2))
  avg <- as.data.frame(avg$CODEX)
  col_fun <- colorRamp2(c(-1.5, 0, 1.5), c("blue", "white", "red"))
  colnames(avg) <- gsub('g', '', colnames(avg))

  P1 <- Heatmap(t(scale(t(avg[Marker_order, Row_order]))), name = "mat",
                rect_gp = gpar(col = "black", lwd = 0), col = col_fun,
                column_order = Row_order, row_order = Marker_order,
                column_title = "CODEX Average Scaled Cell Type Marker Expression",
                show_row_names = TRUE, row_names_gp = grid::gpar(fontsize = 8))

  ggplot_obj <- as.ggplot(P1)
  ggsave(filename = file.path(Target_folder, paste0(Target_CT, '_Heatmap_ByNeighborhoods.pdf')),
         plot = ggplot_obj, width = 0.5 * length(Row_order), height = length(Marker_order))

# ==============================================================================
# 11. T cell TOX expression - target CNs vs other CNs
# ==============================================================================
long_df <- read.table(file = file.path(neighborhood_dir,
  paste0("RMS_HeatmapEnrichment_Pvalue_k", Kval, "_n", Nval, "_BH_Adjusted.txt")),
  sep = "\t", header = TRUE)
for_plot <- prop.table(table(immune.combined_sub_sub$cn_celltypes1,
                              immune.combined_sub_sub$New_Annotation_merged),
                        margin = 1)

Row_order <- as.character(1:Nval)
DefaultAssay(immune.combined_sub_sub) <- 'CODEX'

TargetCT2 <- c('Ki67+TAMs', 'ISG15+TAMs',
                'F13A1+TAMs', 'SPP1+TAMs', 'Gal3+TAMs', 'HIF1A+TAMs')
TargetCT1 <- c('CD8+T')

Target_folder <- file.path(neighborhood_dir)
dir.create(file.path(Target_folder, "Texhaustion_TargetCNs"), showWarnings = FALSE)
targetGene_list <- c('TOX')

results <- data.frame(Tcell = character(), TAMs = character(),
                       targetGene = character(), p_value = numeric(), stringsAsFactors = FALSE)

for (Tcell in TargetCT1) {
  Idents(immune.combined_sub_sub) <- 'New_Annotation_merged'
  immune.combined_sub_sub_2 <- subset(immune.combined_sub_sub, idents = Tcell)

  for (TAMs in TargetCT2) {
    long_df_sub <- long_df[long_df$Cell == TAMs, ]
    TargetCNs <- as.character(unique(long_df_sub[long_df_sub$fdr < 1e-3, ]$CN))
    for_plot_sub <- sort(for_plot[, TAMs], decreasing = TRUE)
    TargetCNs_2 <- names(for_plot_sub)[1:3]
    TargetCNs <- intersect(TargetCNs, TargetCNs_2)

    meta <- immune.combined_sub_sub_2@meta.data
    Pos_ids <- meta[meta$cn_celltypes1 %in% TargetCNs, ]$CellID_2

    for (targetGene in targetGene_list) {
      exp_matrix <- immune.combined_sub_sub_2@assays$CODEX$data[targetGene, ]
      names(exp_matrix) <- immune.combined_sub_sub_2$CellID_2

      exp_matrix_df <- as.data.frame(exp_matrix)
      colnames(exp_matrix_df) <- 'Expression'
      exp_matrix_df$Level <- "Other_CNs"
      exp_matrix_df[Pos_ids, ]$Level <- "Target_CNs"
      exp_matrix_df$Level <- factor(exp_matrix_df$Level, levels = c("Target_CNs", 'Other_CNs'))

      pval <- wilcox.test(Expression ~ Level, data = exp_matrix_df, alternative = "greater")$p.value

      results <- rbind(results, data.frame(Tcell = Tcell, TAMs = TAMs,
                                            targetGene = targetGene, p_value = pval,
                                            stringsAsFactors = FALSE))
    }
  }
}

# FDR adjustment
results <- results %>%
  group_by(targetGene, Tcell) %>%
  mutate(p_FDR = p.adjust(p_value, method = "fdr"))

saveRDS(results, file.path(Target_folder, "Texhaustion_TargetCNs", "Summary_results.rds"))

# Generate violin plots with FDR-adjusted p-values
for (Tcell in TargetCT1) {
  Idents(immune.combined_sub_sub) <- 'New_Annotation_merged'
  immune.combined_sub_sub_2 <- subset(immune.combined_sub_sub, idents = Tcell)

  for (targetGene in targetGene_list) {
    for (TAMs in TargetCT2) {
      long_df_sub <- long_df[long_df$Cell == TAMs, ]
      TargetCNs <- as.character(unique(long_df_sub[long_df_sub$fdr < 1e-3, ]$CN))
      for_plot_sub <- sort(for_plot[, TAMs], decreasing = TRUE)
      TargetCNs_2 <- names(for_plot_sub)[1:3]
      TargetCNs <- intersect(TargetCNs, TargetCNs_2)

      meta <- immune.combined_sub_sub_2@meta.data
      Pos_ids <- meta[meta$cn_celltypes1 %in% TargetCNs, ]$CellID_2

      exp_matrix <- immune.combined_sub_sub_2@assays$CODEX$data[targetGene, ]
      names(exp_matrix) <- immune.combined_sub_sub_2$CellID_2

      exp_matrix_df <- as.data.frame(exp_matrix)
      colnames(exp_matrix_df) <- 'Expression'
      target_id <- intersect(Pos_ids, rownames(exp_matrix_df))
      exp_matrix_df$Level <- "Other_CNs"
      exp_matrix_df[target_id, ]$Level <- "Target_CNs"
      exp_matrix_df$Level <- factor(exp_matrix_df$Level, levels = c("Target_CNs", 'Other_CNs'))

      p_row <- results %>% filter(Tcell == !!Tcell, targetGene == !!targetGene, TAMs == !!TAMs)
      pval_FDR <- if (nrow(p_row) > 0) p_row$p_FDR else NA

      ann_tab <- data.frame(group1 = "Target_CNs", group2 = "Other_CNs",
                             y.position = max(exp_matrix_df$Expression, na.rm = TRUE) * 0.9,
                             p.adj = signif(pval_FDR, 3))

      p1 <- ggplot(exp_matrix_df, aes(x = Level, y = Expression)) +
        geom_violin(aes(fill = Level), scale = 'width', color = NA) +
        geom_boxplot(width = 0.2, fill = NA, outlier.shape = NA) +
        theme_bw() +
        guides(fill = "none") +
        theme(axis.text.x = element_text(angle = 90)) +
        stat_pvalue_manual(ann_tab, label = "p.adj", tip.length = 0.01) +
        labs(x = paste0(targetGene, " Level"), y = paste0(targetGene, " Expression")) +
        scale_fill_manual(values = c("steelblue", "#F3D4FE", "#DC143C")) +
        coord_cartesian(ylim = c(0, max(exp_matrix_df$Expression) + 0.1))

      ggsave(p1, filename = file.path(Target_folder, "Texhaustion_TargetCNs",
               paste0(Tcell, '_', targetGene, '_', TAMs, ".pdf")),
             device = "pdf", width = 3, height = 5)
    }
  }
}

