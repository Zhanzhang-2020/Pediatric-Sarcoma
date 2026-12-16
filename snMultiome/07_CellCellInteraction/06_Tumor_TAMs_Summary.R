library(CellChat)
library(patchwork)
library(dplyr)
library(tidyverse)
library(magrittr)
library(liana)
library(ggplot2)
library(grid)
library(Seurat)
library(data.table)
library(VennDiagram)
library(grDevices)
library(stringr)
library(AUCell)

BASE_DIR   <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"      
OUTPUT_DIR <- file.path(BASE_DIR, "snMultiome/Results/L_R_Interaction/TAMs_Tumor")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(SCRIPT_DIR, "Utilities", "liana_dotplot_2.R"))

# ==============================================================================
# 1. Load pre-processed L-R results from three methods
# ==============================================================================

df.cytotalk <- readRDS(file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/Cytotalk/Tumor_TAMs",
  "Tumor_TAMs_cytotalk_sub.rds"))

df.liana <- readRDS(file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/LIANA/Tumor_TAMs",
  "Liana_AllSubtypes_processed.rds"))

df.cellchat <- readRDS(file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/CellChat/Tumor_TAMs",
  "cellchat_AllSubtypes_processed.rds"))

# ==============================================================================
# 2. Individual method visualizations
# ==============================================================================

# CytoTalk dot plot
pp_cytotalk <- liana_dotplot_modified(
  df.cytotalk,
  source_groups = unique(df.cytotalk$cell_from),
  target_groups = unique(df.cytotalk$cell_to),
  specificity = "log_pval_potential",
  magnitude = "cross_talk_score",
  show_complex = FALSE,
  size.label = "Interaction Specificity\n(-log pval_potential)",
  colour.label = "Expression Magnitude\n(cross_talk_score)",
  ntop = 50, size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45
)
ggsave(pp_cytotalk,
       filename = file.path(OUTPUT_DIR, "L_R_TAMs_Tumor_cytotalk.pdf"),
       width = 18, height = 12)

# CellChat dot plot
pp_cellchat <- liana_dotplot_modified(
  df.cellchat,
  source_groups = unique(df.cellchat$source),
  target_groups = unique(df.cellchat$target),
  specificity = "specificity",
  magnitude = "prob",
  show_complex = FALSE,
  size.label = "Interaction Specificity",
  colour.label = "Interaction Strength",
  ntop = 50, size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45
)
ggsave(pp_cellchat,
       filename = file.path(OUTPUT_DIR, "L_R_TAMs_Tumor_cellchat.pdf"),
       width = 18, height = 12)

# LIANA dot plot
pp_liana <- liana_dotplot_modified(
  df.liana,
  source_groups = unique(df.liana$source),
  target_groups = unique(df.liana$target),
  specificity = "log_aggregate_rank",
  magnitude = "sca.LRscore",
  show_complex = TRUE,
  size.label = "Interaction Specificity",
  colour.label = "Expression Magnitude",
  ntop = 50, size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45
)
ggsave(pp_liana,
       filename = file.path(OUTPUT_DIR, "L_R_TAMs_Tumor_liana.pdf"),
       width = 18, height = 12)

# ==============================================================================
# 3. Venn diagram -- Method overlap
# ==============================================================================

temp <- venn.diagram(
  x = list(df.liana$L_R_source, df.cellchat$L_R_source, df.cytotalk$L_R_source),
  category.names = c("LIANA", "CellChat", "CytoTalk"),
  filename = NULL,
  fill = c("#E69F00", "#56B4E9", "#009E73"),
  output = TRUE
)

pdf(file = file.path(OUTPUT_DIR, "venn_TAM_Tumor_overlap.pdf"))
grid.draw(temp)
dev.off()

group_overlap <- Reduce(intersect, list(df.cellchat$L_R_source,
                                        df.liana$L_R_source,
                                        df.cytotalk$L_R_source))

# ==============================================================================
# 4. Consensus analysis -- Union of all methods with overlap scoring
# ==============================================================================

group_union <- Reduce(union, list(df.cellchat$L_R_source,
                                  df.liana$L_R_source,
                                  df.cytotalk$L_R_source))

n_interactions <- length(unique(group_union))
liana_score <- rep(NA, n_interactions)
cellchat_score <- rep(NA, n_interactions)
cytotalk_score <- rep(NA, n_interactions)
overlap_number <- rep(0, n_interactions)

for (i in seq_along(group_union)) {
  L_R_Source <- group_union[i]
  n <- 0

  if (L_R_Source %in% df.liana$L_R_source) {
    liana_score[i] <- df.liana[df.liana$L_R_source == L_R_Source, ]$sca.LRscore[1]
    n <- n + 1
  }
  if (L_R_Source %in% df.cellchat$L_R_source) {
    cellchat_score[i] <- df.cellchat[df.cellchat$L_R_source == L_R_Source, ]$prob[1]
    n <- n + 1
  }
  if (L_R_Source %in% df.cytotalk$L_R_source) {
    cytotalk_score[i] <- df.cytotalk[df.cytotalk$L_R_source == L_R_Source, ]$cross_talk_score[1]
    n <- n + 1
  }
  overlap_number[i] <- n
}

summary_df <- data.frame(
  L_R_Source = group_union,
  liana_score = liana_score,
  cellchat_score = cellchat_score,
  cytotalk_score = cytotalk_score,
  overlap_number = overlap_number
)

# Parse columns from L_R_Source identifier
summary_df$Target <- paste0(str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 5], "_",
                            str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 6])
summary_df$L_R <- paste0(str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 1], "_",
                         str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 4])
summary_df$L_R_Receiver <- paste0(str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 1], "_",
                                  str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 4], "_",
                                  str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 5], "_",
                                  str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 6])
summary_df$Subtype <- paste0(str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 2], "_",
                             str_split_fixed(summary_df$L_R_Source, "_", n = Inf)[, 3])

saveRDS(summary_df,
        file.path(OUTPUT_DIR, "Tumor_TAMs_liana_cellchat_cytotalk_overlap.rds"))

# ==============================================================================
# 5. Filter for interactions supported by >=2 methods
# ==============================================================================

summary_df2 <- summary_df[summary_df$overlap_number > 1, ]

# Group by L_R_Receiver to count subtype overlap
df.summary_group <- summary_df2 %>%
  group_by(L_R_Receiver) %>%
  summarise(
    L_R = toString(unique(L_R)),
    Target = toString(unique(Target)),
    SubtypeOverlap_number = length(unique(Subtype)),
    Subtype = toString(unique(Subtype)),
    Cross_talk_score = mean(na.omit(cytotalk_score)),
    Liana_score = mean(na.omit(liana_score)),
    Cellchat_score = mean(na.omit(cellchat_score)),
    L_R_source = toString(unique(L_R_Source))
  )

df.summary_group <- df.summary_group[order(-df.summary_group$SubtypeOverlap_number), ]

write.csv(df.summary_group,
          file.path(OUTPUT_DIR, "Tumor_TAMs_liana_cellchat_cytotalk_overlapByLRSource.csv"),
          row.names = FALSE)
saveRDS(df.summary_group,
        file.path(OUTPUT_DIR, "Tumor_TAMs_liana_cellchat_cytotalk_overlapByLRSource.rds"))

# ==============================================================================
# 6. Visualize consensus interactions
# ==============================================================================

# Load filtered subsets
consensus_lr <- summary_df2$L_R_Source
df.cytotalk_sub <- df.cytotalk[df.cytotalk$L_R_source %in% consensus_lr, ]
df.liana_sub <- df.liana[df.liana$L_R_source %in% consensus_lr, ]

# LIANA-based consensus (all TAM subtypes)
pp_consensus <- liana_dotplot_modified(
  df.liana_sub,
  source_groups = unique(df.liana_sub$source),
  target_groups = unique(df.liana_sub$target),
  specificity = "log_aggregate_rank",
  magnitude = "sca.LRscore",
  show_complex = TRUE,
  size.label = "Interaction Specificity",
  colour.label = "Interaction Strength",
  ntop = 120,
  size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45,
  Show_dot_size = TRUE
)
ggsave(pp_consensus,
       filename = file.path(OUTPUT_DIR, "L_R_consensus_TAMs_Tumor_AllSubsets.pdf"),
       width = 15, height = 11)


