library(Seurat)
library(CellChat)
library(patchwork)
library(dplyr)
library(tidyverse)
library(magrittr)
library(ggplot2)
library(grid)
library(CytoTalk)
library(liana)
library(data.table)
library(VennDiagram)
library(grDevices)
library(stringr)

BASE_DIR   <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"
OUTPUT_DIR <- file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/TAMs_T_NK/")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(SCRIPT_DIR, "Utilities", "liana_dotplot_2.R"))
source(file.path(SCRIPT_DIR, "Utilities", "SubsetCellchat_modified.R"))

# Define cell types
TAM_SOURCES <- c("C1QC_TAMs", "SPP1_TAMs", "CCL4_TAMs", "FCN1_TAMs",
                 "MKI67_TAMs", "IFIT1_TAMs", "FGFR1_TAMs")
TNK_TARGETS <- c("CD4+T", "CD8+T", "NK_cells")

# ==============================================================================
# 1. Load full datasets and filter for TAMs -> T/NK direction
# ==============================================================================

# --- LIANA ---
liana_full <- readRDS(file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/LIANA",
  "Sarcoma_output_Liana.rds"))
df.liana_full <- liana_aggregate(liana_full)

# Filter for TAMs -> T/NK
df.liana <- df.liana_full %>%
  filter(source %in% TAM_SOURCES & target %in% TNK_TARGETS & aggregate_rank <= 0.01)

# Standardize columns
df.liana <- df.liana %>%
  mutate(
    ligand = str_replace_all(ligand.complex, "_", "-"),
    receptor = str_replace_all(receptor.complex, "_", "-"),
    L_R = paste0(ligand, "_", receptor),
    L_R_source = paste0(ligand, "_", source, "_", receptor, "_", target)
  )

if ("aggregate_rank" %in% colnames(df.liana)) {
  df.liana <- df.liana %>%
    mutate(log_aggregate_rank = -log10(aggregate_rank + 1e-10))
} else {
  df.liana <- df.liana %>%
    mutate(
      aggregate_rank = if ("mean_rank" %in% colnames(.)) mean_rank else 1,
      log_aggregate_rank = -log10(aggregate_rank + 1e-10)
    )
}

# --- CellChat ---
cellchat_full <- readRDS(file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/CellChat",
  "Cellchat_Results.rds"))
df.cellchat_full <- subsetCommunication(cellchat_full)

# Filter for TAMs -> T/NK
df.cellchat <- df.cellchat_full %>%
  filter(source %in% TAM_SOURCES & target %in% TNK_TARGETS)

# Standardize columns
df.cellchat <- df.cellchat %>%
  mutate(
    L_R = paste0(ligand, "_", receptor),
    L_R_source = paste0(ligand, "_", source, "_", receptor, "_", target)
  )

if (!"specificity" %in% colnames(df.cellchat)) {
  df.cellchat <- df.cellchat %>%
    mutate(specificity = -log10(pval + 1e-10))
}

# --- CytoTalk ---
df.cytotalk_raw <- readRDS(file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/Cytotalk/TAMs_T_NK",
  "TAMs_T_NK_cytotalk_sub.rds"))

# Filter for TAMs -> T/NK
df.cytotalk <- df.cytotalk_raw %>%
  filter(cell_from %in% TAM_SOURCES & cell_to %in% TNK_TARGETS)

# Standardize columns
if (nrow(df.cytotalk) > 0) {
  df.cytotalk$log_pval_potential <- -log10(df.cytotalk$pval_potential + 1e-10)
  df.cytotalk$source <- df.cytotalk$cell_from
  df.cytotalk$target <- df.cytotalk$cell_to

  if ("ligand_gene_symbol" %in% colnames(df.cytotalk)) {
    df.cytotalk <- df.cytotalk %>%
      mutate(
        L_R = paste0(ligand_gene_symbol, "_", receptor_gene_symbol),
        L_R_source = paste0(ligand_gene_symbol, "_", source, "_",
                            receptor_gene_symbol, "_", target)
      )
  } else if (!"L_R_source" %in% colnames(df.cytotalk)) {
    df.cytotalk <- df.cytotalk %>%
      mutate(
        L_R = paste0(ligand, "_", receptor),
        L_R_source = paste0(ligand, "_", source, "_",
                            receptor, "_", target)
      )
  }
}

# ==============================================================================
# 2. Individual method visualizations
# ==============================================================================

# CytoTalk (top 50 by crosstalk score)
pp_cytotalk <- liana_dotplot_modified(
  df.cytotalk,
  source_groups = unique(df.cytotalk$source),
  target_groups = unique(df.cytotalk$target),
  specificity = "log_pval_potential",
  magnitude = "cross_talk_score",
  show_complex = FALSE,
  size.label = "Interaction Specificity\n(-log_pval_potential)",
  colour.label = "Expression Magnitude\n(cross_talk_score)",
  ntop = 50, size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45
)
ggsave(pp_cytotalk,
       filename = file.path(OUTPUT_DIR, "L_R_TAMs_TNK_cytotalk.pdf"),
       width = 18, height = 12)

# CellChat (top 50 by CellChat score)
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
       filename = file.path(OUTPUT_DIR, "L_R_TAMs_TNK_cellchat.pdf"),
       width = 18, height = 12)

# LIANA (top 50 by aggregate rank)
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
       filename = file.path(OUTPUT_DIR, "L_R_TAMs_TNK_liana.pdf"),
       width = 18, height = 12)

# ==============================================================================
# 3. Venn diagram and triple-intersection dotplot
# ==============================================================================

# Venn diagram
venn_plot <- venn.diagram(
  x = list(df.liana$L_R_source, df.cellchat$L_R_source, df.cytotalk$L_R_source),
  category.names = c("LIANA", "CellChat", "CytoTalk"),
  filename = NULL,
  fill = c("#E69F00", "#56B4E9", "#009E73")
)
pdf(file = file.path(OUTPUT_DIR, "venn_TAMs_TNK.pdf"))
grid.draw(venn_plot)
dev.off()

# Triple intersection dotplot (CytoTalk-based)
group_overlap <- Reduce(intersect, list(
  df.cellchat$L_R_source, df.liana$L_R_source, df.cytotalk$L_R_source))

df.cytotalk_triple <- df.cytotalk[df.cytotalk$L_R_source %in% group_overlap, ]

pp_overlap <- liana_dotplot_modified(
  df.cytotalk_triple,
  source_groups = unique(df.cytotalk_triple$source),
  target_groups = unique(df.cytotalk_triple$target),
  specificity = "log_pval_potential",
  magnitude = "cross_talk_score",
  show_complex = FALSE,
  size.label = "Interaction Specificity\n(-log_pval_potential)",
  colour.label = "Expression Magnitude\n(cross_talk_score)",
  ntop = 50, size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45
)
ggsave(pp_overlap,
       filename = file.path(OUTPUT_DIR, "L_R_TAMs_TNK_overlap_cytotalk.pdf"),
       width = 18, height = 12)

# ==============================================================================
# 4. Build consensus union data frame
# ==============================================================================

group_union <- Reduce(union, list(
  df.cellchat$L_R_source, df.liana$L_R_source, df.cytotalk$L_R_source))

n <- length(unique(group_union))
liana_sca      <- rep(NA, n)
liana_log_rank <- rep(NA, n)
cc_score       <- rep(NA, n)
cc_spec        <- rep(NA, n)
ct_score       <- rep(NA, n)
ct_spec        <- rep(NA, n)
overlap_n      <- rep(0, n)

for (i in seq_len(n)) {
  lr <- group_union[i]
  cnt <- 0

  if (lr %in% df.liana$L_R_source) {
    idx <- which(df.liana$L_R_source == lr)[1]
    liana_sca[i]      <- df.liana$sca.LRscore[idx]
    liana_log_rank[i] <- df.liana$log_aggregate_rank[idx]
    cnt <- cnt + 1
  }
  if (lr %in% df.cellchat$L_R_source) {
    idx <- which(df.cellchat$L_R_source == lr)[1]
    cc_score[i] <- df.cellchat$prob[idx]
    cc_spec[i]  <- df.cellchat$specificity[idx]
    cnt <- cnt + 1
  }
  if (lr %in% df.cytotalk$L_R_source) {
    idx <- which(df.cytotalk$L_R_source == lr)[1]
    ct_score[i] <- df.cytotalk$cross_talk_score[idx]
    ct_spec[i]  <- df.cytotalk$log_pval_potential[idx]
    cnt <- cnt + 1
  }
  overlap_n[i] <- cnt
}

summary_df <- data.frame(
  L_R_source               = group_union,
  Liana_sca_score          = liana_sca,
  Liana_Log_aggregate_rank = liana_log_rank,
  Cellchat_score           = cc_score,
  Cellchat_log_specificity = cc_spec,
  Cytotalk_score           = ct_score,
  Cytotalk_log_specificity = ct_spec,
  overlap_number           = overlap_n
)
summary_df <- summary_df[order(-summary_df$overlap_number), ]

# Parse Source/Target/L_R from L_R_source
parts <- str_split_fixed(summary_df$L_R_source, "_", n = Inf)
summary_df$Target <- paste0(parts[, 5], "_", parts[, 6])
summary_df$Source <- paste0(parts[, 2], "_", parts[, 3])
summary_df$L_R    <- paste0(parts[, 1], "_", parts[, 4])

saveRDS(summary_df,
        file.path(OUTPUT_DIR, "TAMs_TNK_liana_cellchat_cytotalk_full.rds"))
write.csv(summary_df,
          file.path(OUTPUT_DIR, "TAMs_TNK_liana_cellchat_cytotalk_full.csv"),
          row.names = FALSE)

# ==============================================================================
# 5. Filter for overlap >= 2 and save per-method subsets
# ==============================================================================

summary_df_sub <- summary_df[summary_df$overlap_number > 1, ]

saveRDS(summary_df_sub,
        file.path(OUTPUT_DIR, "TAMs_TNK_liana_cellchat_cytotalk_sub.rds"))
write.csv(summary_df_sub,
          file.path(OUTPUT_DIR, "TAMs_TNK_liana_cellchat_cytotalk_sub.csv"),
          row.names = FALSE)

consensus_lr <- unique(summary_df_sub$L_R_source)

# CytoTalk subset
df.cytotalk_overlap <- df.cytotalk[df.cytotalk$L_R_source %in% consensus_lr, ]
saveRDS(df.cytotalk_overlap,
        file.path(OUTPUT_DIR, "TAMs_TNK_cytotalk_overlap.rds"))

# LIANA subset
df.liana_overlap <- df.liana[df.liana$L_R_source %in% consensus_lr, ]
saveRDS(df.liana_overlap,
        file.path(OUTPUT_DIR, "TAMs_TNK_liana_overlap.rds"))

# CellChat subset
df.cellchat_overlap <- df.cellchat[df.cellchat$L_R_source %in% consensus_lr, ]
saveRDS(df.cellchat_overlap,
        file.path(OUTPUT_DIR, "TAMs_TNK_cellchat_overlap.rds"))

# ==============================================================================
# 6. CellChatDB-annotated dotplot (LIANA-based, SPP1/C1QC TAMs)
# ==============================================================================

# Build CellChatDB annotation lookup
CellChatDB     <- CellChatDB.human
CellChatDB.use <- subsetDB(CellChatDB,
  search = c("Secreted Signaling", "Cell-Cell Contact"))

CellChatDB.use_df <- data.frame(
  annotation = CellChatDB.use$interaction$annotation,
  ligand     = CellChatDB.use$interaction$ligand,
  receptor   = CellChatDB.use$interaction$receptor
)
CellChatDB.use_df <- decomplexify(CellChatDB.use_df,
                                   columns = c("ligand", "receptor"))
CellChatDB.use_df$L_R <- paste0(CellChatDB.use_df$ligand, "_",
                                 CellChatDB.use_df$receptor)

# Identify LIANA overlap L-R pairs not in CellChatDB
df_liana_ann <- df.liana_overlap
df_liana_ann$annotation <- df_liana_ann$L_R
unannotated_lr <- unique(df_liana_ann$L_R[!df_liana_ann$L_R %in%
                                            CellChatDB.use_df$L_R])
manual_annotations <- c(
  "Cell-Cell Contact",  "Cell-Cell Contact",  "Cell-Cell Contact",
  "Cell-Cell Contact",  "Cell-Cell Contact",  "Cell-Cell Contact",
  "Secreted Signaling", "Cell-Cell Contact",  "Cell-Cell Contact",
  "Cell-Cell Contact",  "Cell-Cell Contact",  "Secreted Signaling",
  "Cell-Cell Contact",  "Secreted Signaling", "Secreted Signaling",
  "Cell-Cell Contact",  "Cell-Cell Contact"
)
stopifnot(length(manual_annotations) == length(unannotated_lr))

manual_ann_df <- data.frame(
  annotation = manual_annotations,
  ligand     = str_split_fixed(unannotated_lr, "_", n = Inf)[, 1],
  receptor   = str_split_fixed(unannotated_lr, "_", n = Inf)[, 2],
  L_R        = unannotated_lr
)

CellChatDB_combined <- rbind(
  CellChatDB.use_df[, c("annotation", "ligand", "receptor", "L_R")],
  manual_ann_df
)

# Apply annotations to LIANA overlap data
df_liana_ann[df_liana_ann$L_R %in%
  CellChatDB_combined[CellChatDB_combined$annotation == "Secreted Signaling", ]$L_R,
]$annotation <- "Secreted Signaling"

df_liana_ann[df_liana_ann$L_R %in%
  CellChatDB_combined[CellChatDB_combined$annotation == "Cell-Cell Contact", ]$L_R,
]$annotation <- "Cell-Cell Contact"

# Subset for SPP1_TAMs and C1QC_TAMs
focus_tams <- c("SPP1_TAMs", "C1QC_TAMs")
df_liana_focus <- df_liana_ann[
  (df_liana_ann$source %in% focus_tams) &
  (df_liana_ann$target %in% unique(df_liana_ann$target)), ]

# Color-code y-axis by interaction type (orange = secreted, blue = contact)
L_R_ordered <- sort(unique(df_liana_focus$L_R))
ann_values  <- df_liana_focus$annotation[match(L_R_ordered, df_liana_focus$L_R)]
y_colors    <- ifelse(ann_values == "Secreted Signaling", "#ef8a62", "#67a9cf")

pp_liana_ann <- liana_dotplot_modified(
  df_liana_focus,
  color_y_axis = y_colors,
  source_groups = unique(df_liana_focus$source),
  target_groups = unique(df_liana_focus$target),
  specificity = "log_aggregate_rank",
  magnitude = "sca.LRscore",
  show_complex = TRUE,
  size.label = "Interaction Specificity",
  colour.label = "Interaction Strength",
  ntop = 120, size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45,
  Show_dot_size = TRUE
)
ggsave(pp_liana_ann,
       filename = file.path(OUTPUT_DIR,
         "L_R_TAMs_TNK_liana_annotated_SPP1_C1QC.pdf"),
       width = 9, height = 9)

# ==============================================================================
# 7. CellChatDB-annotated dotplot (CytoTalk-based, SPP1/C1QC TAMs)
# ==============================================================================

df_cyto_ann <- df.cytotalk_overlap
df_cyto_ann$annotation <- df_cyto_ann$L_R

df_cyto_ann[df_cyto_ann$L_R %in%
  CellChatDB.use_df[CellChatDB.use_df$annotation == "Secreted Signaling", ]$L_R,
]$annotation <- "Secreted Signaling"

df_cyto_ann[df_cyto_ann$L_R %in%
  CellChatDB.use_df[CellChatDB.use_df$annotation == "Cell-Cell Contact", ]$L_R,
]$annotation <- "Cell-Cell Contact"

# Subset for SPP1/C1QC TAMs
df_cyto_focus <- df_cyto_ann[
  (df_cyto_ann$source %in% focus_tams) &
  (df_cyto_ann$target %in% unique(df_cyto_ann$target)), ]

# Color-code y-axis
L_R_ordered <- sort(unique(df_cyto_focus$L_R))
ann_values  <- df_cyto_focus$annotation[match(L_R_ordered, df_cyto_focus$L_R)]
y_colors    <- ifelse(ann_values == "Secreted Signaling", "#ef8a62", "#67a9cf")

pp_cyto_ann <- liana_dotplot_modified(
  df_cyto_focus,
  color_y_axis = y_colors,
  source_groups = unique(df_cyto_focus$source),
  target_groups = unique(df_cyto_focus$target),
  specificity = "pval_potential",
  magnitude = "cross_talk_score",
  show_complex = FALSE,
  size.label = "Interaction Specificity",
  colour.label = "Interaction Strength",
  ntop = 120, size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45,
  Show_dot_size = FALSE
)
ggsave(pp_cyto_ann,
       filename = file.path(OUTPUT_DIR,
         "L_R_TAMs_TNK_cytotalk_annotated_SPP1_C1QC.pdf"),
       width = 7, height = 5)

# ==============================================================================
# 8. All TAM subsets dotplot (LIANA overlap)
# ==============================================================================

pp_all <- liana_dotplot_modified(
  df.liana_overlap,
  source_groups = unique(df.liana_overlap$source),
  target_groups = unique(df.liana_overlap$target),
  specificity = "log_aggregate_rank",
  magnitude = "sca.LRscore",
  show_complex = TRUE,
  size.label = "Interaction Specificity",
  colour.label = "Interaction Strength",
  ntop = 120, size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45,
  Show_dot_size = TRUE
)
ggsave(pp_all,
       filename = file.path(OUTPUT_DIR, "L_R_TAMs_TNK_liana_AllSubsets.pdf"),
       width = 15, height = 11)
