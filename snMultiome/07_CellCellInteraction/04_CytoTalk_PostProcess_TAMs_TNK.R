library(Seurat)
library(CytoTalk)
library(iTALK)
library(liana)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(scales)

BASE_DIR    <- "/path/to/your/"
SCRIPT_DIR  <- "/path/to/your/Scripts"
CYTOTALK_DIR <- file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/cytotalk/TAMs_TNK")
OUTPUT_DIR  <- file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/Cytotalk/TAMs_T_NK")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(SCRIPT_DIR, "Utilities", "liana_dotplot_2.R"))

# Cell type definitions
TAM_TYPES <- c("C1QC_TAMs", "SPP1_TAMs", "CCL4_TAMs", "FCN1_TAMs",
               "MKI67_TAMs", "IFIT1_TAMs", "FGFR1_TAMs")
TNK_TYPES <- c("CD4+T", "CD8+T", "NK_cells")

STAGE <- "Subset"

# ==============================================================================
# 1. Compute mean expression per cell type
# ==============================================================================

expression_dir <- file.path(CYTOTALK_DIR, STAGE, "Input")
expression_files <- list.files(expression_dir, pattern = "*.csv")

df_expression_list <- list()
for (expression_file in expression_files) {
  cell_type <- sub("scRNAseq_", "", expression_file)
  cell_type <- sub(".log_norm.all_genes.csv", "", cell_type)
  cell_type <- sub(".csv", "", cell_type)

  df_expression <- read.csv(file.path(expression_dir, expression_file),
                            header = TRUE, row.names = 1)
  df_expression_list[[cell_type]] <- df_expression
}

all_genes <- Reduce(union, lapply(df_expression_list, rownames))

mean_expression_list <- list()
for (i in seq_along(df_expression_list)) {
  cell_type <- names(df_expression_list)[i]
  df_expression <- df_expression_list[[cell_type]]
  df_expression_of_interest <- df_expression[all_genes, ]

  mean_expression_list[[i]] <- data.frame(
    gene      = rownames(df_expression_of_interest),
    cell_type = cell_type,
    mean_expr = rowMeans(df_expression_of_interest)
  )
}

df_expression_merged <- do.call("rbind", mean_expression_list)
rownames(df_expression_merged) <- paste0(df_expression_merged$gene, "_in_",
                                          df_expression_merged$cell_type)

mean_expression_file <- file.path(OUTPUT_DIR, "TAMs_TNK_mean_expression.rds")
saveRDS(df_expression_merged, mean_expression_file)

# ==============================================================================
# 2. Prepare iTalk input
# ==============================================================================

italk_dir <- file.path(OUTPUT_DIR, "italk")
dir.create(italk_dir, recursive = TRUE, showWarnings = FALSE)

cell_pairs <- list.files(file.path(CYTOTALK_DIR, STAGE, "Output"))

for (pair in cell_pairs) {

  pathway_file <- file.path(CYTOTALK_DIR, STAGE, "Output", pair,
                            "PathwayAnalysis.txt")
  df_pathway <- read.table(pathway_file, header = TRUE)
  df_pathway$ligand   <- toupper(df_pathway$ligand)
  df_pathway$receptor <- toupper(df_pathway$receptor)

  ligand_key   <- paste0(df_pathway$ligand,   "_in_", df_pathway$ligand_type)
  receptor_key <- paste0(df_pathway$receptor, "_in_", df_pathway$receptor_type)

  ligand_mean_expr   <- df_expression_merged[ligand_key,   "mean_expr"]
  receptor_mean_expr <- df_expression_merged[receptor_key, "mean_expr"]

  df_LR <- data.frame(
    ligand              = df_pathway$ligand,
    receptor            = df_pathway$receptor,
    cell_from_mean_exprs = ligand_mean_expr,
    cell_from           = df_pathway$ligand_type,
    cell_to_mean_exprs  = receptor_mean_expr,
    cell_to             = df_pathway$receptor_type,
    comm_type           = "L_R",
    stage               = STAGE
  )
  df_LR$key <- paste0(df_LR$ligand, df_LR$receptor, df_LR$cell_from,
                       df_LR$cell_to, sep = "_")

  italk_input_file <- file.path(italk_dir, paste0(pair, "_italk_input.rds"))
  saveRDS(df_LR, italk_input_file)
}

# ==============================================================================
# 3. Circle plots (iTALK)
# ==============================================================================

plot_dir <- file.path(OUTPUT_DIR, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Load or create cell type color palette
cell_type_colors_file <- file.path(BASE_DIR, "cytotalk/cell_type_colors.rds")
cell_type_colors <- readRDS(cell_type_colors_file)

all_cell_types <- unique(c(
  str_split_fixed(cell_pairs, pattern = "_vs_", n = Inf)[, 1],
  str_split_fixed(cell_pairs, pattern = "_vs_", n = Inf)[, 2]
))
cell_type_colors <- cell_type_colors[seq_along(all_cell_types)]
names(cell_type_colors) <- all_cell_types

for (pair in cell_pairs) {
  df_LR <- readRDS(file.path(italk_dir, paste0(pair, "_italk_input.rds")))

  receiver_cells <- str_split_fixed(pair, pattern = "_vs_", n = Inf)[1]
  sender_cells   <- str_split_fixed(pair, pattern = "_vs_", n = Inf)[2]

  cell_type_colors_sub <- cell_type_colors[c(receiver_cells, sender_cells)]

  # Replace NA expression values with 1 for plotting
  df_LR$cell_from_mean_exprs[is.na(df_LR$cell_from_mean_exprs)] <- 1
  df_LR$cell_to_mean_exprs[is.na(df_LR$cell_to_mean_exprs)]     <- 1

  par(mfrow = c(1, 1), mar = c(6, 6, 6, 6), xpd = TRUE)

  LRPlot(df_LR,
         datatype = "mean count",
         link.arr.lwd = df_LR$cell_from_mean_exprs,
         link.arr.width = df_LR$cell_to_mean_exprs,
         annotation.height_2 = 5,
         cell_col = cell_type_colors_sub)

  plot_file <- file.path(plot_dir,
    paste0(pair, "_circle_", sender_cells, "_", receiver_cells, ".pdf"))
  dev.copy(pdf, plot_file, width = 12, height = 9)
  dev.off()
}

# Merge all iTalk results into single CSV
query <- NULL
for (pair in cell_pairs) {
  df_LR <- readRDS(file.path(italk_dir, paste0(pair, "_italk_input.rds")))
  df_LR$L_R <- paste0(df_LR$receptor, "_", df_LR$ligand)
  query <- rbind(query, df_LR)
}
write.csv(query, file.path(OUTPUT_DIR, "TAMs_T_NK_L_R_list.csv"),
          row.names = FALSE)

# ==============================================================================
# 4. Summarize CytoTalk output (cross-talk scores + potential)
# ==============================================================================

df.cytotalk <- NULL

for (pair in cell_pairs) {

  # Load iTalk input for L-R pair info
  df_LR <- readRDS(file.path(italk_dir, paste0(pair, "_italk_input.rds")))
  df_LR$L_R <- paste0(df_LR$ligand, "_", df_LR$receptor)
  df_LR$L_R_source <- paste0(df_LR$ligand, "_", df_LR$cell_from, "_",
                              df_LR$receptor, "_", df_LR$cell_to)

  # Read FinalNetwork.txt for cross-talk scores
  network_file <- file.path(CYTOTALK_DIR, STAGE, "Output", pair,
                            "FinalNetwork.txt")
  df_network <- read.table(network_file, header = TRUE)
  df_network <- df_network[df_network$is_ct_edge == TRUE, ]
  df_network$node1 <- toupper(df_network$node1)
  df_network$node2 <- toupper(df_network$node2)
  df_network$L_R_source <- paste0(df_network$node1, "_", df_network$node1_type,
                                   "_", df_network$node2, "_",
                                   df_network$node2_type)

  # Cross-talk score = 1 - cost
  cost <- sapply(df_LR$L_R_source, function(x) {
    df_network[df_network$L_R_source == x, ]$cost
  })
  df_LR$cost <- cost
  df_LR$cross_talk_score <- 1 - df_LR$cost

  # Read PathwayAnalysis.txt for potential and p-values
  pathway_file <- file.path(CYTOTALK_DIR, STAGE, "Output", pair,
                            "PathwayAnalysis.txt")
  df_pathway <- read.table(pathway_file, header = TRUE)
  df_pathway$ligand   <- toupper(df_pathway$ligand)
  df_pathway$receptor <- toupper(df_pathway$receptor)
  df_pathway$L_R <- paste0(df_pathway$ligand, "_", df_pathway$receptor)

  df_LR$potential <- sapply(df_LR$L_R, function(x) {
    vals <- df_pathway[df_pathway$L_R == x, ]$potential
    if (length(vals) > 1) mean(vals) else vals
  })
  df_LR$pval_potential <- sapply(df_LR$L_R, function(x) {
    vals <- df_pathway[df_pathway$L_R == x, ]$pval_potential
    if (length(vals) > 1) mean(vals) else vals
  })

  df.cytotalk <- rbind(df.cytotalk, df_LR)
}

df.cytotalk <- df.cytotalk[order(-df.cytotalk$cross_talk_score), ]

# Filter for TAMs -> T/NK direction
df.cytotalk_sub <- df.cytotalk[
  df.cytotalk$cell_from %in% TAM_TYPES & df.cytotalk$cell_to %in% TNK_TYPES, ]
df.cytotalk_sub$L_R_source <- paste0(df.cytotalk_sub$ligand, "_",
                                      df.cytotalk_sub$cell_from, "_",
                                      df.cytotalk_sub$receptor, "_",
                                      df.cytotalk_sub$cell_to)
df.cytotalk_sub <- df.cytotalk_sub[order(-df.cytotalk_sub$cross_talk_score), ]

# ==============================================================================
# 5. Fix cell names (CD4_T -> CD4+T, CD8_T -> CD8+T)
# ==============================================================================

fix_cellnames <- function(x) {
  x <- gsub("CD4_T", "CD4+T", x, fixed = TRUE)
  x <- gsub("CD8_T", "CD8+T", x, fixed = TRUE)
  x
}

for (col in names(df.cytotalk_sub)) {
  if (is.character(df.cytotalk_sub[[col]])) {
    df.cytotalk_sub[[col]] <- fix_cellnames(df.cytotalk_sub[[col]])
  } else if (is.factor(df.cytotalk_sub[[col]])) {
    levels(df.cytotalk_sub[[col]]) <- fix_cellnames(
      levels(df.cytotalk_sub[[col]]))
  }
}

saveRDS(df.cytotalk_sub,
        file.path(OUTPUT_DIR, "TAMs_T_NK_cytotalk_sub.rds"))

# ==============================================================================
# 6. Dot plot
# ==============================================================================

df.cytotalk_sub <- mutate(df.cytotalk_sub,
  log_pval_potential = -log10(pval_potential + 1e-10))
df.cytotalk_sub$source <- df.cytotalk_sub$cell_from
df.cytotalk_sub$target <- df.cytotalk_sub$cell_to
df.cytotalk_sub <- df.cytotalk_sub[
  order(-df.cytotalk_sub$cross_talk_score, df.cytotalk_sub$pval_potential), ]
df.cytotalk_sub <- as_tibble(df.cytotalk_sub)

saveRDS(df.cytotalk_sub,
        file.path(OUTPUT_DIR, "TAMs_T_NK_cytotalk_sub_preprocessed.rds"))

pp1 <- liana_dotplot_modified(
  df.cytotalk_sub,
  source_groups = unique(df.cytotalk_sub$cell_from),
  target_groups = unique(df.cytotalk_sub$cell_to),
  specificity   = "log_pval_potential",
  magnitude     = "cross_talk_score",
  show_complex  = FALSE,
  size.label    = "Interaction Specificity\n(-log_pval_potential)",
  colour.label  = "Expression Magnitude\n(cross_talk_score)",
  ntop = 50, size_range = c(1, 5),
  x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45
)

ggsave(pp1,
       filename = file.path(OUTPUT_DIR, "L_R_TAMs_TNK_cytotalk.pdf"),
       width = 18, height = 12)
