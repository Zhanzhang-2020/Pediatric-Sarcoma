library(Seurat)
library(CytoTalk)
library(iTALK)
library(liana)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(scales)

BASE_DIR        <- "/path/to/your/"
SCRIPT_DIR      <- "/path/to/your/Scripts"
CYTOTALK_DIR_BASE <- file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/cytotalk")
OUTPUT_DIR      <- file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/Cytotalk/Tumor_TAMs")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(SCRIPT_DIR, "Utilities", "liana_dotplot_2.R"))

# Cell type and subtype definitions
SUBTYPES     <- c("ARMS", "ERMS", "Ewing", "OS", "SS")
TAM_TYPES    <- c("C1QC_TAMs", "SPP1_TAMs", "CCL4_TAMs", "FCN1_TAMs",
                   "MKI67_TAMs", "IFIT1_TAMs", "FGFR1_TAMs")
TUMOR_TYPES  <- c("ARMS_tumor", "ERMS_tumor", "Ewing_tumor",
                   "OS_tumor", "SS_tumor")

STAGE     <- "Subset"

# ==============================================================================
# 1. Compute mean expression per cell type (per subtype)
# ==============================================================================

for (subtype in SUBTYPES) {

  cytotalk_dir <- file.path(CYTOTALK_DIR_BASE, subtype)
  expression_dir <- file.path(cytotalk_dir, STAGE, "Input")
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

  subtype_dir <- file.path(OUTPUT_DIR, subtype)
  mean_expr_dir <- file.path(subtype_dir, "Mean_Expression")
  dir.create(mean_expr_dir, recursive = TRUE, showWarnings = FALSE)

  saveRDS(df_expression_merged,
          file.path(mean_expr_dir, "mean_expression.rds"))
}

# ==============================================================================
# 2. Prepare iTalk input (per subtype)
# ==============================================================================

for (subtype in SUBTYPES) {

  cytotalk_dir <- file.path(CYTOTALK_DIR_BASE, subtype)
  subtype_dir <- file.path(OUTPUT_DIR, subtype)
  italk_dir <- file.path(subtype_dir, "italk")
  dir.create(italk_dir, recursive = TRUE, showWarnings = FALSE)

  cell_pairs <- list.files(file.path(cytotalk_dir, STAGE, "Output"))

  # Load mean expression for this subtype
  df_expression_merged <- readRDS(
    file.path(subtype_dir, "Mean_Expression", "mean_expression.rds"))

  for (pair in cell_pairs) {
    pathway_file <- file.path(cytotalk_dir, STAGE, "Output", pair,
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

    saveRDS(df_LR, file.path(italk_dir, paste0(pair, "_italk_input.rds")))
  }
}

# ==============================================================================
# 3. Circle plots (iTALK) + merge L-R per subtype
# ==============================================================================

cell_type_colors_file <- file.path(BASE_DIR, "cytotalk/cell_type_colors.rds")
cell_type_colors_base <- readRDS(cell_type_colors_file)

for (subtype in SUBTYPES) {

  cytotalk_dir <- file.path(CYTOTALK_DIR_BASE, subtype)
  subtype_dir <- file.path(OUTPUT_DIR, subtype)
  italk_dir <- file.path(subtype_dir, "italk")
  plot_dir <- file.path(subtype_dir, "plots")
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

  cell_pairs <- list.files(file.path(cytotalk_dir, STAGE, "Output"))

  # Build color palette for this subtype's cell types
  all_cell_types <- unique(c(
    str_split_fixed(cell_pairs, pattern = "_vs_", n = Inf)[, 1],
    str_split_fixed(cell_pairs, pattern = "_vs_", n = Inf)[, 2]
  ))
  cell_type_colors <- cell_type_colors_base[seq_along(all_cell_types)]
  names(cell_type_colors) <- all_cell_types

  # Generate circle plot per pair
  for (pair in cell_pairs) {
    df_LR <- readRDS(file.path(italk_dir, paste0(pair, "_italk_input.rds")))

    receiver_cells <- str_split_fixed(pair, pattern = "_vs_", n = Inf)[1]
    sender_cells   <- str_split_fixed(pair, pattern = "_vs_", n = Inf)[2]

    cell_type_colors_sub <- cell_type_colors[c(receiver_cells, sender_cells)]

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

  # Merge all pairs into single L-R list per subtype
  query <- NULL
  for (pair in cell_pairs) {
    df_LR <- readRDS(file.path(italk_dir, paste0(pair, "_italk_input.rds")))
    df_LR$L_R <- paste0(df_LR$receptor, "_", df_LR$ligand)
    query <- rbind(query, df_LR)
  }
  write.csv(query, file.path(subtype_dir, "L_R_list.csv"), row.names = FALSE)
}

# ==============================================================================
# 4. Summarize CytoTalk output across all subtypes
# ==============================================================================

df.cytotalk <- NULL

for (subtype in SUBTYPES) {

  cytotalk_dir <- file.path(CYTOTALK_DIR_BASE, subtype)
  subtype_dir <- file.path(OUTPUT_DIR, subtype)
  italk_dir <- file.path(subtype_dir, "italk")

  cell_pairs <- list.files(file.path(cytotalk_dir, STAGE, "Output"))

  for (pair in cell_pairs) {
    df_LR <- readRDS(file.path(italk_dir, paste0(pair, "_italk_input.rds")))
    df_LR$L_R <- paste0(df_LR$ligand, "_", df_LR$receptor)
    df_LR$L_R_source <- paste0(df_LR$ligand, "_", df_LR$cell_from, "_",
                                df_LR$receptor, "_", df_LR$cell_to)

    # Read FinalNetwork.txt for cross-talk scores
    network_file <- file.path(cytotalk_dir, STAGE, "Output", pair,
                              "FinalNetwork.txt")
    df_network <- read.table(network_file, header = TRUE)
    df_network <- df_network[df_network$is_ct_edge == TRUE, ]
    df_network$node1 <- toupper(df_network$node1)
    df_network$node2 <- toupper(df_network$node2)
    df_network$L_R_source <- paste0(df_network$node1, "_",
                                     df_network$node1_type, "_",
                                     df_network$node2, "_",
                                     df_network$node2_type)

    # Cross-talk score = 1 - cost
    cost <- sapply(df_LR$L_R_source, function(x) {
      df_network[df_network$L_R_source == x, ]$cost
    })
    df_LR$cost <- cost
    df_LR$cross_talk_score <- 1 - df_LR$cost

    # Read PathwayAnalysis.txt for potential and p-values
    pathway_file <- file.path(cytotalk_dir, STAGE, "Output", pair,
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
}

df.cytotalk <- df.cytotalk[order(-df.cytotalk$cross_talk_score), ]
df.cytotalk$log_pval_potential <- -log10(df.cytotalk$pval_potential + 1e-10)
df.cytotalk$source <- df.cytotalk$cell_from
df.cytotalk$target <- df.cytotalk$cell_to

saveRDS(df.cytotalk, file.path(OUTPUT_DIR, "Tumor_TAMs_cytotalk_full.rds"))

# Filter for Tumor -> TAMs direction only
df.cytotalk_sub <- df.cytotalk[
  df.cytotalk$cell_from %in% TUMOR_TYPES &
  df.cytotalk$cell_to %in% TAM_TYPES, ]
df.cytotalk_sub <- df.cytotalk_sub[order(-df.cytotalk_sub$cross_talk_score), ]

saveRDS(df.cytotalk_sub,
        file.path(OUTPUT_DIR, "Tumor_TAMs_cytotalk_sub.rds"))

# ==============================================================================
# 5. Dot plot + interaction count bar plot
# ==============================================================================

df.cytotalk_sub <- as_tibble(df.cytotalk_sub)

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
       filename = file.path(OUTPUT_DIR, "L_R_Tumor_TAMs_cytotalk.pdf"),
       width = 18, height = 12)

# Interaction count bar plot

count_data <- df.cytotalk_sub %>%
  group_by(source, target) %>%
  summarise(n_interactions = n_distinct(L_R), .groups = "drop")

pp_counts <- ggplot(count_data,
                    aes(fill = target, y = n_interactions, x = source)) +
  geom_bar(position = "dodge", stat = "identity") +
  labs(y = "Number of interactions", x = "Tumor Subtype") +
  geom_text(aes(label = n_interactions),
            position = position_dodge(0.9),
            color = "black", vjust = 2, hjust = 0.5) +
  theme_minimal()

ggsave(pp_counts,
       filename = file.path(OUTPUT_DIR, "Interaction_counts_Tumor_TAMs.pdf"),
       width = 12, height = 8)
