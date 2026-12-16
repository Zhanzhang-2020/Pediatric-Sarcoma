library(Seurat)
library(CellChat)
library(patchwork)
library(dplyr)
library(tidyverse)
library(magrittr)
library(ggplot2)
library(grid)
library(stringr)
library(liana)

BASE_DIR   <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"
OUTPUT_DIR <- file.path(BASE_DIR, "snMultiome/Results/L_R_Interaction/CellChat/Tumor_TAMs")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(SCRIPT_DIR, "Utilities", "SubsetCellchat_modified.R"))
source(file.path(SCRIPT_DIR, "Utilities", "liana_dotplot_2.R"))

TUMOR_TYPES  <- c("ARMS_tumor", "ERMS_tumor", "Ewing_tumor",
                   "OS_tumor", "SS_tumor")
TAM_SUBTYPES <- c("C1QC_TAMs", "FGFR1_TAMs", "FCN1_TAMs", "IFIT1_TAMs",
                   "SPP1_TAMs", "MKI67_TAMs", "CCL4_TAMs")

ANNOTATION_COL <- "Ctype.all"
SUBTYPE_COL    <- "subtype"

# ==============================================================================
# 1. Load Seurat object
# ==============================================================================

seurat_obj <- readRDS(file.path(BASE_DIR,
  "snMultiome/SeuratObj",
  "RNA_integrated_sarcoma.rds"))

SUBTYPES <- unique(seurat_obj[[SUBTYPE_COL]][, 1])

# ==============================================================================
# 2. Run CellChat per subtype
# ==============================================================================

for (subtype in SUBTYPES) {

  # Subset to this subtype
  Idents(seurat_obj) <- SUBTYPE_COL
  seurat_sub <- subset(seurat_obj, idents = subtype)

  # Create CellChat object
  data.input <- GetAssayData(seurat_sub, assay = "RNA", slot = "data")
  Idents(seurat_sub) <- ANNOTATION_COL
  labels <- Idents(seurat_sub)
  meta <- data.frame(group = labels, row.names = names(labels))
  colnames(meta) <- ANNOTATION_COL

  cellchat <- createCellChat(object = data.input, meta = meta,
                              group.by = ANNOTATION_COL)

  # Set CellChat database
  CellChatDB <- CellChatDB.human
  CellChatDB.use <- subsetDB(CellChatDB,
    search = c("Secreted Signaling", "Cell-Cell Contact"))
  cellchat@DB <- CellChatDB.use

  # Run CellChat pipeline
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)

  cellchat <- computeCommunProb(cellchat, type = "truncatedMean",
                                 trim = 0.1, raw.use = TRUE)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)

  saveRDS(cellchat, file.path(OUTPUT_DIR,
    paste0("cellchat_", subtype, ".rds")))
}

# ==============================================================================
# 3. Extract Tumor -> TAMs interactions per subtype
# ==============================================================================

for (subtype in SUBTYPES) {

  cellchat <- readRDS(file.path(OUTPUT_DIR,
    paste0("cellchat_", subtype, ".rds")))

  df.cellchat <- subsetCommunication(cellchat,
    sources.use = TUMOR_TYPES,
    targets.use = TAM_SUBTYPES)
  df.cellchat <- as.data.frame(df.cellchat)
  df.cellchat <- decomplexify(df.cellchat, columns = c("ligand", "receptor"))

  # Create unique interaction identifier
  df.cellchat$L_R_source <- paste0(df.cellchat$ligand, "_",
                                    df.cellchat$source, "_",
                                    df.cellchat$receptor, "_",
                                    df.cellchat$target)

  # Aggregate by L_R_source
  df.cellchat_processed <- df.cellchat %>%
    group_by(L_R_source) %>%
    summarise(
      source       = toString(unique(source)),
      target       = toString(unique(target)),
      ligand       = toString(unique(ligand)),
      receptor     = toString(unique(receptor)),
      prob         = mean(prob),
      pval         = mean(pval),
      pathway_name = toString(unique(pathway_name)),
      annotation   = toString(unique(annotation)),
      evidence     = toString(unique(evidence))
    )

  df.cellchat_processed <- df.cellchat_processed[
    order(-df.cellchat_processed$prob), ]
  df.cellchat_processed$L_R <- paste0(df.cellchat_processed$ligand, "_",
                                       df.cellchat_processed$receptor)
  df.cellchat_processed$specificity <- -log10(
    df.cellchat_processed$pval + 1e-10)

  saveRDS(df.cellchat_processed, file.path(OUTPUT_DIR,
    paste0("cellchat_", subtype, "_processed.rds")))
}

# ==============================================================================
# 4. Merge all subtypes into combined table
# ==============================================================================

df.cellchat_all <- NULL
for (subtype in SUBTYPES) {
  df.cellchat_sub <- readRDS(file.path(OUTPUT_DIR,
    paste0("cellchat_", subtype, "_processed.rds")))
  df.cellchat_all <- rbind(df.cellchat_all, df.cellchat_sub)
}

saveRDS(df.cellchat_all, file.path(OUTPUT_DIR,
  "cellchat_AllSubtypes_processed.rds"))

# ==============================================================================
# 5. Visualization
# ==============================================================================

for (subtype in SUBTYPES) {

  cellchat <- readRDS(file.path(OUTPUT_DIR,
    paste0("cellchat_", subtype, ".rds")))

  # Define target cell types for this subtype
  tumor_type <- paste0(subtype, "_tumor")
  target_types <- c(tumor_type, TAM_SUBTYPES)

  # Subset CellChat object
  cellchat_sub <- subsetCellChat_modified(cellchat, idents.use = target_types)

  for (cell in target_types) {
    cellchat_sub@net$prob[cell, cell, ]  <- 0
    cellchat_sub@netP$prob[cell, cell, ] <- 0
  }

  df.net <- subsetCommunication(cellchat_sub,
    sources.use = target_types,
    targets.use = target_types)
  df.net <- df.net[order(-df.net$prob, df.net$pval), ]
  pairLR.use <- data.frame(
    interaction_name = as.character(df.net$interaction_name[1:min(50, nrow(df.net))])
  )

  df.cellchat_processed <- readRDS(file.path(OUTPUT_DIR,
    paste0("cellchat_", subtype, "_processed.rds")))

  pp_dot <- liana_dotplot_modified(
    df.cellchat_processed,
    source_groups = unique(df.cellchat_processed$source),
    target_groups = unique(df.cellchat_processed$target),
    specificity   = "specificity",
    magnitude     = "prob",
    show_complex  = FALSE,
    size.label    = "Interaction Specificity\n(-log10 p-value)",
    colour.label  = "Interaction probability",
    ntop = 50, size_range = c(1, 5),
    x_axis_size = 15, y_axis_size = 15, Subset_size = 12, angle_x = 45
  )
  ggsave(pp_dot,
         filename = file.path(OUTPUT_DIR,
           paste0("cellchat_dotplot_", subtype, ".pdf")),
         width = 15, height = 12)
}
