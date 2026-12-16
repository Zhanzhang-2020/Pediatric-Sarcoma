library(Seurat)
library(CellChat)
library(patchwork)
library(dplyr)
library(tidyverse)
library(magrittr)
library(ggplot2)
library(grid)
library(liana)

BASE_DIR   <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"            
OUTPUT_DIR <- file.path(BASE_DIR, "snMultiome/Results/L_R_Interaction/CellChat")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(SCRIPT_DIR, "Utilities", "SubsetCellchat_modified.R"))
source(file.path(SCRIPT_DIR, "Utilities", "liana_dotplot_2.R"))

# -- Define cell types --
TAM_SUBTYPES <- c("C1QC_TAMs", "FGFR1_TAMs", "FCN1_TAMs", "IFIT1_TAMs",
                  "SPP1_TAMs", "MKI67_TAMs", "CCL4_TAMs")
TNK_CELLS <- c("CD8+T", "CD4+T", "NK_cells")
ANNOTATION_COL <- "Ctype.all"

# ==============================================================================
# 1. Load Seurat object and create CellChat object
# ==============================================================================

seurat_obj <- readRDS(file.path(BASE_DIR,
  "snMultiome/SeuratObj",
  "RNA_integrated_sarcoma.rds"))

print(table(seurat_obj[[ANNOTATION_COL]]))

data.input <- GetAssayData(seurat_obj, assay = "RNA", slot = "data")
Idents(seurat_obj) <- ANNOTATION_COL

labels <- Idents(seurat_obj)
meta <- data.frame(group = labels, row.names = names(labels))
colnames(meta) <- ANNOTATION_COL

cellchat <- createCellChat(object = data.input, meta = meta, group.by = ANNOTATION_COL)

# ==============================================================================
# 2. Set up CellChat database
# ==============================================================================

CellChatDB <- CellChatDB.human
CellChatDB.use <- subsetDB(CellChatDB, search = c("Secreted Signaling", "Cell-Cell Contact"))
cellchat@DB <- CellChatDB.use

# ==============================================================================
# 3. Run CellChat analysis
# ==============================================================================

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# Compute communication probability using triMean
cellchat <- computeCommunProb(cellchat, type = "triMean", raw.use = TRUE)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

saveRDS(cellchat, file = file.path(OUTPUT_DIR,
  "Cellchat_Results.rds"))

# ==============================================================================
# 4. Extract TAMs -> T/NK interactions
# ==============================================================================

df.cellchat <- subsetCommunication(cellchat,
                                   sources.use = TAM_SUBTYPES,
                                   targets.use = TNK_CELLS)
df.cellchat <- as.data.frame(df.cellchat)
df.cellchat <- decomplexify(df.cellchat, columns = c("ligand", "receptor"))

# Create unique interaction identifier
df.cellchat$L_R_source <- paste0(df.cellchat$ligand, "_", df.cellchat$source,
                                 "_", df.cellchat$receptor, "_", df.cellchat$target)

# Aggregate by L_R_source
df.cellchat_summary <- df.cellchat %>%
  group_by(L_R_source) %>%
  summarise(
    source = toString(unique(source)),
    target = toString(unique(target)),
    ligand = toString(unique(ligand)),
    receptor = toString(unique(receptor)),
    prob = mean(prob),
    pval = mean(pval),
    pathway_name = toString(unique(pathway_name)),
    annotation = toString(unique(annotation)),
    evidence = toString(unique(evidence))
  )

df.cellchat_summary <- df.cellchat_summary[order(-df.cellchat_summary$prob), ]
df.cellchat_summary$L_R <- paste0(df.cellchat_summary$ligand, "_", df.cellchat_summary$receptor)

# Filter for significant interactions (p < 0.05)
df.cellchat_summary <- df.cellchat_summary[df.cellchat_summary$pval < 0.05, ]
df.cellchat_summary$specificity <- -log10(df.cellchat_summary$pval + 1e-10)

# ==============================================================================
# 5. Visualization -- Dot plots
# ==============================================================================

pp1 <- liana_dotplot_modified(
  df.cellchat_summary,
  source_groups = c("C1QC_TAMs", "SPP1_TAMs"),
  target_groups = TNK_CELLS,
  specificity = "specificity",
  magnitude = "prob",
  show_complex = FALSE,
  size.label = "Interaction Specificity\n(-log10 p-value)",
  colour.label = "Interaction probability",
  ntop = 50,
  size_range = c(1, 5),
  x_axis_size = 15,
  y_axis_size = 15,
  Subset_size = 12,
  angle_x = 45
)
ggsave(pp1,
       filename = file.path(OUTPUT_DIR,
         "cellchat_TAMs_TNK_C1QC_SPP1_triMean.pdf"),
       width = 15, height = 12)

pp2 <- liana_dotplot_modified(
  df.cellchat_summary,
  source_groups = TAM_SUBTYPES,
  target_groups = TNK_CELLS,
  specificity = "specificity",
  magnitude = "prob",
  show_complex = FALSE,
  size.label = "Interaction Specificity\n(-log10 p-value)",
  colour.label = "Interaction probability",
  ntop = 50,
  size_range = c(1, 5),
  x_axis_size = 15,
  y_axis_size = 15,
  Subset_size = 12,
  angle_x = 45
)
ggsave(pp2,
       filename = file.path(OUTPUT_DIR,
         "cellchat_TAMs_TNK_allTAMs_triMean.pdf"),
       width = 15, height = 12)

# ==============================================================================
# 6. Save results
# ==============================================================================

write.csv(df.cellchat_summary,
          file.path(OUTPUT_DIR, "TAMs_T_NK_cellchat.csv"),
          row.names = FALSE)

saveRDS(df.cellchat_summary,
        file.path(OUTPUT_DIR, "cellchat_TAMs_T_NK.rds"))

