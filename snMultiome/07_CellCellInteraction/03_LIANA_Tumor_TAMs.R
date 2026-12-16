library(Biobase)
library(liana)
library(Seurat)
library(data.table)
library(dplyr)
library(patchwork)
library(tidyverse)
library(magrittr)

BASE_DIR   <- "/path/to/your/"
OUTPUT_DIR <- file.path(BASE_DIR, "snMultiome/Results/L_R_Interaction/LIANA/Tumor_TAMs")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

ANNOTATION_COL <- "Ctype.all"
SUBTYPE_COL    <- "subtype"

# Cell type definitions
TUMOR_TYPES  <- c("ARMS_tumor", "ERMS_tumor", "Ewing_tumor",
                   "OS_tumor", "SS_tumor")
TAM_SUBTYPES <- c("C1QC_TAMs", "FGFR1_TAMs", "FCN1_TAMs", "IFIT1_TAMs",
                   "SPP1_TAMs", "MKI67_TAMs", "CCL4_TAMs")

LIANA_METHODS <- c("cellphonedb", "sca", "logfc", "connectome", "natmi")
RANK_CUTOFF   <- 0.01

# ==============================================================================
# 1. Load Seurat object (snRNA input)
# ==============================================================================

seurat_obj <- readRDS(file.path(BASE_DIR,
  "snMultiome/SeuratObj",
  "RNA_integrated_sarcoma.rds"))

SUBTYPES <- unique(seurat_obj[[SUBTYPE_COL]][, 1])

# ==============================================================================
# 2. Run LIANA per subtype
# ==============================================================================

for (subtype in SUBTYPES) {

  Idents(seurat_obj) <- SUBTYPE_COL
  seurat_sub <- subset(seurat_obj, idents = subtype)

  liana_results <- liana_wrap(
    seurat_sub,
    idents_col = ANNOTATION_COL,
    resource   = "Consensus",
    method     = LIANA_METHODS
  )

  saveRDS(liana_results, file.path(OUTPUT_DIR,
    paste0("Liana_", subtype, "_output_diffmethods5.rds")))
}

# ==============================================================================
# 3. Process per subtype: aggregate, filter Tumor -> TAMs, summarize
# ==============================================================================

df.liana_all <- NULL

for (subtype in SUBTYPES) {

  df.liana <- readRDS(file.path(OUTPUT_DIR,
    paste0("Liana_", subtype, "_output_diffmethods5.rds")))

  # Aggregate across methods
  df.liana <- liana_aggregate(df.liana)

  # Filter for Tumor -> TAMs direction
  df.liana <- df.liana[df.liana$source %in% TUMOR_TYPES &
                        df.liana$target %in% TAM_SUBTYPES, ]

  df.liana <- as.data.frame(df.liana)
  df.liana <- mutate(df.liana,
    log_aggregate_rank = -log10(aggregate_rank + 1e-10))

  # Filter for significant interactions
  df.liana <- df.liana %>%
    dplyr::filter(aggregate_rank <= RANK_CUTOFF)

  # Decomplexify ligand/receptor names
  df.liana <- decomplexify(df.liana,
    columns = c("receptor.complex", "ligand.complex"))

  # Create unique interaction identifier
  df.liana$L_R_source <- paste0(df.liana$ligand.complex, "_",
                                 df.liana$source, "_",
                                 df.liana$receptor.complex, "_",
                                 df.liana$target)

  # Aggregate by L_R_source
  df.liana_processed <- df.liana %>%
    group_by(L_R_source) %>%
    summarise(
      source                = toString(unique(source)),
      target                = toString(unique(target)),
      ligand.complex        = toString(unique(ligand.complex)),
      receptor.complex      = toString(unique(receptor.complex)),
      aggregate_rank        = mean(aggregate_rank),
      mean_rank             = mean(mean_rank),
      cellphonedb.pvalue    = mean(cellphonedb.pvalue),
      cellphonedb.rank      = mean(cellphonedb.rank),
      sca.LRscore           = mean(sca.LRscore),
      sca.rank              = mean(sca.rank),
      logfc.logfc_comb      = mean(logfc.logfc_comb),
      logfc.rank            = mean(logfc.rank),
      connectome.weight_sc  = mean(connectome.weight_sc),
      connectome.rank       = mean(connectome.rank),
      natmi.edge_specificity = mean(natmi.edge_specificity),
      natmi.rank            = mean(natmi.rank)
    )

  df.liana_processed <- mutate(df.liana_processed,
    log_aggregate_rank = -log10(aggregate_rank + 1e-10))
  df.liana_processed <- df.liana_processed[
    order(-df.liana_processed$log_aggregate_rank,
          -df.liana_processed$sca.LRscore), ]
  df.liana_processed$L_R <- paste0(df.liana_processed$ligand.complex, "_",
                                    df.liana_processed$receptor.complex)

  saveRDS(df.liana_processed, file.path(OUTPUT_DIR,
    paste0("Liana_", subtype, "_processed.rds")))

  df.liana_all <- rbind(df.liana_all, df.liana_processed)
}

# ==============================================================================
# 4. Save combined all-subtype results
# ==============================================================================

saveRDS(df.liana_all, file.path(OUTPUT_DIR,
  "Liana_AllSubtypes_processed.rds"))

