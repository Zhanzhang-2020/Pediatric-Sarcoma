library(Seurat)
library(data.table)
library(survival)
library(ggfortify)
library(ggplot2)
library(dplyr)
library(cowplot)
library(magrittr)

## --------------------------------------------------------------------------
## 1.Paths to be defined
## --------------------------------------------------------------------------
SCRIPT_DIR <- "/path/to/your/Scripts"   
OUTPUT_DIR <- "/path/to/your/output_dir"

source(file.path(SCRIPT_DIR, "Utilities", "Supplement_function.R"))

## --------------------------------------------------------------------------
## 2. Select subtype ("RMS", "OS", "EWS", or "SS")
## --------------------------------------------------------------------------
SUBTYPE <- "RMS"

## --------------------------------------------------------------------------
## 3. Subtype-specific configuration
## --------------------------------------------------------------------------
## Bulk cohort objects (with clinical metadata)
BULK_PATHS <- list(
  RMS = "/path/to/your/bulk_RMS.rds",
  OS  = "/path/to/your/bulk_OS.rds",
  EWS = "/path/to/your/bulk_EWS.rds",
  SS  = "/path/to/your/bulk_SS.rds"
)

## DEG files
DEG_PATHS <- list(
  RMS = "/path/to/your/DEGs/RMS_DEGs.rds",
  OS  = "/path/to/your/DEGs/OS_DEGs.rds",
  EWS = "/path/to/your/DEGs/EWS_DEGs.rds",
  SS  = "/path/to/your/DEGs/SS_DEGs.rds"
)

subtype_config <- list(
  RMS = list(sender_cell = "RMS_tumor", x_pos = 200),
  OS  = list(sender_cell = "OS_tumor",   x_pos = 200),
  EWS = list(sender_cell = "Ewing_tumor", x_pos = 200),
  SS  = list(sender_cell = "SS_tumor",   x_pos = 100)
)

## --------------------------------------------------------------------------
## 4. Common parameters
## --------------------------------------------------------------------------
LOG2FC_THRESH      <- 0.75
PCT1_THRESH        <- 0.1
MIN_GENES          <- 5
USE_75PERCENTILE   <- TRUE
CO_VARIATE         <- TRUE

## --------------------------------------------------------------------------
## 5. Load bulk cohort
## --------------------------------------------------------------------------
config <- subtype_config[[SUBTYPE]]
bulk_obj <- readRDS(BULK_PATHS[[SUBTYPE]])

if (SUBTYPE == "SS") {
  bulk_obj <- UpdateSeuratObject(bulk_obj)
  bulk_obj[["RNA"]] <- as(bulk_obj[["RNA"]], "Assay")

  # Create MFS endpoint variables
  bulk_obj$status.MFS <- ifelse(bulk_obj$Metastasis_status == "yes", 1, 0)
  bulk_obj$mfs_month  <- as.numeric(bulk_obj$os_time) * 12
  bulk_obj$Age        <- as.factor(bulk_obj$Age)
}

## --------------------------------------------------------------------------
## 6. Load and filter DEGs
## --------------------------------------------------------------------------
degs <- readRDS(DEG_PATHS[[SUBTYPE]])
degs <- degs[degs$pct.1 > PCT1_THRESH, ]
degs <- degs[degs$avg_log2FC > LOG2FC_THRESH, ]

geneSets     <- split(degs$gene, degs$cluster)
tumor_states <- names(geneSets)

## --------------------------------------------------------------------------
## 7. Survival analysis loop
## --------------------------------------------------------------------------
surv_dir <- file.path(OUTPUT_DIR, SUBTYPE)
dir.create(surv_dir, recursive = TRUE, showWarnings = FALSE)

Pvalue_list    <- c()
HR_list        <- c()
score_name_list <- c()

for (state_name in tumor_states) {
  genes <- geneSets[[state_name]]

  if (length(genes) < MIN_GENES) {
    Pvalue_list     <- c(Pvalue_list, NA)
    HR_list         <- c(HR_list, NA)
    score_name_list <- c(score_name_list, state_name)
    next
  }

  genes_in_bulk <- intersect(genes, rownames(bulk_obj))
  if (length(genes_in_bulk) < MIN_GENES) {
    Pvalue_list     <- c(Pvalue_list, NA)
    HR_list         <- c(HR_list, NA)
    score_name_list <- c(score_name_list, state_name)
    next
  }

  bulk_sub <- AddModuleScore(bulk_obj, features = list(genes),
                             name = state_name)
  score_col <- paste0(state_name, "1")

  result <- tryCatch({
    do.survival.given.gene.set_Covariates_Final(
      score.name       = score_col,
      seurat.object    = bulk_sub,
      seurat.obj.name  = config$sender_cell,
      lower.limit      = 0,
      Title_label      = "Time(Month)",
      x_pos            = config$x_pos,
      metrics          = "ModuleScore",
      co_variate       = CO_VARIATE,
      use_median       = FALSE,
      use_kmean        = FALSE,
      use_75percentile = USE_75PERCENTILE
    )
  }, error = function(e) NULL)

  if (!is.null(result)) {
    p.val <- result[[2]]
    HR    <- result[[3]]

    Pvalue_list     <- c(Pvalue_list, p.val)
    HR_list         <- c(HR_list, HR)
    score_name_list <- c(score_name_list, state_name)

    if (!is.na(p.val) && !is.na(HR)) {
      plot_file <- file.path(surv_dir,
        paste0(config$sender_cell, "_ClinicalAssociation_", score_col, ".pdf"))
      ggsave(cowplot::plot_grid(result[[1]]),
             filename = plot_file, device = "pdf", width = 20, height = 12)
    }
  } else {
    Pvalue_list     <- c(Pvalue_list, NA)
    HR_list         <- c(HR_list, NA)
    score_name_list <- c(score_name_list, state_name)
  }
}

## --------------------------------------------------------------------------
## 8. Save summary table
## --------------------------------------------------------------------------
df_results <- data.frame(
  names    = score_name_list,
  P_values = Pvalue_list,
  HR_value = HR_list
)
df_results <- df_results[order(df_results$P_values), ]

write.csv(df_results,
          file = file.path(surv_dir, paste0("ClinicalAssociation_Malignant.csv")),
          row.names = FALSE)
saveRDS(df_results,
        file = file.path(surv_dir, paste0("ClinicalAssociation_Malignant.rds")))






