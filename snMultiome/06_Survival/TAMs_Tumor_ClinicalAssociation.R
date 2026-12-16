library(Seurat)
library(CytoTalk)
library(ggfortify)
library(stringr)
library(dplyr)
library(tidyr)
library(CellChat)
library(igraph)

BASE_DIR     <- "/path/to/your/"    
SCRIPT_DIR   <- "/path/to/your/Scripts"           
SURVIVAL_DIR <- file.path(BASE_DIR, "../Survival_analysis")
RESULTS_DIR  <- file.path(BASE_DIR, "/ClinicalAssociation")
dir.create(file.path(RESULTS_DIR, "plots"), recursive = TRUE, showWarnings = FALSE)

source(file.path(SCRIPT_DIR, "Utilities", "Supplement_function.R"))

# Define Receiver and Sender cell types
RECEIVER_CELLS <- c("IFIT1_TAMs", "C1QC_TAMs", "MKI67_TAMs", "SPP1_TAMs",
                    "FGFR1_TAMs", "FCN1_TAMs", "CCL4_TAMs")
SENDER_CELLS <- c("ARMS_tumor", "Ewing_tumor", "OS_tumor", "ERMS_tumor", "SS_tumor")

# ==============================================================================
# 1. Load CytoTalk signaling network gene summary
# ==============================================================================

Complete_list <- readRDS(file.path(SCRIPT_DIR,
  "reference_data",
  "Tumor_TAMs_cytotalk_SignalingGenes_summary.rds"))

df.cytotalk_sub <- readRDS(file.path(BASE_DIR,
  "snMultiome/Results/L_R_Interaction/Cytotalk/Tumor_TAMs",
  "Tumor_TAMs_cytotalk_sub.rds"))

# ==============================================================================
# 2. Add CellChat signaling annotation
# ==============================================================================

CellChatDB <- CellChatDB.human
interaction_input <- CellChatDB$interaction

L_R_signaling_summary <- NULL
for (name in names(Complete_list)) {
  Idex <- intersect(
    grep(Complete_list[[name]]$sender_ligand, interaction_input$ligand),
    grep(Complete_list[[name]]$receiver_receptor, interaction_input$receptor)
  )

  if (length(Idex) > 0) {
    L_R_signaling <- interaction_input[Idex, c("interaction_name", "ligand",
                                                "receptor", "pathway_name", "annotation")]
    L_R_signaling$sender <- Complete_list[[name]]$sender_cell
    L_R_signaling$receiver <- Complete_list[[name]]$receiver_cell
    L_R_signaling$receptor <- Complete_list[[name]]$receiver_receptor
    L_R_signaling$key <- name
    rownames(L_R_signaling) <- NULL
    L_R_signaling_summary <- rbind(L_R_signaling_summary, L_R_signaling)
  } else {
    df <- data.frame(
      interaction_name = paste0(Complete_list[[name]]$sender_ligand, "_",
                                Complete_list[[name]]$receiver_receptor),
      ligand = Complete_list[[name]]$sender_ligand,
      receptor = Complete_list[[name]]$receiver_receptor,
      pathway_name = "NULL",
      annotation = "NULL",
      sender = Complete_list[[name]]$sender_cell,
      receiver = Complete_list[[name]]$receiver_cell,
      key = name
    )
    L_R_signaling_summary <- rbind(L_R_signaling_summary, df)
  }
}

L_R_signaling_summary$L_Sender_R_Receiver <- paste0(
  L_R_signaling_summary$ligand, "_", L_R_signaling_summary$sender, "_",
  L_R_signaling_summary$receptor, "_", L_R_signaling_summary$receiver)

saveRDS(L_R_signaling_summary,
        file.path(RESULTS_DIR, "CytoTalk_CellChat_annotation.rds"))

# ==============================================================================
# 3. Survival analysis
# ==============================================================================

# Load bulk cohorts
bulk.rna.object.umap20_OS <- readRDS(file.path(SURVIVAL_DIR,
  "data/bulk_OS.rds"))
bulk.rna.object.umap20_Ewing <- readRDS(file.path(SURVIVAL_DIR,
  "data/bulk_EWS.rds"))
bulk.rna.object.umap20_RMS <- readRDS(file.path(SURVIVAL_DIR,
  "data/bulk_RMS.rds"))

bulk.rna.object.umap20_SS <- readRDS(file.path(SURVIVAL_DIR,
                                               "data/bulk_SS.rds"))
# SS MFS preprocessing
bulk.rna.object.umap20_SS <- UpdateSeuratObject(bulk.rna.object.umap20_SS)
bulk.rna.object.umap20_SS[["RNA"]] <- as(bulk.rna.object.umap20_SS[["RNA"]], "Assay")
bulk.rna.object.umap20_SS$status.MFS <- ifelse(
  bulk.rna.object.umap20_SS$Metastasis_status == "yes", 1, 0)
bulk.rna.object.umap20_SS$mfs_month <- as.numeric(
  bulk.rna.object.umap20_SS$os_time) * 12
bulk.rna.object.umap20_SS$Age <- as.factor(bulk.rna.object.umap20_SS$Age)

# Analysis parameters
use_median <- TRUE
co_variate <- TRUE
x_pos <- 200

# Map sender cell type to bulk cohort
get_bulk_object <- function(sender_cell) {
  switch(sender_cell,
    "SS_tumor" = bulk.rna.object.umap20_SS,
    "Ewing_tumor" = bulk.rna.object.umap20_Ewing,
    "OS_tumor" = bulk.rna.object.umap20_OS,
    "ARMS_tumor" = bulk.rna.object.umap20_RMS,
    "ERMS_tumor" = bulk.rna.object.umap20_RMS,
    NULL
  )
}

Names <- unique(names(Complete_list))

# Result collectors
Sender_list <- NULL
Receiver_list <- NULL
L_R_list <- NULL
L_R_Receiver <- NULL
L_Sender_R_Receiver <- NULL
Pvalue_list <- NULL
HR_list <- NULL
Signatures_Genes <- NULL

for (name in Names) {
  gene_list <- unique(c(
    Complete_list[[name]]$sender_ligand,
    Complete_list[[name]]$receiver_receptor,
    Complete_list[[name]]$receiver_gene,
    Complete_list[[name]]$sender_gene
  ))

  if (length(gene_list) < 2) {
    Pvalue_list <- c(Pvalue_list, 1)
    HR_list <- c(HR_list, 1)
    Sender_list <- c(Sender_list, Complete_list[[name]]$sender_cell)
    Receiver_list <- c(Receiver_list, Complete_list[[name]]$receiver_cell)
    L_R_list <- c(L_R_list, paste0(Complete_list[[name]]$sender_ligand, "_",
                                    Complete_list[[name]]$receiver_receptor))
    L_R_Receiver <- c(L_R_Receiver, paste0(Complete_list[[name]]$sender_ligand, "_",
                                            Complete_list[[name]]$receiver_receptor, "_",
                                            Complete_list[[name]]$receiver_cell))
    L_Sender_R_Receiver <- c(L_Sender_R_Receiver, paste0(
      Complete_list[[name]]$sender_ligand, "_",
      Complete_list[[name]]$sender_cell, "_",
      Complete_list[[name]]$receiver_receptor, "_",
      Complete_list[[name]]$receiver_cell))
    Signatures_Genes <- c(Signatures_Genes, toString(gene_list))
    next
  }

  score.name <- name
  sender_cell <- Complete_list[[name]]$sender_cell
  geneSets <- list()
  geneSets[[score.name]] <- gene_list

  bulk_obj <- get_bulk_object(sender_cell)
  if (is.null(bulk_obj)) {
    Pvalue_list <- c(Pvalue_list, 1)
    HR_list <- c(HR_list, 1)
  } else {
    bulk_obj <- AddModuleScore(bulk_obj,
                               features = list(geneSets[[score.name]]),
                               name = score.name)

    score.name_col <- paste0(score.name, "1")

    plot.list <- do.survival.given.gene.set_Covariates_Final(
      score.name = score.name_col,
      seurat.object = bulk_obj,
      seurat.obj.name = sender_cell,
      lower.limit = 0,
      Title_label = "Time(Month)",
      x_pos = x_pos,
      metrics = "ModuleScore",
      co_variate = co_variate,
      use_median = use_median,
      use_kmean = FALSE,
      use_75percentile = FALSE
    )

    Pvalue_list <- c(Pvalue_list, plot.list[[2]])
    HR_list <- c(HR_list, plot.list[[3]])

    # Save significant plots
    if (!is.na(plot.list[[2]]) && !is.na(plot.list[[3]])) {
      if (plot.list[[4]] > 1 && plot.list[[2]] < 0.05) {
        to.save <- cowplot::plot_grid(plot.list[[1]])
        ggsave(to.save,
               filename = paste0("Cytotalk.AUC_", score.name, "_", sender_cell, ".pdf"),
               device = "pdf", width = 20, height = 12,
               path = file.path(RESULTS_DIR, "plots"))
      }
    }
  }

  Sender_list <- c(Sender_list, sender_cell)
  Receiver_list <- c(Receiver_list, Complete_list[[name]]$receiver_cell)
  L_R_list <- c(L_R_list, paste0(Complete_list[[name]]$sender_ligand, "_",
                                  Complete_list[[name]]$receiver_receptor))
  L_R_Receiver <- c(L_R_Receiver, paste0(Complete_list[[name]]$sender_ligand, "_",
                                          Complete_list[[name]]$receiver_receptor, "_",
                                          Complete_list[[name]]$receiver_cell))
  L_Sender_R_Receiver <- c(L_Sender_R_Receiver, paste0(
    Complete_list[[name]]$sender_ligand, "_",
    Complete_list[[name]]$sender_cell, "_",
    Complete_list[[name]]$receiver_receptor, "_",
    Complete_list[[name]]$receiver_cell))
  Signatures_Genes <- c(Signatures_Genes, toString(gene_list))
}

# ==============================================================================
# 4. Summarize survival results
# ==============================================================================

df_survival_summary <- data.frame(
  Sender = Sender_list,
  Receiver = Receiver_list,
  L_R = L_R_list,
  L_R_Receiver = L_R_Receiver,
  L_Sender_R_Receiver = L_Sender_R_Receiver,
  Signatures_ALL = Signatures_Genes,
  Pvalues_cox_ModuleScore_allGene = Pvalue_list,
  HR_cox_ModuleScore_allGene = HR_list
)

df_survival_summary <- df_survival_summary[order(df_survival_summary$Pvalues_cox_ModuleScore_allGene), ]

write.csv(df_survival_summary,
          file.path(RESULTS_DIR, "SurvivalAnalysis_Tumor_TAMs.csv"),
          row.names = FALSE)
saveRDS(df_survival_summary,
        file.path(RESULTS_DIR, "SurvivalAnalysis_Tumor_TAMs.rds"))

# ==============================================================================
# 5. Combine with method overlap information
# ==============================================================================

df.cytotalk_sub$L_R_Receiver <- paste0(df.cytotalk_sub$ligand, "_",
                                       df.cytotalk_sub$receptor, "_",
                                       df.cytotalk_sub$target)

df.cytotalk_sub_filtered <- df.cytotalk_sub[
  df.cytotalk_sub$L_R_source %in% df_survival_summary$L_Sender_R_Receiver, ]

df.cytotalk_sub_group <- df.cytotalk_sub_filtered %>%
  group_by(L_R_Receiver) %>%
  summarise(
    L_R = paste0(unique(ligand), "_", unique(receptor)),
    Target = toString(unique(target)),
    Subtype = toString(unique(source)),
    Overlap_number = length(unique(source)),
    Cross_talk_score = mean(cross_talk_score),
    Pval_potential = mean(pval_potential),
    Cell_from_mean_exprs = mean(cell_from_mean_exprs),
    Cell_to_mean_exprs = mean(cell_to_mean_exprs),
    L_R_source = toString(unique(L_R_source))
  )

# Add subtype-specific survival p-values
df.cytotalk_sub_group <- as.data.frame(df.cytotalk_sub_group)
for (subtype in c("ARMS", "ERMS", "Ewing", "OS", "SS")) {
  col_name <- paste0("Pvalues_survival_", subtype, "_allGene")
  df.cytotalk_sub_group[[col_name]] <- NA

  sender_name <- paste0(subtype, "_tumor")
  for (i in seq_len(nrow(df.cytotalk_sub_group))) {
    lr_recv <- df.cytotalk_sub_group$L_R_Receiver[i]
    match_rows <- df_survival_summary[df_survival_summary$Sender == sender_name &
                                      df_survival_summary$L_R_Receiver == lr_recv, ]
    if (nrow(match_rows) > 0) {
      df.cytotalk_sub_group[[col_name]][i] <- match_rows$Pvalues_cox_ModuleScore_allGene[1]
    }
  }
}

df.cytotalk_sub_group <- df.cytotalk_sub_group[order(-df.cytotalk_sub_group$Overlap_number), ]

saveRDS(df.cytotalk_sub_group,
        file.path(RESULTS_DIR, "Tumor_TAMs_CytoTalk_summary_with_clinical.rds"))
write.csv(df.cytotalk_sub_group,
          file.path(RESULTS_DIR, "Tumor_TAMs_CytoTalk_summary_with_clinical.csv"),
          row.names = FALSE)
