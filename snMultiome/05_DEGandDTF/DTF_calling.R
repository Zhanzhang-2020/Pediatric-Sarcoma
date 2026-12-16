library(Seurat)
library(Signac)
library(data.table)
library(magrittr)
library(dplyr)

BASE_DIR    <- "/path/to/your/snMultiome"
SCRIPT_DIR  <- "/path/to/your/Scripts"  
OUTPUT_DIR  <- "/path/to/your/output_dir" # directory for DTF results

source(file.path(SCRIPT_DIR, "Utilities", "scDataAnalysis_Utilities.R"))

## --------------------------------------------------------------------------
## 1. Load TAMs multiome object
## --------------------------------------------------------------------------
TAMs_multiome <- readRDS(file = file.path(
  BASE_DIR,
  "SeuratObj",
  "(RNA+ATAC)_TAMs_sarcoma_integrated.rds"
))

IDENT_COL <- "Ctype.TAMs"
Idents(TAMs_multiome) <- IDENT_COL

## --------------------------------------------------------------------------
## 2. Prepare cluster information
## --------------------------------------------------------------------------
clusters <- data.table(TAMs_multiome@meta.data, keep.rownames = TRUE)
clusters <- subset(clusters, select = c("rn", IDENT_COL))
names(clusters) <- c("barcode", "cluster")

## --------------------------------------------------------------------------
## 3. Run differential motif enrichment (ChromVAR scale.data)
##    - Wilcoxon one-vs-rest test on ChromVAR z-scores
## --------------------------------------------------------------------------
dTF <- runDiffMotifEnrich(
  mtx_score         = TAMs_multiome@assays$ChromVAR@scale.data,
  clusters          = clusters,
  topn              = 300,
  fdr               = 0.2,
  max_cell_per_clust = 500,
  test.mode         = "one-rest"
)

## --------------------------------------------------------------------------
## 4. Filter by RNA expression (>=10% cells per TAM subtype)
## --------------------------------------------------------------------------
Dtf_filtered <- NULL

for (cluster in unique(TAMs_multiome[[IDENT_COL, drop = TRUE]])) {
  Idents(TAMs_multiome) <- IDENT_COL
  seurat_sub <- subset(TAMs_multiome, idents = cluster)

  mtx_rna  <- seurat_sub@assays$RNA@counts
  rs       <- rowSums(mtx_rna > 0)
  cell_num <- ncol(seurat_sub)

  tfs_in_cluster <- dTF[dTF$cluster1 == cluster, ]$feature
  # Keep TFs expressed in >=10% of cells
  tfs_in_cluster <- setdiff(tfs_in_cluster, names(which(rs < 0.1 * cell_num)))
  tfs_in_cluster <- tfs_in_cluster[!is.na(tfs_in_cluster)]

  Dtf_sub <- dTF[dTF$cluster1 == cluster & dTF$feature %in% tfs_in_cluster, ]
  Dtf_filtered <- rbind(Dtf_filtered, Dtf_sub)
}

Dtf_filtered <- Dtf_filtered[order(Dtf_filtered$cluster1, Dtf_filtered$pv_adjust), ]

## --------------------------------------------------------------------------
## 5. Remove non-standard gene names
## --------------------------------------------------------------------------
Dtf_filtered <- Dtf_filtered[!grepl("AL\\d+",   Dtf_filtered$feature), ]
Dtf_filtered <- Dtf_filtered[!grepl("CR\\d+",   Dtf_filtered$feature), ]
Dtf_filtered <- Dtf_filtered[!grepl("AC0\\d+",  Dtf_filtered$feature), ]
Dtf_filtered <- Dtf_filtered[!grepl("ENSG\\d+", Dtf_filtered$feature), ]
Dtf_filtered <- Dtf_filtered[!grepl("ENS",      Dtf_filtered$feature), ]

Dtf_filtered$Key <- paste0(Dtf_filtered$feature, "-", Dtf_filtered$cluster1)

de.marker_overlap <- Dtf_filtered %>%
  group_by(feature) %>%
  summarise(
    Cluster     = toString(unique(cluster1)),
    num_cluster = length(unique(cluster1))
  )

dTF_final <- Dtf_filtered %>%
  left_join(de.marker_overlap %>% select(feature, num_cluster), by = "feature")

dTF_final <- dTF_final[dTF_final$num_cluster < 4, ]
dTF_final <- dTF_final[order(dTF_final$cluster1, dTF_final$num_cluster, dTF_final$pv_adjust), ]

## --------------------------------------------------------------------------
## 6. Save output
## --------------------------------------------------------------------------
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

saveRDS(dTF_final, file = file.path(OUTPUT_DIR, "TAMs_DTFs_filtered.rds"))
write.csv(dTF_final, file = file.path(OUTPUT_DIR, "TAMs_DTFs_filtered.csv"),
          row.names = FALSE)
