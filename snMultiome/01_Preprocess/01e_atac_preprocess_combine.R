# -- Configuration -----------------------------------------------------------

# ==== USER-DEFINED PATHS (must be set by user) ====
BASE_DIR      <- "/path/to/your/project"           # Project data root
SCATACPRO_DIR <- "/path/to/scATACpro/data"          # scATAC-pro per-sample output directory

# Integrated ATAC Seurat object from scATAC-pro's integrate_mtx step (output of 01d pipeline).
# If you ran 01d, this would typically be at <01d_OUTPUT_DIR>/integrated/seurat_obj_VFACS.rds
ATAC_VFACS_FILE <- "/path/to/integrated/seurat_obj_VFACS.rds"

# Gene annotation GTF (1.1GB, too large for repo)
GTF_FILE <- "/path/to/genes.gtf"

# ==== REPOSITORY PATHS (relative to this script repo) ====
SCRIPT_DIR <- "/path/to/Scripts"           # Root of the deposited Scripts/ folder

# Derived data paths
OUTPUT_DIR <- file.path(BASE_DIR, "snMultiome", "SeuratObj")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -- Load libraries ----------------------------------------------------------
library(data.table)
library(Seurat)
library(Signac)
library(magrittr)
library(GenomicRanges)
library(stringi)

source(file.path(SCRIPT_DIR, "Utilities", "scDataAnalysis_Utilities.R"))

###############################################################################
## STEP 0: Load and filter ATAC data
###############################################################################
seurat.atac <- readRDS(ATAC_VFACS_FILE)

# QC filtering on ATAC counts
seurat.atac <- subset(
  x = seurat.atac,
  subset = nCount_ATAC < 50000 & nCount_ATAC > 1000
)

###############################################################################
## STEP 1: Add metadata - rename barcodes from sampleN to sample names
###############################################################################
meta <- seurat.atac@meta.data
meta$barcode <- rownames(meta)

# Sample ID mapping: replace sampleN prefixes with actual sample names

sample_id_map <- list(
  list(pattern = c("sample27","sample28","sample29"),
       replacement = c("AR2M1","AR2D","AR1D")),                                                                                           
  list(pattern = c("sample23","sample24","sample25","sample26"),
       replacement = c("ER2D","ER1D","AR4D","AR3D")),                                                                                     
  list(pattern = c("sample18","sample19","sample20","sample21","sample22"),
       replacement = c("EW4D","EW3D","EW2D","ER7D","ER4D")),
  list(pattern = c("sample10","sample11","sample12","sample13","sample14","sample15",
                   "sample16","sample17"),
       replacement = c("ER11","AR12","AR11","AR10","OS3D","OS2D",
                       "EW6D","EW5D")),
  list(pattern = c("sample1","sample2","sample3","sample4","sample5","sample6",
                   "sample7","sample8","sample9"),
       replacement = c("SS3","SS1","OS13","OS12","EW14","EW13",
                       "EW12","EW10","ER15"))
)


for (mapping in sample_id_map) {
  meta$barcode <- stri_replace_all_regex(
    meta$barcode,
    pattern = mapping$pattern,
    replacement = mapping$replacement,
    vectorize = FALSE
  )
}

# Build sample.name from sample column using the same mapping
sample_to_name <- c(                                                                                                                      
  sample29="AR1D", sample28="AR2D", sample27="AR2M1",
  sample26="AR3D", sample25="AR4D", sample24="ER1D", sample23="ER2D",                                                                     
  sample22="ER4D", sample21="ER7D", sample20="EW2D", sample19="EW3D", sample18="EW4D",
  sample17="EW5D", sample16="EW6D",
  sample15="OS2D", sample14="OS3D",
  sample13="AR10", sample12="AR11", sample11="AR12", sample10="ER11",
  sample9="ER15", sample8="EW10", sample7="EW12", sample6="EW13",
  sample5="EW14", sample4="OS12", sample3="OS13", sample2="SS1", sample1="SS3"
)

for (sid in names(sample_to_name)) {
  meta$sample.name[meta$sample == sid] <- sample_to_name[sid]
}

# Assign subtype based on sample name
erms_samples <- c("ER1D","ER2D","ER4D","ER7D",                                                                                            
                  "ER11","ER15")
arms_samples <- c("AR1D","AR2D","AR2M1","AR3D","AR4D",                                                                                    
                  "AR10","AR11","AR12")                                                                                                   
ewing_samples <- c("EW6D","EW5D","EW4D","EW3D","EW2D",
                   "EW10","EW12","EW13","EW14")
os_samples <- c("OS2D","OS3D","OS12","OS13")
ss_samples <- c("SS1","SS3")

meta$subtype[meta$sample.name %in% erms_samples]  <- "ERMS"
meta$subtype[meta$sample.name %in% arms_samples]  <- "ARMS"
meta$subtype[meta$sample.name %in% ewing_samples] <- "Ewing"
meta$subtype[meta$sample.name %in% os_samples]    <- "OS"
meta$subtype[meta$sample.name %in% ss_samples]    <- "SS"

seurat.atac <- AddMetaData(seurat.atac, meta)
seurat.atac <- RenameCells(seurat.atac, new.names = seurat.atac$barcode)

###############################################################################
## STEP 2: Add per-barcode QC metrics from scATAC-pro
###############################################################################
sample_names <- unique(seurat.atac@meta.data$sample.name)

ATAC_meta <- NULL
for (sample_1 in sample_names) {
  meta_sub <- seurat.atac@meta.data[seurat.atac@meta.data$sample.name == sample_1, ]
  file <- file.path(SCATACPRO_DIR, sample_1, "output", "summary",
                    paste0(sample_1, ".MACS2.qc_per_barcode.txt"))
  if (!file.exists(file)) {
    next
  }
  ATAC_meta_1 <- fread(file, header = TRUE)
  ATAC_meta_1$bc <- paste0(sample_1, "_", ATAC_meta_1$bc)
  ATAC_meta_1 <- data.frame(ATAC_meta_1[, -1], row.names = ATAC_meta_1[["bc"]])
  ATAC_meta_1 <- ATAC_meta_1[rownames(ATAC_meta_1) %in% rownames(meta_sub), ]

  if (is.null(ATAC_meta)) {
    ATAC_meta <- ATAC_meta_1
  } else {
    ATAC_meta <- rbind(ATAC_meta, ATAC_meta_1)
  }
}

seurat.atac <- AddMetaData(seurat.atac, metadata = ATAC_meta)

saveRDS(seurat.atac,
        file = file.path(OUTPUT_DIR, "All_ATAC_combine.rds"))

###############################################################################
## STEP 3: Reciprocal LSI (rlsi) integration across samples
###############################################################################

# Split by sample and run per-sample TF-IDF + SVD
skm.list <- SplitObject(seurat.atac, split.by = "sample.name")
for (sample0 in names(skm.list)) {
  min_cutoff <- as.integer(0.01 * ncol(skm.list[[sample0]]))
  skm.list[[sample0]] <- FindTopFeatures(skm.list[[sample0]], min.cutoff = min_cutoff)
  skm.list[[sample0]] <- RunTFIDF(skm.list[[sample0]])
  skm.list[[sample0]] <- RunSVD(skm.list[[sample0]])
}

# Merge and select anchor features
seurat.merged <- merge(skm.list[[1]], skm.list[-1])
seurat.merged <- FindTopFeatures(seurat.merged, min.cutoff = 100)

mtx <- seurat.merged@assays$ATAC@counts
sele_features <- rownames(mtx)
sIDs <- seurat.merged$patientID
mtx_pbulk <- sapply(unique(sIDs), function(x) {
  rowMeans(mtx[, sIDs == x] > 0)
})
rmaxs <- apply(mtx_pbulk, 1, max)
filtered_peaks1 <- names(which(rmaxs < 0.03))
sele_features <- setdiff(sele_features, filtered_peaks1)
sele_features <- intersect(sele_features, VariableFeatures(seurat.merged))

VariableFeatures(seurat.merged) <- sele_features
seurat.merged <- RunTFIDF(seurat.merged)
seurat.merged <- RunSVD(seurat.merged)
seurat.merged <- RunUMAP(seurat.merged, reduction = "lsi", dims = 2:30)

# Find integration anchors using rlsi
integration.anchors <- FindIntegrationAnchors(
  object.list = skm.list,
  anchor.features = sele_features,
  reduction = "rlsi",
  dims = 2:30
)

# Integrate LSI embeddings
seurat.integrated_new <- IntegrateEmbeddings(
  anchorset = integration.anchors,
  reductions = seurat.merged[["lsi"]],
  new.reduction.name = "integrated_lsi",
  dims.to.integrate = 1:30
)

# Create UMAP from integrated embeddings
seurat.integrated_new <- RunUMAP(seurat.integrated_new,
                                 reduction = "integrated_lsi", dims = 2:30)

saveRDS(seurat.integrated_new,
        file = file.path(OUTPUT_DIR, "ATAC_integrated_lsi.rds"))
