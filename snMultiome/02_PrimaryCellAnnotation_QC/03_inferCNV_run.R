BASE_DIR     <- "/path/to/your/snMultiome"
SCRIPT_DIR   <- "/path/to/your/Scripts"   # path to the Scripts/ directory
RESULTS_DIR  <- "/path/to/your/inferCNV_results"

library(NGCHM)
library(infercnv)
library(Seurat)
library(data.table)

# ---- Parse command line arguments ----
args <- commandArgs(TRUE)
sample_name     <- args[1]
Annotation_label <- args[2]
Cut_off         <- as.numeric(args[3])
date            <- args[4]

# Reference cells: the non-malignant microenvironmental populations
REF_TYPES <- c("T_NK_cells", "Myeloid_cells", "Endothelial_cells", "Fibroblast")

# ---- 1. Load per-sample Seurat object ----
seurat.all <- readRDS(paste0(
  "./RNA_",
  sample_name, ".rds"))

meta <- seurat.all@meta.data
annotation_table <- table(meta[[Annotation_label]])
ref_group_names <- names(annotation_table[annotation_table > Cut_off])
ref_group_names <- ref_group_names[grepl("Malignant", ref_group_names) | ref_group_names %in% REF_TYPES]

Idents(seurat.all) <- Annotation_label
seurat.all <- subset(seurat.all, idents = ref_group_names)

tumor_labels <- grep("Malignant", ref_group_names, value = TRUE)
ref_group_names <- ref_group_names[!ref_group_names %in% tumor_labels]

# ---- 2. Extract counts and annotation ----
all_ann_sub <- seurat.all@meta.data
mtx_sub <- seurat.all@assays$RNA@counts
rm(seurat.all)

all_ann_sub <- subset(all_ann_sub, select = Annotation_label)
names(all_ann_sub) <- NULL

# ---- 3. Prepare gene position file ----
genelist <- read.table(file.path(SCRIPT_DIR, "reference_data", "Hg38_Gene_Position.txt"),
                       sep = '\t', stringsAsFactors = FALSE)
genelist <- genelist[!duplicated(genelist$V1), ]
rownames(genelist) <- genelist$V1

chrs <- paste0('chr', 1:22)
genes_ann <- NULL
for (chr0 in chrs) {
  genes_ann <- rbind(genes_ann, genelist[genelist$V2 == chr0, ])
}
genes_ann$V1 <- NULL
names(genes_ann) <- NULL

# ---- 4. Create and run inferCNV ----
infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = as.matrix(mtx_sub),
  annotations_file = all_ann_sub,
  delim = "\t",
  gene_order_file = genes_ann,
  ref_group_names = ref_group_names
)


OBS_GROUPS <- names(infercnv_obj@observation_grouped_cell_indices)
.orig_stls <- get(".single_tumor_leiden_subclustering", envir = asNamespace("infercnv"))
.patched_stls <- function(tumor_group, tumor_group_idx, tumor_expr_data, k_nn,
                          leiden_resolution, leiden_method, leiden_function, hclust_method) {
  if (!(tumor_group %in% OBS_GROUPS)) leiden_resolution <- "auto"
  .orig_stls(tumor_group, tumor_group_idx, tumor_expr_data, k_nn,
             leiden_resolution, leiden_method, leiden_function, hclust_method)
}
assignInNamespace(".single_tumor_leiden_subclustering", .patched_stls, ns = "infercnv")

infercnv_obj <- infercnv::run(
  infercnv_obj,
  cutoff = 0.1,
  min_cells_per_gene = 5,
  out_dir = file.path(RESULTS_DIR, paste0(sample_name, '_', date)),
  cluster_by_groups = TRUE,
  analysis_mode = "subclusters",
  plot_steps = FALSE,
  denoise = TRUE,
  sd_amplifier = 3,
  noise_logistic = TRUE,
  output_format = 'pdf',
  HMM = TRUE,
  k_nn = 30,
  leiden_method = "PCA",
  leiden_function = "modularity",
  leiden_resolution = 1.5
)

# ---- 5. Save inferCNV object ----
saveRDS(infercnv_obj,
        file = file.path(RESULTS_DIR,
                         paste0(sample_name, '_', date),
                         paste0(sample_name, '_', date, '.rds')))
