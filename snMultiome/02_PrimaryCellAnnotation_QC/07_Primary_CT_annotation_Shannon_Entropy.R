BASE_DIR   <- "/path/to/your/snMultiome"
OUTPUT_DIR <- file.path(BASE_DIR, "Results/Cell_type_annotation")

CLUSTER_COL  <- "knn50_res.0.6"   # unsupervised clustering column
CELLTYPE_COL <- "Ctype.1"          # cell type annotation column
SAMPLE_COL   <- "sample.name"        # sample identity column

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(data.table)
library(ggplot2)

# ==============================================================================
# 1. Load Seurat Object
# ==============================================================================
seurat.rna <- readRDS(file.path(BASE_DIR,
                "SeuratObj/RNA_integrated_sarcoma.rds"))

# ==============================================================================
# 2. Define Shannon Entropy Function
# ==============================================================================
cal_entropy <- function(target) {
  freq <- table(target) / length(target)
  vec <- as.data.frame(freq)[, 2]
  vec <- vec[vec > 0]
  -sum(vec * log2(vec))
}

# ==============================================================================
# 3. Compute Entropy per Unsupervised Cluster
# ==============================================================================
metadata <- data.table(seurat.rna@meta.data[, c(CLUSTER_COL, SAMPLE_COL)],
                       keep.rownames = TRUE)

entropy_vec <- NULL
for (cluster in unique(metadata[[CLUSTER_COL]])) {
  map0 <- metadata[get(CLUSTER_COL) == cluster]
  entropy_vec[cluster] <- cal_entropy(map0[[SAMPLE_COL]])
}

entropy_vec <- data.frame(
  cluster     = names(entropy_vec),
  entropy_vec = unname(entropy_vec)
)
entropy_vec <- entropy_vec[order(-entropy_vec$entropy_vec), ]
entropy_vec$cluster <- factor(entropy_vec$cluster, levels = entropy_vec$cluster)

# ---- 3a. Barplot: entropy by unsupervised cluster ----
pp1 <- ggplot(data = entropy_vec, aes(x = cluster, y = entropy_vec)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "Shannon Entropy by Cluster",
       x = "Cluster", y = "Shannon Entropy")

ggsave(pp1,
       filename = file.path(OUTPUT_DIR,
                            "Shanno_entropy_unsupervised-clustering.pdf"),
       width = 9, height = 7, device = "pdf")

# ==============================================================================
# 4. Map Clusters to Cell Types and Plot Entropy by Cell Type
# ==============================================================================
meta <- seurat.rna@meta.data[, c(CLUSTER_COL, CELLTYPE_COL)]

# Assign each cluster its dominant cell type
mode_fn <- function(x) names(which.max(table(x)))
result <- aggregate(as.formula(paste(CELLTYPE_COL, "~", CLUSTER_COL)),
                    data = meta, FUN = mode_fn)
colnames(result) <- c("Cluster", "Ctype.all")

entropy_vec <- data.table(entropy_vec, keep.rownames = TRUE)
result      <- data.table(result, keep.rownames = TRUE)

setkey(entropy_vec, cluster)
setkey(result, Cluster)
result[, "entropy" := entropy_vec[J(result$Cluster)]$entropy_vec]

# ---- 4a. Boxplot: entropy by cell type ----
pp1 <- ggplot(result, aes(x = reorder(Ctype.all, -entropy, FUN = mean),
                           y = entropy)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(title = "Shannon Entropy by Cell Type",
       x = "Cell Type", y = "Shannon Entropy") +
  theme_light()

ggsave(pp1,
       filename = file.path(OUTPUT_DIR,
                            "Shanno_entropy_unsupervised-clustering_byCT.pdf"),
       width = 9, height = 7, device = "pdf")
