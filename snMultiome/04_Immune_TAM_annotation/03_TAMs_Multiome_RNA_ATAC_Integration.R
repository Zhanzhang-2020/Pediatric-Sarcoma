library(Seurat)
library(Signac)
library(ggplot2)
library(data.table)
library(chromVAR)
library(BSgenome.Hsapiens.UCSC.hg38)
library(GenomicRanges)
library(EnsDb.Hsapiens.v86)
library(RColorBrewer)

BASE_DIR    <- "/path/to/your/snMultiome"
SCRIPT_DIR  <- "/path/to/your/Scripts"   # path to the publication Scripts/ directory
source(file.path(SCRIPT_DIR, "Utilities", "Integration_RPCA.R"))
source(file.path(SCRIPT_DIR, "Utilities", "scDataAnalysis_Utilities.R"))

OBJ_DIR <- file.path(BASE_DIR, "SeuratObj")

# ============================================================================
# Step 1: Load TAMs multiome object and filter
# ============================================================================
TAMs_multiome <- readRDS(file.path(OBJ_DIR,
  "(RNA+ATAC)_TAMs_sarcoma_integrated.rds"))

# ============================================================================
# Step 2: RNA integration using RPCA
# ============================================================================
seurat.integrated <- TAMs_multiome
DefaultAssay(seurat.integrated) <- "RNA"
seurat.integrated[["integrated"]] <- NULL  # Clear previous integration

Idents(seurat.integrated) <- "sample.name_2"
results <- Integration_RPCA(
  seurat.integrated,
  split = "sample.name_2",
  k.weight = 30,
  k.anchor = 15,
  npcs = 30,
  hvgs = 2000,
  nfeatures = 2000,
  method = "rpca",
  remove_rate = 0.02,
  Gini_mode = FALSE
)

seurat.integrated <- results$Integrated_obj
integration.anchors <- results$anchor

# RNA dimensionality reduction
DefaultAssay(seurat.integrated) <- "integrated"
seurat.integrated <- ScaleData(seurat.integrated,
  vars.to.regress = c("nCount_RNA", "percent.mt", "nFeature_RNA",
                       "S.Score", "G2M.Score", "HeatShock.Score1"))
seurat.integrated <- RunPCA(seurat.integrated, npcs = 30, verbose = FALSE,
                             reduction.name = "integrated_pca")
seurat.integrated <- RunUMAP(seurat.integrated, reduction = "integrated_pca",
                              dims = 1:30, reduction.name = "pca30_int",
                              return.model = TRUE)

# ============================================================================
# Step 3: ATAC integration
# ============================================================================
DefaultAssay(seurat.integrated) <- "ATAC"

# Select ATAC features: peaks present in >2% of cells per sample
seurat.integrated <- FindTopFeatures(seurat.integrated,
  min.cutoff = as.integer(0.01 * ncol(seurat.integrated)))

mtx <- seurat.integrated@assays$ATAC@counts
sIDs <- seurat.integrated$sample.name
mtx_pbulk <- sapply(unique(sIDs), function(x) {
  rowMeans(mtx[, sIDs == x] > 0)
})
rmaxs <- apply(mtx_pbulk, 1, max)
filtered_peaks <- names(which(rmaxs < 0.02))
sele_features <- setdiff(rownames(mtx), filtered_peaks)
sele_features <- intersect(sele_features, VariableFeatures(seurat.integrated))

VariableFeatures(seurat.integrated) <- sele_features
seurat.integrated <- RunTFIDF(seurat.integrated)
seurat.integrated <- RunSVD(seurat.integrated)

seurat.integrated <- IntegrateEmbeddings(
  anchorset = integration.anchors,
  reductions = seurat.integrated[["lsi"]],
  new.reduction.name = "integrated_lsi",
  dims.to.integrate = 1:30,
  k.weight = 30
)

# ============================================================================
# Step 4: Generate ATAC-based UMAP
# ============================================================================
DefaultAssay(seurat.integrated) <- "ATAC"

seurat.integrated <- RunUMAP(
  seurat.integrated,
  reduction = "integrated_lsi",
  dims = 2:30,
  reduction.name = "umap_atac_int")

# Create color palette
cell_types <- sort(unique(seurat.integrated@meta.data[['Ctype.TAMs']]))
colors <- hue_pal()(length(cell_types))
names(colors) <- cell_types

# Plot ATAC UMAP
out_pdf_atac <- file.path(BASE_DIR,
                          "umap_atac_TAMs.pdf")
pdf(out_pdf_atac, width = 11, height = 9)
p1 <- DimPlot(obj, reduction = "umap_atac_int",
              group.by = 'Ctype.TAMs', cols = colors,
              label = TRUE, label.size = 4, pt.size = 0.5) +
  ggtitle(paste0("TAMs ATAC UMAP (", ncol(seurat.integrated), " cells)")) +
  theme(plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))
print(p1)
dev.off()

# ============================================================================
# Step 5: Joint RNA+ATAC WNN analysis
# ============================================================================
# Re-add integrated RNA assay
RNA.data <- GetAssayData(results$Integrated_obj[["integrated"]], layer = "data")
seurat.integrated[["integrated"]] <- CreateAssayObject(data = RNA.data)

DefaultAssay(seurat.integrated) <- "integrated"
VariableFeatures(seurat.integrated) <- rownames(seurat.integrated)
seurat.integrated <- ScaleData(seurat.integrated,
  vars.to.regress = c("nCount_RNA", "percent.mt", "nFeature_RNA",
                       "S.Score", "G2M.Score", "HeatShock.Score1"))
seurat.integrated <- RunPCA(seurat.integrated, npcs = 50, verbose = FALSE,
                             reduction.name = "integrated_pca")

# Build joint WNN graph
seurat.integrated <- FindMultiModalNeighbors(
  object = seurat.integrated,
  reduction.list = list("integrated_pca", "integrated_lsi"),
  dims.list = list(1:30, 2:30),
  modality.weight.name = "RNA.weight",
  verbose = TRUE
)

# Joint UMAP
seurat.integrated <- RunUMAP(
  object = seurat.integrated,
  nn.name = "weighted.nn",
  assay = "RNA",
  verbose = TRUE,
  reduction.name = "UMAP_rna_atac_int"
)

# Joint clustering
seurat.integrated <- FindClusters(seurat.integrated,
  res = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1),
  graph.name = "wsnn")

# ============================================================================
# Step 6: Joint plots and save
# ============================================================================
p1 <- DimPlot(seurat.integrated, group.by = "Ctype.TAMs",
              reduction = "UMAP_rna_atac_int", label = TRUE, repel = TRUE) +
  ggtitle("TAMs RNA+ATAC Joint UMAP")
ggsave(p1, filename = file.path(BASE_DIR,
       "TAMs_multiome_joint_UMAP.pdf"),
       device = "pdf", width = 10, height = 8)

saveRDS(seurat.integrated, file.path(OBJ_DIR,
  "(RNA+ATAC)_TAMs_sarcoma_integrated.rds"))
