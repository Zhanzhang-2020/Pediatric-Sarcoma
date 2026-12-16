library(Seurat)
library(data.table)
library(ggplot2)
library(RColorBrewer)
library(dplyr)
library(pheatmap)

BASE_DIR    <- "/path/to/your/snMultiome"
SCRIPT_DIR  <- "/path/to/your/Scripts"   # path to the publication Scripts/ directory
source(file.path(SCRIPT_DIR, "Utilities", "Integration_RPCA.R"))
source(file.path(SCRIPT_DIR, "Utilities", "scDataAnalysis_Utilities.R"))

OBJ_DIR <- file.path(BASE_DIR, "SeuratObj")

# ============================================================================
# Step 1: Subset macrophages from integrated immune object
# ============================================================================
Seurat_immune <- readRDS(file.path(OBJ_DIR, "RNA_integrated_OnlyImmune.rds"))
Idents(Seurat_immune) <- "Ctype.Immune"
TAMs_obj <- subset(Seurat_immune, idents = "Macrophages")
rm(Seurat_immune); gc()

# ============================================================================
# Step 2: Preprocessing
# ============================================================================
DefaultAssay(TAMs_obj) <- "RNA"
TAMs_obj <- NormalizeData(TAMs_obj)
TAMs_obj <- FindVariableFeatures(TAMs_obj, nfeatures = 2000)

# Remove genes expressed in <1% of cells
cell.express.perc <- rowSums(TAMs_obj@assays$RNA@counts >= 1) / ncol(TAMs_obj)
sel.features <- setdiff(VariableFeatures(TAMs_obj),
                        names(cell.express.perc)[cell.express.perc < 0.01])
VariableFeatures(TAMs_obj) <- sel.features

# Ensure percent.mt exists
TAMs_obj[["percent.mt"]] <- PercentageFeatureSet(TAMs_obj, pattern = "^MT-")

# Cell cycle scoring
cycle3 <- fread(file.path(SCRIPT_DIR, "reference_data", "regev_lab_cell_cycle_genes.txt"),
                header = FALSE)$V1
s.genes <- cycle3[1:43]
g2m.genes <- cycle3[44:97]
TAMs_obj <- CellCycleScoring(TAMs_obj, s.features = s.genes,
                              g2m.features = g2m.genes, set.ident = TRUE)

# Heat shock scoring
heat_shock_gene <- fread(file.path(SCRIPT_DIR, "reference_data", "heat_shock_geneList.txt"))$`Approved symbol`
TAMs_obj <- AddModuleScore(TAMs_obj, features = list(heat_shock_gene),
                            name = "HeatShock.Score")

# Scale data
TAMs_obj <- ScaleData(TAMs_obj,
                       features = VariableFeatures(TAMs_obj),
                       vars.to.regress = c("percent.mt", "HeatShock.Score1",
                                           "nCount_RNA", "nFeature_RNA",
                                           "S.Score", "G2M.Score"))
TAMs_obj <- RunPCA(TAMs_obj, npc = 50, verbose = FALSE,
                    features = VariableFeatures(TAMs_obj))

# ============================================================================
# Step 3: RPCA integration by patient
# ============================================================================

DefaultAssay(TAMs_obj) <- "RNA"
TAMs_obj[["integrated"]] <- NULL  # Remove any existing integrated assay
Idents(TAMs_obj) <- "sample.name_2"

TAMs_obj <- Integration_RPCA(
  TAMs_obj,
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
TAMs_obj <- TAMs_obj$Integrated_obj

# ============================================================================
# Step 4: Dimensionality reduction and clustering
# ============================================================================
DefaultAssay(TAMs_obj) <- "integrated"
TAMs_obj <- ScaleData(TAMs_obj,
                       features = VariableFeatures(TAMs_obj),
                       vars.to.regress = c("nCount_RNA", "percent.mt",
                                           "S.Score", "G2M.Score",
                                           "HeatShock.Score1"))
TAMs_obj <- RunPCA(TAMs_obj, npcs = 50, verbose = FALSE)
TAMs_obj <- RunUMAP(TAMs_obj, dims = 1:30,
                     reduction.name = "umap_int", return.model = TRUE)
TAMs_obj <- FindNeighbors(TAMs_obj, dims = 1:30, k.param = 40,
                           reduction = "pca", graph.name = "knn30_int",
                           force.recalc = TRUE)
TAMs_obj <- FindClusters(TAMs_obj,
                          res = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1),
                          graph.name = "knn30_int")

# ============================================================================
# Step 5: TAM subtype annotation
# ============================================================================

# Marker gene list for validation
TAMs_markers <- c(
  "IFIT1", "ISG15", "CXCL10",           # IFIT1_TAMs
  "SPP1", "PPARG", "FAM20C",            # SPP1_TAMs
  "C1QC", "F13A1", "MRC1",              # C1QC_TAMs
  "FCN1", "VCAN", "LYZ",                # FCN1_TAMs
  "MKI67", "POLQ", "STMN1",             # MKI67_TAMs
  "CCL4", "CCL3", "IL1B",               # CCL4_TAMs
  "FGFR1", "FGFR2", "FGFR4"            # FGFR1_TAMs
)

print(table(TAMs_obj$Ctype.TAMs))

# Plot marker genes for verification
DefaultAssay(TAMs_obj) <- "RNA"
Idents(TAMs_obj) <- "Ctype.TAMs"
TAM_order <- c("IFIT1_TAMs", "SPP1_TAMs", "C1QC_TAMs", "FCN1_TAMs",
               "MKI67_TAMs", "CCL4_TAMs", "FGFR1_TAMs")
TAMs_obj@active.ident <- factor(TAMs_obj@active.ident, levels = TAM_order)

pp1 <- DotPlot(TAMs_obj, features = unique(TAMs_markers),
               scale = TRUE, col.min = -0.7, col.max = 0.7,
               scale.min = 0, scale.by = "radius") +
  RotatedAxis() +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))

ggsave(pp1, filename = file.path(BASE_DIR,
       "TAMs_Markers_validation.pdf"),
       device = "pdf", width = 12, height = 5)

# ============================================================================
# Step 6: Save TAMs object
# ============================================================================
saveRDS(TAMs_obj, file = file.path(OBJ_DIR,
        "RNA_integrated_TAMs.rds"))
