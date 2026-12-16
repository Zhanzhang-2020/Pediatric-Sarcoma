library(Seurat)
library(data.table)
library(ggplot2)
library(RColorBrewer)
library(dplyr)

BASE_DIR   <- "/path/to/your/snMultiome"
TUMOR_DIR  <- "/path/to/your/tumor_dir"    # directory with integrated malignant objects (from Step 01)

# ============================================================================
# Annotation mappings: cluster ID -> functional state
# ============================================================================

annotation_maps <- list(
  RMS = list( cluster_to_state = c( "0" = "RMS_Myogenesis_1", "1" = "RMS_Myogenesis_2", "2" = "RMS_Proliferative_1", "3" = "RMS_Proliferative_2", "4" = "RMS_Mesenchymal", "5" = "RMS_Hypoxia", "6" = "RMS_Neural" ), cluster_col = "clusters_rms", umap_name = "umap_int" ), 
  EWS = list( cluster_to_state = c( "0" = "EWS_Proliferative", "1" = "EWS_Hypoxia", "2" = "EWS_Neural_1", "3" = "EWS_Neural_2", "4" = "EWS_Collagen", "5" = "EWS_Translation" ), cluster_col = "clusters_ews", umap_name = "umap_int" ), 
  OS = list( cluster_to_state = c( "0" = "OS_Proliferative", "1" = "OS_Hypoxia", "2" = "OS_Mesenchymal", "3" = "OS_Translation", "4" = "OS_OXPHOS", "5" = "OS_Interferon", "6" = "OS_Neural" ), cluster_col = "clusters_os", umap_name = "umap_int" ), 
  SS = list( cluster_to_state = c( "0" = "SS_Neural_2", "1" = "SS_Hypoxia", "2" = "SS_Mesenchymal", "3" = "SS_Interferon", "4" = "SS_Heparan", "5" = "SS_Neural_1", "6" = "SS_Proliferative" ), cluster_col = "clusters_ss", umap_name = "umap_int" )
)

# ============================================================================
# Apply annotation to a subtype
# ============================================================================
annotate_subtype <- function(seurat_obj, subtype_name, anno_map) {
  meta <- seurat_obj@meta.data

  # Apply cluster -> functional state annotation
    meta$New_Annotation <- as.character(meta[[anno_map$cluster_col]])
    for (clust_id in names(anno_map$cluster_to_state)) {
      meta[meta[[anno_map$cluster_col]] == clust_id, "New_Annotation"] <-
        anno_map$cluster_to_state[[clust_id]]
    }

  seurat_obj <- AddMetaData(seurat_obj, meta)
  return(seurat_obj)
}

# ============================================================================
# Process each subtype
# ============================================================================
# Select subtype (modify as needed)
SUBTYPE <- "RMS"  # Change to: "RMS", "EWS", "OS", or "SS"

input_paths <- list(
  RMS = file.path(TUMOR_DIR, "RMS/RNA_combine_RMS_integrated_onlyTumor.rds"),
  EWS = file.path(TUMOR_DIR, "EWS/RNA_combine_EWS_integrated_onlyTumor.rds"),
  OS  = file.path(TUMOR_DIR, "OS/RNA_combine_OS_integrated_onlyTumor.rds"),
  SS  = file.path(TUMOR_DIR, "SS/RNA_combine_SS_integrated_onlyTumor.rds")
)

seurat_obj <- readRDS(input_paths[[SUBTYPE]])
anno_map <- annotation_maps[[SUBTYPE]]

# Apply annotation
seurat_obj <- annotate_subtype(seurat_obj, SUBTYPE, anno_map)

# Verify annotation
print(table(seurat_obj$New_Annotation))

# Diagnostic UMAP plot
p1 <- DimPlot(seurat_obj, group.by = "New_Annotation",
              label = TRUE, label.size = 2.5, label.box = TRUE,
              repel = TRUE, reduction = anno_map$umap_name, raster = FALSE)
ggsave(p1, filename = file.path(TUMOR_DIR,
       paste0(SUBTYPE, "_umap_New_Annotation.pdf")),
       device = "pdf", width = 7, height = 5)

# Save annotated object
saveRDS(seurat_obj, file = input_paths[[SUBTYPE]])
