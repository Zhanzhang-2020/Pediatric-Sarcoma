library(Seurat)
library(tidyverse)
library(patchwork)
library(readr)
library(dplyr)
library(ggrepel)
library(ggplot2)
library(RColorBrewer)
library(sf)
library(jsonlite)
library(sfheaders)
library(ggrastr)

BASE_DIR   <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"

TARGET_SAMPLE   <- "ER15_Region1"
CHANNEL_NAMES <- c("DAPI", "CD8", "CD31", "CD45", "Vimentin", "CD3e", "CD163", "CD4", "NaKATPase",
                   "PD-1", "Ki67", "NKG2A", "CD68", "CD206", "ASMA", "IFIT1", "SPP1", "CD44", "NRP1",
                   "VECadherin", "TOX", "CD79a", "Gal-3", "ISG15", "TIM3", "MDK", "MYOD", "LRP1", "CD83",
                   "DES", "F13A1", "HIF1A", "LYVE1", "CD109", "CXCL10", "MYOG", "FOXP3")
SEGMENTATION_CSV <- file.path(BASE_DIR, "mesmer", "Both",
                              paste0(TARGET_SAMPLE), "combined_markers.csv")
ROI_DIR         <- file.path(BASE_DIR, "ROIs", TARGET_SAMPLE)

QC_DIR      <- file.path(BASE_DIR, "QC_image", TARGET_SAMPLE)
SEURAT_DIR  <- file.path(BASE_DIR, "SeuratObj")
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SEURAT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. Read and Format Segmentation Data
# ==============================================================================

gc_csd_raw <- read_csv(SEGMENTATION_CSV)
stopifnot(ncol(gc_csd_raw) == 41)

colnames(gc_csd_raw)[5:41] <- CHANNEL_NAMES
colnames(gc_csd_raw)[2] <- "Size"
colnames(gc_csd_raw)[1] <- "CellID"
colnames(gc_csd_raw)[3:4] <- c("x.coord", "y.coord")

gc_csd_raw[, 3:41] <- gc_csd_raw[, 3:41] / gc_csd_raw$Size

# ==============================================================================
# 2. Spatial Filtering
# ==============================================================================

reorder_polygon <- function(coords_matrix) {
  sorted_coords <- coords_matrix
  if (!identical(sorted_coords[1, ], sorted_coords[nrow(sorted_coords), ])) {
    sorted_coords <- rbind(sorted_coords, sorted_coords[1, ])
  }
  return(sorted_coords)
}

geojson_file <- file.path(ROI_DIR, paste0(TARGET_SAMPLE, "_2nd.geojson"))
geojson_data <- fromJSON(geojson_file)

features     <- geojson_data$features
num_features <- dim(features)[1]
polygon_list <- vector("list", num_features)
for (i in 1:num_features) {
  coordinates <- features$geometry$coordinates[[i]]
  polygon_list[[i]] <- data.frame(x = coordinates[, , 1], y = coordinates[, , 2])
}

combined_filtered_data <- data.frame()
for (i in seq_along(polygon_list)) {
  polygon_coords <- polygon_list[[i]]
  polygon_1_list <- list(data.matrix(reorder_polygon(polygon_coords)))
  polygon_sf     <- st_polygon(polygon_1_list)
  gc_csd_raw_sf  <- st_as_sf(gc_csd_raw, coords = c("x.coord", "y.coord"))
  filtered_data  <- st_intersection(gc_csd_raw_sf, polygon_sf)
  combined_filtered_data <- rbind(combined_filtered_data, as.data.frame(filtered_data))
}

filtered_coordinates <- st_coordinates(combined_filtered_data$geometry)
combined_filtered_data$x.coord  <- filtered_coordinates[, "X"]
combined_filtered_data$y.coord  <- filtered_coordinates[, "Y"]
combined_filtered_data$geometry <- NULL

gc_csd_raw <- combined_filtered_data

# ==============================================================================
# 3. Spatial Filtering - 2
# ==============================================================================

ROI_list <- list.files(ROI_DIR, pattern = paste0(TARGET_SAMPLE, "_3rd_"))
ROI_CellID <- list()

for (ROI in ROI_list) {
  geojson_data <- fromJSON(file.path(ROI_DIR, ROI))
  features     <- geojson_data$features
  num_features <- dim(features)[1]
  polygon_list <- vector("list", num_features)

  for (i in 1:num_features) {
    coordinates <- features$geometry$coordinates[[i]]
    polygon_list[[i]] <- data.frame(x = coordinates[, , 1], y = coordinates[, , 2])
  }

  combined_filtered_data <- data.frame()
  for (i in seq_along(polygon_list)) {
    polygon_coords <- polygon_list[[i]]
    polygon_1_list <- list(data.matrix(reorder_polygon(polygon_coords)))
    polygon_sf     <- st_polygon(polygon_1_list)
    gc_csd_raw_sf  <- st_as_sf(gc_csd_raw, coords = c("x.coord", "y.coord"))
    filtered_data  <- st_intersection(gc_csd_raw_sf, polygon_sf)
    combined_filtered_data <- rbind(combined_filtered_data, as.data.frame(filtered_data))
  }

  filtered_coordinates <- st_coordinates(combined_filtered_data$geometry)
  combined_filtered_data$x.coord  <- filtered_coordinates[, "X"]
  combined_filtered_data$y.coord  <- filtered_coordinates[, "Y"]
  combined_filtered_data$geometry <- NULL

  ROI_CellID[[ROI]] <- paste0(unique(combined_filtered_data$CellID))
}

saveRDS(ROI_CellID, file.path(ROI_DIR, paste0(TARGET_SAMPLE, "_ROIs3rd.rds")))

ROI_target <- unique(unlist(unname(ROI_CellID)))
gc_csd_raw <- gc_csd_raw[!gc_csd_raw$CellID %in% ROI_target, ]

# ==============================================================================
# 4. QC
# ==============================================================================


# Cell size histogram
pdf(file.path(QC_DIR, "check_cell_size_hist.pdf"))
hist(gc_csd_raw$Size[2:length(gc_csd_raw$Size)], breaks = 5000, xlim = c(0, 2000))
abline(v = quantile(gc_csd_raw$Size, 0.99))
abline(v = quantile(gc_csd_raw$Size, 0.01))
dev.off()

# DAPI QC histogram
checkQC <- gc_csd_raw %>%
  ggplot(aes(x = `DAPI`)) +
  geom_histogram(bins = 2000) +
  geom_vline(xintercept = quantile(gc_csd_raw$DAPI, 0.99)) +
  geom_vline(xintercept = quantile(gc_csd_raw$DAPI, 0.01))

pdf(file.path(QC_DIR, "QC_DAPI.pdf"))
checkQC
dev.off()

gc_csd_raw <- gc_csd_raw %>%
  dplyr::filter(`DAPI` > quantile(gc_csd_raw$DAPI, 0.01),
                `DAPI` < quantile(gc_csd_raw$DAPI, 0.99)) %>%
  dplyr::filter(CellID != 0)

gc_csd_raw <- gc_csd_raw %>%
  dplyr::filter(`Size` > quantile(gc_csd_raw$Size, 0.01),
                `Size` < quantile(gc_csd_raw$Size, 0.99)) %>%
  dplyr::filter(CellID != 0)


png(file.path(QC_DIR, "check_coords_image.png"))
plot <- ggplot(gc_csd_raw, aes(x = `x.coord`, y = -`y.coord`)) +
  geom_point(alpha = 0.01)
rasterize(plot, layers = 'Point', dpi = 300)
dev.off()

saveRDS(gc_csd_raw, file.path(BASE_DIR, paste0(TARGET_SAMPLE, "_cell_gene.rds")))

# ==============================================================================
# 5. Marker Filtering and Seurat Object Creation
# ==============================================================================


filtered <- c("DAPI", "NaKATPase", "Vimentin")
gc_csd_raw <- gc_csd_raw[, (!colnames(gc_csd_raw) %in% filtered)]

ALL_FEATURES <- c("CD8", "CD31", "CD45", "CD3e", "CD163", "CD4",
                        "PD-1", "Ki67", "NKG2A", "CD68", "CD206", "ASMA",
                        "IFIT1", "SPP1", "CD44", "NRP1", "VECadherin", "TOX",
                        "CD79a", "Gal-3", "ISG15", "TIM3", "MDK", "MYOD",
                        "LRP1", "CD83", "DES", "F13A1", "HIF1A", "LYVE1",
                        "CD109", "CXCL10", "MYOG", "FOXP3")

gc_csd_raw <- gc_csd_raw[, (colnames(gc_csd_raw) %in% c("CellID", "Size", "x.coord", "y.coord", ALL_FEATURES))]

gc_csd_raw <- tibble(gc_csd_raw) %>%
  rowwise() %>%
  dplyr::mutate(RowSum = sum(c_across(cols = ("CD8":"FOXP3"))))

plots <- gc_csd_raw %>%
  ggplot(aes(x = RowSum)) +
  geom_histogram(bins = 5000) +
  geom_vline(xintercept = quantile(gc_csd_raw$RowSum, probs = 0.99)) +
  xlim(0, 300000)

pdf(file.path(QC_DIR, "QC_AllMarkerSignalSum.pdf"))
plots
dev.off()

gc_csd_raw <- as.data.frame(gc_csd_raw)
rownames(gc_csd_raw) <- gc_csd_raw$CellID

gc_csd_raw <- gc_csd_raw %>%
  dplyr::filter(RowSum < quantile(gc_csd_raw$RowSum, probs = 0.99))

gc_csd_raw_clean <- gc_csd_raw %>% select(-contains("isilon"))

gc_csd2 <- gc_csd_raw %>%
  select(-starts_with('x.coord'), -contains("Empty"),
         -starts_with('y.coord'), -contains('size'),
         -contains("Std.Dev"), -contains("indexes"),
         -contains('DAPI'), -contains('RowSum'),
         -contains('Blank'), -starts_with("Ch"),
         -starts_with("isilon")) %>%
  select(-contains("Index"), -contains("CellID"), -matches("Python_Index"))

gc_csd2 <- gc_csd2 %>%
  rename_with(~str_remove_all(.x, 'Nucleus Intensity')) %>%
  rename_with(~str_remove_all(.x, '\\(.*\\) ')) %>%
  rename_with(~str_remove_all(.x, ' Mean'))
gc_csd2 <- na.omit(gc_csd2)

# Create Seurat object
t_gc_csd <- t(as.matrix(gc_csd2))
colnames(t_gc_csd) <- rownames(gc_csd2)
rownames(t_gc_csd) <- colnames(gc_csd2)

codex_obj <- CreateSeuratObject(t_gc_csd,
                                project = paste0(TARGET_SAMPLE),
                                assay = "CODEX",
                                meta.data = gc_csd_raw_clean)

saveRDS(codex_obj, file.path(SEURAT_DIR,
        paste0(TARGET_SAMPLE, "_SeuratObj.rds")))

