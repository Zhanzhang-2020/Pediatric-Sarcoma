library(spatstat)
library(png)
library(stringr)
library(foreach)
library(doParallel)
library(parallel)
library(Seurat)

# ==============================================================================
# Configuration
# ==============================================================================

BASE_DIR    <- "/path/to/your/"
SCRIPT_DIR <- "/path/to/your/Scripts"

SEURAT_DIR   <- file.path(BASE_DIR, "SeuratObj")
DISTANCE_DIR <- file.path(BASE_DIR, "Distance_Analysis", "Distance_Results")

# ==============================================================================
# 1.Load and Prepare Data
# ==============================================================================

immune.combined_sub <- readRDS(file.path(SEURAT_DIR, "RMS_RPCA_Integrated_SUB.rds"))

Idents(immune.combined_sub) <- 'New_Annotation_merged'

Col_order <- c('Malignant_cells', 'Ki67+TAMs', 'Unclassified_TAMs',
               'ISG15+TAMs',
               'Treg', 'CD4+T', 'NK', 'CD8+T',
               'B_cells',
               'F13A1+TAMs', 'SPP1+TAMs', 'Gal3+TAMs', 'HIF1A+TAMs',
               'Endothelial_cells', 'Fibroblast/SMCs')

immune.combined_2 <- subset(immune.combined_sub, idents = Col_order)

# ==============================================================================
# 2.Parse Command-Line Arguments
# ==============================================================================

args <- commandArgs(T)
target_cell_name <- args[1]

# ==============================================================================
# 3.Initialize Result Lists
# ==============================================================================

sample_list <- list()
celltype_list <- list()
distance_median_list <- list()
distance_sd_list <- list()
pop_list <- list()
pvalue_list <- list()
iqr_list <- list()
coefficients_list_1 <- list()
coefficients_list_2 <- list()
df_all <- NULL
sample_names <- unique(immune.combined_2$Sample)

n_permutations <- 100

# ==============================================================================
# 4.Compute Proximity Statistics Per Sample
# ==============================================================================

for (i in 1:length(sample_names)) {
  sample_name <- sample_names[i]
  sample_id <- sample_name
  Idents(immune.combined_2) <- 'Sample'
  sample_data <- subset(immune.combined_2, subset = Sample == sample_id)
  unique_cell_types <- unique(sample_data$New_Annotation_merged)
  cell_target <- subset(sample_data, subset = New_Annotation_merged == target_cell_name)
  cts <- cell_target@meta.data

  # Define bounding box from target cell coordinates
  xmin <- min(cts$x.coord)
  xmax <- max(cts$x.coord)
  ymin <- min(cts$y.coord)
  ymax <- max(cts$y.coord)

  # Crop sample data to the region covered by target cells
  sample_data_crop <- subset(sample_data,
                             subset = x.coord > xmin & x.coord < xmax &
                               y.coord > ymin & y.coord < ymax)
  sample_data_crop_xy <- sample_data_crop@meta.data[, c('x.coord', 'y.coord')]

  # Loop over each cell type in this sample
  for (j in 1:length(unique_cell_types)) {
    cell_type <- unique_cell_types[j]

    if (length(sample_data_crop$New_Annotation_merged[
      sample_data_crop$New_Annotation_merged == cell_type]) > 10) {

      coords_crop <- subset(sample_data_crop,
                            subset = New_Annotation_merged == cell_type)
      num_cells <- ncol(coords_crop)

      # Downsample if more than 50,000 cells
      if (num_cells > 50000) {
        coords_crop <- subset(coords_crop, downsample = max(0.25 * num_cells, 50000))
      }

      x <- coords_crop$x.coord
      y <- coords_crop$y.coord
      population <- length(x)

      if (length(x) < 10) {
        next
      }

      # Create point patterns for source and target cells
      cells <- ppp(x, y, c(xmin - 10, xmax + 10), c(ymin - 10, ymax + 10))
      cell_target_cts <- ppp(cts$x.coord, cts$y.coord,
                             c(xmin - 10, xmax + 10), c(ymin - 10, ymax + 10))

      # Build listof point patterns and compute distance function
      cm <- list(cell = cells, target = cell_target_cts)
      cm$dtarget <- distfun(cm$target)

      # Fit Poisson point process model: intensity ~ distance to target
      f <- ppm(cell ~ dtarget, data = cm)

      # Evaluate minimum distance
      distance <- cm$dtarget(x, y)

      # Build per-cell data frame and accumulate
      df <- data.frame(
        sample = rep(sample_name, length(names(x))),
        CellID = paste0(sample_name, '_', names(x)),
        source = cell_type,
        target = target_cell_name,
        distance = distance * 0.5069
      )
      df_all <- rbind(df_all, df)

      # Clean distance values
      distance <- distance[!is.na(distance)]
      distance <- distance[!is.infinite(distance)]
      distance_median <- median(distance)

      # Compute SD of distance within IQR
      distance_sd <- sd(distance[which(distance > quantile(distance, 0.25) &
                                         distance < quantile(distance, 0.75))])

      # Compute interquartile range
      distance_iqr <- quantile(distance, 0.75) - quantile(distance, 0.25)

      # Permutation test: shuffle cell positions and recompute median distance
      p_distance_median <- list()
      for (k in 1:n_permutations) {
        permuted_xy <- sample_data_crop_xy[sample(nrow(sample_data_crop_xy), population), ]
        permuted_x <- permuted_xy[, 1]
        permuted_y <- permuted_xy[, 2]
        p_distance <- cm$dtarget(permuted_x, permuted_y)
        p_distance <- p_distance[!is.na(p_distance)]
        p_distance <- p_distance[!is.infinite(p_distance)]
        p_distance_median <- append(p_distance_median, median(p_distance))
      }

      # Store results
      coefficients_list_1 <- append(coefficients_list_1, summary(f)$coef$Estimate[1])
      coefficients_list_2 <- append(coefficients_list_2, summary(f)$coef$Estimate[2])
      sample_list <- append(sample_list, sample_name)
      celltype_list <- append(celltype_list, as.character(cell_type))
      pop_list <- append(pop_list, population)
      distance_median_list <- append(distance_median_list, distance_median)
      distance_sd_list <- append(distance_sd_list, distance_sd)
      pvalue_list <- append(pvalue_list, sum(p_distance_median < distance_median) / n_permutations)
      iqr_list <- append(iqr_list, distance_iqr)

    } else {
      # Insufficient cells: record NA
      coefficients_list_1 <- append(coefficients_list_1, NA)
      coefficients_list_2 <- append(coefficients_list_2, NA)
      sample_list <- append(sample_list, sample_name)
      celltype_list <- append(celltype_list, as.character(cell_type))
      pop_list <- append(pop_list, NA)
      distance_median_list <- append(distance_median_list, NA)
      distance_sd_list <- append(distance_sd_list, NA)
      pvalue_list <- append(pvalue_list, NA)
      iqr_list <- append(iqr_list, NA)
    }
  }
}

# ==============================================================================
# 5.Save Results
# ==============================================================================

target_cell_prefix <- target_cell_name

saveRDS(df_all, file.path(DISTANCE_DIR, paste0("Distance_ByCell_", target_cell_prefix, ".rds")))

coefficients_list_1_vector <- as.character(coefficients_list_1)
writeLines(coefficients_list_1_vector, file.path(DISTANCE_DIR, paste0("coefficients_list_1_", target_cell_prefix, ".txt")))

coefficients_list_2_vector <- as.character(coefficients_list_2)
writeLines(coefficients_list_2_vector, file.path(DISTANCE_DIR, paste0("coefficients_list_2_", target_cell_prefix, ".txt")))

sample_vector <- as.character(sample_list)
writeLines(sample_vector, file.path(DISTANCE_DIR, paste0("sample_list_", target_cell_prefix, ".txt")))

celltype_vector <- as.character(celltype_list)
writeLines(celltype_vector, file.path(DISTANCE_DIR, paste0("celltype_list_", target_cell_prefix, ".txt")))

pop_vector <- as.character(pop_list)
writeLines(pop_vector, file.path(DISTANCE_DIR, paste0("pop_list_", target_cell_prefix, ".txt")))

distance_median_vector <- as.character(distance_median_list)
writeLines(distance_median_vector, file.path(DISTANCE_DIR, paste0("distance_median_list_", target_cell_prefix, ".txt")))

distance_sd_vector <- as.character(distance_sd_list)
writeLines(distance_sd_vector, file.path(DISTANCE_DIR, paste0("distance_sd_list_", target_cell_prefix, ".txt")))

pvalue_vector <- as.character(pvalue_list)
writeLines(pvalue_vector, file.path(DISTANCE_DIR, paste0("pvalue_list_", target_cell_prefix, ".txt")))

iqr_vector <- as.character(iqr_list)
writeLines(iqr_vector, file.path(DISTANCE_DIR, paste0("iqr_list_", target_cell_prefix, ".txt")))
