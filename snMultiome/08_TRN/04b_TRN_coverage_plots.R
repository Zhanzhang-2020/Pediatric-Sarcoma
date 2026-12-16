library(Seurat)
library(Signac)
library(data.table)
library(magrittr)
library(Matrix)
library(GenomicRanges)
library(ggplot2)
library(RColorBrewer)
library(EnsDb.Hsapiens.v86)
library(biovizBase)
library(patchwork)

# -- Configuration -----------------------------------------------------------
BASE_DIR <- "/path/to/your/snMultiome"

SEURAT_OBJ <- file.path(BASE_DIR,
  "SeuratObj/(RNA+ATAC)_TAMs_sarcoma_integrated.rds")

# Path to merged ATAC fragment file (sorted .bed.gz with tabix index)
FRAGMENT_FILE <- file.path(BASE_DIR,
  "scATACpro/MergedFragments/Merged_immune_fragments.sorted.bed.gz")

OUTPUT_DIR <- file.path(BASE_DIR,
  "Script/TRN_analysis/Results/TRN/Coverage_plot")

# TAM subtype annotation column
ANNOT_COL <- "Ctype.TAMs"

# TAM subtypes to include
TAM_SUBTYPES <- c("MKI67_TAMs", "FGFR1_TAMs", "FCN1_TAMs",
                   "IFIT1_TAMs", "C1QC_TAMs", "CCL4_TAMs", "SPP1_TAMs")

# ==============================================================================
# LOAD DATA
# ==============================================================================
cat("Loading TAMs multiome object...\n")
TAMs_multiome <- readRDS(SEURAT_OBJ)
TAMs_multiome <- UpdateSeuratObject(object = TAMs_multiome)

DefaultAssay(TAMs_multiome) <- "ATAC"

cat("Creating fragment object...\n")
frags <- CreateFragmentObject(
  path = FRAGMENT_FILE,
  cells = TAMs_multiome$barcode
)
TAMs_multiome <- SetAssayData(TAMs_multiome, layer = "fragments", new.data = frags)

cat("Adding gene annotations (hg38)...\n")
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotations) <- paste0("chr", seqlevels(annotations))
genome(annotations) <- "hg38"
Annotation(TAMs_multiome) <- annotations

# Subset to TAM populations
Idents(TAMs_multiome) <- ANNOT_COL
TAMs_sub <- subset(TAMs_multiome, idents = TAM_SUBTYPES)

# Apply TF-IDF normalization
cat("Applying RunTFIDF normalization...\n")
DefaultAssay(TAMs_sub) <- "ATAC"
TAMs_sub <- RunTFIDF(TAMs_sub)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# HELPER: Generate a single coverage plot
# ==============================================================================
#' @param obj Seurat object with RNA and ATAC assays
#' @param gene Target gene name
#' @param peak Enhancer peak (e.g., "chr4-87851000-87851732")
#' @param tam_order TAM subtype display order (top to bottom in coverage)
#' @param up Extend upstream (bp)
#' @param down Extend downstream (bp)
#' @param ymax Coverage y-axis maximum
#' @param atac_scale_max Scale max for ATAC DotPlot (NULL = auto)
generate_coverage_plot <- function(obj, gene, peak, tam_order, up, down, ymax,
                                    atac_scale_max = NULL) {
  # Set TAM display order
  obj[[ANNOT_COL]] <- factor(obj[[ANNOT_COL]], levels = tam_order)
  dotplot_order <- rev(tam_order)

  # Highlight enhancer peak (yellow)
  ranges_highlight <- StringToGRanges(peak) + 500
  ranges_highlight$color <- "#FFD300"

  # Panel 1: ATAC coverage
  DefaultAssay(obj) <- "ATAC"
  p1 <- CoveragePlot(
    object = obj,
    region = gene,
    region.highlight = ranges_highlight,
    peaks = FALSE,
    extend.upstream = up,
    extend.downstream = down,
    ymax = ymax,
    group.by = ANNOT_COL
  )

  # Panel 2: RNA expression dotplot
  DefaultAssay(obj) <- "RNA"
  p2 <- DotPlot(obj, features = gene,
                 scale = FALSE, col.min = -1, col.max = 1,
                 scale.by = "radius", scale.min = 0) +
    scale_y_discrete(limits = dotplot_order) + RotatedAxis() +
    scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu"))) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1))

  # Panel 3: ATAC peak accessibility dotplot
  DefaultAssay(obj) <- "ATAC"
  p3_base <- DotPlot(obj, features = peak,
                      scale = FALSE, col.min = -1, col.max = 1,
                      scale.by = "radius", scale.min = 0,
                      scale.max = atac_scale_max) +
    scale_y_discrete(limits = dotplot_order) + RotatedAxis() +
    scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu"))) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1))

  if (!is.null(atac_scale_max)) {
    p3_base <- p3_base +
      scale_size_continuous(limits = c(0, atac_scale_max),
                            breaks = seq(0, atac_scale_max,
                                         by = max(1, atac_scale_max %/% 3)),
                            range = c(0, 6))
  }

  # Combine: peak dot | coverage | gene dot
  combPlot <- p3_base + p1 + p2 +
    patchwork::plot_layout(ncol = 3, widths = c(1, 5, 1))

  return(combPlot)
}

# ==============================================================================
# DEFINE PLOTS
# ==============================================================================
# Each entry: gene, peak, tam_order, extend_up (kb), extend_down (kb), ymax,
#             atac_scale_max (NULL = auto)

# Default order: SPP1_TAMs at top
order_SPP1 <- c("SPP1_TAMs", "CCL4_TAMs", "C1QC_TAMs", "IFIT1_TAMs",
                 "FCN1_TAMs", "FGFR1_TAMs", "MKI67_TAMs")


plot_specs <- list(
  list(gene = "SPP1",   peak = "chr4-87851000-87851732",
       order = order_SPP1,  up = 150e3, down = 70e3,  ymax = 40,
       atac_max = 15),
  list(gene = "LGALS3", peak = "chr14-54650271-54651173",
       order = order_SPP1,  up = 480e3, down = 10e3,  ymax = 40,
       atac_max = 15)
)

# ==============================================================================
# GENERATE PLOTS
# ==============================================================================
for (spec in plot_specs) {
  # Determine TAM label for filename
  tam_label <- "SPP1_TAMs"

  cat(sprintf("=== Generating %s coverage plot (%s) ===\n", spec$gene, tam_label))

  p <- generate_coverage_plot(
    obj       = TAMs_sub,
    gene      = spec$gene,
    peak      = spec$peak,
    tam_order = spec$order,
    up        = spec$up,
    down      = spec$down,
    ymax      = spec$ymax,
    atac_scale_max = spec$atac_max
  )

  output_file <- file.path(OUTPUT_DIR,
    paste0(tam_label, "_", spec$gene, "_CoveragePlot_", spec$peak, ".pdf"))
  ggsave(p, filename = output_file, device = "pdf", width = 21, height = 12)
  cat("  Saved:", output_file, "\n\n")
}
