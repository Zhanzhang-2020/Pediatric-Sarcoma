library(CytoTalk)

# ==============================================================================
# 1. Parse command-line arguments
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 6) {
  stop("Usage: Rscript 02b_CytoTalk_run_parametric.R ",
       "<working_dir> <type_a> <type_b> ",
       "<cutoff_a> <cutoff_b> <depth>")
}

working_dir <- args[1]
type_a      <- args[2]
type_b      <- args[3]
cutoff_a    <- as.numeric(args[4])
cutoff_b    <- as.numeric(args[5])
depth       <- as.numeric(args[6])
beta_max    <- 300

pair <- paste0(type_a, "_vs_", type_b)

# ==============================================================================
# 2. Read input matrices
# ==============================================================================

dir_in <- file.path(working_dir, "Input")
lst_scrna <- CytoTalk::read_matrix_folder(dir_in)

# ==============================================================================
# 3. Run CytoTalk
# ==============================================================================

dir_out <- file.path(working_dir, "Output", pair)
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

CytoTalk::run_cytotalk(
  lst_scrna,
  type_a,
  type_b,
  dir_out   = dir_out,
  cutoff_a  = cutoff_a,
  cutoff_b  = cutoff_b,
  beta_max  = beta_max,
  cores     = 8,
  depth     = depth
)
