# -- Configuration -----------------------------------------------------------

# ==== USER-DEFINED PATHS (must be set by user) ====
BASE_DIR      <- "/path/to/your/project"           # Project data root
SCATACPRO_DIR <- "/path/to/scATACpro/data"          # scATAC-pro per-sample output directory

# Peak filtering thresholds
MIN_PEAK_SCORE     <- 100  # column V5 (MACS2 score)
MIN_FOLD_ENRICHMENT <- 2   # column V9 (fold enrichment)

# -- Define sample names -----------------------------------------------------
sample.name <- c(
  "AR10", "AR11", "AR12", "ER11", "ER15",
  "EW10", "EW12", "EW13", "EW14",
  "OS12", "OS13", "SS1", "SS3",
  "ER1D", "ER2D", "ER4D", "ER7D",
  "AR1D", "AR2D", "AR2M1", "AR3D", "AR4D",
  "EW6D", "EW5D", "EW4D", "EW3D", "EW2D",
  "OS2D", "OS3D"
)

# -- Filter peaks per sample -------------------------------------------------
for (sample1 in sample.name) {

  input_file  <- file.path(SCATACPRO_DIR, sample1, "output", "peaks", "MACS2",
                           paste0(sample1, "_features_BlacklistRemoved.bed"))
  output_file <- file.path(SCATACPRO_DIR, sample1, "output", "peaks", "MACS2",
                           paste0(sample1, "_features_BlacklistRemoved_filtered.bed"))

  peak_mtx <- read.table(input_file, header = FALSE, row.names = NULL)
  peak_mtx_sub <- peak_mtx[(peak_mtx$V5 > MIN_PEAK_SCORE) &
                            (peak_mtx$V9 > MIN_FOLD_ENRICHMENT), ]

  write.table(peak_mtx_sub, output_file,
              row.names = FALSE, col.names = FALSE)

}
