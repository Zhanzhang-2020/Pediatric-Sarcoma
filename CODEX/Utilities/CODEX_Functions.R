#' Custom normalization for CODEX data
#'
#' @param object     Seurat object with a CODEX assay.
#' @param normalization.method  One of "zscore", "arcsinh", or any method
#'                              accepted by Seurat::NormalizeData().
#' @param cofactor   Cofactor for arcsinh transformation (default 5).
#' @return Seurat object with normalised data written to the data slot.
CustomNormalizeData <- function(object,
                                normalization.method = "zscore",
                                cofactor = 5) {
  if (normalization.method == "zscore") {
    marker_means <- colMeans(object@assays[[1]]$counts)
    marker_sd    <- apply(object@assays[[1]]$counts, 2, sd)
    object@assays[[1]]$data <- t(t(object@assays[[1]]$counts) - marker_means) / marker_sd
  } else if (normalization.method == "arcsinh") {
    object@assays[[1]]$data <- asinh(object@assays[[1]]$counts / cofactor)
  } else {
    normalized_data <- Seurat::NormalizeData(object, normalization.method = normalization.method)
    object@assays[[1]]$data <- normalized_data
  }
  return(object)
}
