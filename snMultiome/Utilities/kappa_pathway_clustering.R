library(stats)

# 1. Kappa Score Computation ──────────────────────────────────────────────
compute_kappa <- function(set_a, set_b, universe) {
  N <- length(universe)
  if (N == 0) return(0)

  a <- length(intersect(set_a, set_b))
  b <- length(setdiff(set_a, set_b))
  c <- length(setdiff(set_b, set_a))
  d <- N - length(union(set_a, set_b))

  Oab <- a + d                                          # observed agreement
  Aab <- ((a + b) * (a + c) + (c + d) * (b + d)) / N    # expected agreement
  # Metascape uses 1e-10 epsilon for numerical stability (msbio/stats.py:670)
  kappa <- (Oab - Aab + 1e-10) / (N - Aab + 1e-10)
  return(max(kappa, 0))  # clamp negative to 0
}

# 2. Build Pairwise Kappa Matrix ─────────────────────────────────────────
build_kappa_matrix <- function(gene_lists, universe) {
  n <- length(gene_lists)
  term_ids <- names(gene_lists)
  kappa_mat <- matrix(0, nrow = n, ncol = n,
                      dimnames = list(term_ids, term_ids))

  cat(sprintf("Computing pairwise kappa scores for %d terms...\n", n))
  total_pairs <- n * (n - 1) / 2

  pair_count <- 0
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      k <- compute_kappa(gene_lists[[i]], gene_lists[[j]], universe)
      kappa_mat[i, j] <- k
      kappa_mat[j, i] <- k
      pair_count <- pair_count + 1
    }
    if (i %% 50 == 0) {
      cat(sprintf("  ... processed %d / %d terms (%.0f%% of pairs)\n",
                  i, n, pair_count / total_pairs * 100))
    }
  }
  diag(kappa_mat) <- 1
  cat(sprintf("Done. %d pairwise comparisons computed.\n", pair_count))
  return(kappa_mat)
}

# 3. Hierarchical Clustering ─────────────────────────────────────────────
cluster_terms <- function(kappa_mat, kappa_threshold = 0.3, method = "average") {
  # Convert similarity to distance
  dist_mat <- as.dist(1 - kappa_mat)

  # Hierarchical clustering
  hc <- hclust(dist_mat, method = method)

  # Cut at distance = 1 - kappa_threshold
  clusters <- cutree(hc, h = 1 - kappa_threshold)

  cat(sprintf("Clustering with kappa threshold = %.2f:\n", kappa_threshold))
  cat(sprintf("  %d terms -> %d clusters\n", length(clusters), max(clusters)))
  return(clusters)
}

# 4. Select Representative Terms ─────────────────────────────────────────
select_representatives <- function(enrichment_df, clusters) {
  enrichment_df$ClusterID <- clusters[enrichment_df$TermID]

  # For each cluster, find the term with the most negative LogP
  result <- do.call(rbind, lapply(split(enrichment_df, enrichment_df$ClusterID), function(grp) {
    rep_idx <- which.min(grp$LogP)
    rep_row <- grp[rep_idx, , drop = FALSE]
    rep_row$ClusterSize <- nrow(grp)
    rep_row$IsRepresentative <- TRUE

    # List all member terms
    rep_row$MemberTerms <- paste(grp$TermID, collapse = "; ")
    rep_row$MemberDescriptions <- paste(grp$Description, collapse = "; ")
    return(rep_row)
  }))

  rownames(result) <- NULL
  result <- result[order(result$LogP), ]  # sort by significance

  cat(sprintf("Selected %d representative terms from %d clusters\n",
              nrow(result), max(clusters)))
  return(result)
}

# 5. Main Pipeline ───────────────────────────────────────────────────────
run_kappa_clustering <- function(enrichment_df,
                                  universe_genes = NULL,
                                  kappa_threshold = 0.3,
                                  linkage = "average",
                                  max_terms = 2000) {

  cat("=== Kappa-Based Pathway Term Clustering ===\n\n")

  # Cap number of terms (Metascape default: top 2000 by LogP)
  if (!is.null(max_terms) && nrow(enrichment_df) > max_terms) {
    enrichment_df <- enrichment_df[order(enrichment_df$LogP), ]
    cat(sprintf("Capping to top %d terms (of %d) by LogP\n",
                max_terms, nrow(enrichment_df)))
    enrichment_df <- enrichment_df[1:max_terms, ]
  }

  # Parse gene lists
  gene_lists <- setNames(
    lapply(enrichment_df$GeneID, function(x) {
      unlist(strsplit(as.character(x), "\\|"))
    }),
    enrichment_df$TermID
  )

  # Define universe
  if (is.null(universe_genes)) {
    universe_genes <- unique(unlist(gene_lists))
    cat(sprintf("Universe: %d unique genes from input terms\n", length(universe_genes)))
  } else {
    cat(sprintf("Universe: %d genes provided\n", length(universe_genes)))
  }

  # Build kappa matrix
  kappa_mat <- build_kappa_matrix(gene_lists, universe_genes)

  # Cluster
  dist_mat <- as.dist(1 - kappa_mat)
  hc <- hclust(dist_mat, method = linkage)
  clusters <- cutree(hc, h = 1 - kappa_threshold)

  cat(sprintf("\nClustering: %d terms -> %d non-redundant clusters\n",
              length(clusters), max(clusters)))

  # Select representatives
  enrichment_df$ClusterID <- clusters[enrichment_df$TermID]
  representatives <- select_representatives(enrichment_df, clusters)

  cat(sprintf("\n=== Done: %d representative terms selected ===\n", nrow(representatives)))

  return(list(
    representatives = representatives,
    all_terms = enrichment_df,
    kappa_matrix = kappa_mat,
    hclust_obj = hc
  ))
}
