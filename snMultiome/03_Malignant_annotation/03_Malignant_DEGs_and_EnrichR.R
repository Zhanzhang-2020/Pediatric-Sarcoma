library(Seurat)
library(data.table)
library(ggplot2)
library(dplyr)
library(enrichR)
library(viridis)
library(pheatmap)
library(RColorBrewer)
library(stringr)
library(ComplexHeatmap)
library(circlize)

BASE_DIR    <- "/path/to/your/snMultiome"
SCRIPT_DIR  <- "/path/to/your/Scripts"   # path to the publication Scripts/ directory
TUMOR_DIR   <- "/path/to/your/tumor_dir"   # directory with annotated malignant objects (from Step 02)
FINAL_BASE  <- file.path(TUMOR_DIR, "Final_results")
source(file.path(SCRIPT_DIR, "Utilities", "kappa_pathway_clustering.R"))

# ============================================================================
# Subtype-specific parameters
# ============================================================================

deg_params <- list(
  RMS = list(
    cluster_col = "New_Annotation",
    pct_threshold = 0.1,
    fc_threshold = 0.75
  ),
  EWS = list(
    cluster_col = "New_Annotation",
    pct_threshold = 0.1,
    fc_threshold = 0.75
  ),
  OS = list(
    cluster_col = "New_Annotation",
    pct_threshold = 0.1,
    fc_threshold = 0.75
  ),
  SS = list(
    cluster_col = "New_Annotation",
    pct_threshold = 0.1,
    fc_threshold = 0.75
  )
)


final_combos <- list(
  RMS = list(
    combo = 'RMS',
    all_states = c("RMS_Mesenchymal", "RMS_Myogenesis_1", "RMS_Myogenesis_2",
                   "RMS_Proliferative_2", "RMS_Proliferative_1",
                   "RMS_Neural", "RMS_Hypoxia"),
    col_order = c("RMS_Mesenchymal", "RMS_Hypoxia", "RMS_Neural",
                  "RMS_Proliferative_1", "RMS_Proliferative_2")
  ),
  EWS = list(
    combo = 'EWS',
    all_states = c("EWS_Neural_1", "EWS_Neural_2", "EWS_Proliferative",
                   "EWS_Hypoxia", "EWS_Collagen", "EWS_Translation"),
    col_order = c("EWS_Hypoxia", "EWS_Neural_1", "EWS_Neural_2",
                  "EWS_Proliferative", "EWS_Translation")
  ),
  OS = list(
    combo = 'OS',
    all_states = c("OS_Hypoxia", "OS_Interferon", "OS_Mesenchymal",
                   "OS_OXPHOS", "OS_Proliferative", "OS_Translation", "OS_Neural"),
    col_order = c("OS_Mesenchymal", "OS_Hypoxia", "OS_Neural",
                  "OS_Proliferative", "OS_Translation", "OS_Interferon")
  ),
  SS = list(
    combo = 'SS',
    all_states = c("SS_Proliferative","SS_Neural_1", "SS_Interferon", "SS_Hypoxia",
                   "SS_Mesenchymal", "SS_Neural_2", "SS_Heparan"),
    col_order = c("SS_Mesenchymal", "SS_Hypoxia", "SS_Neural_1",
                  "SS_Neural_2", "SS_Proliferative", "SS_Interferon")
  )
)


# DEG thresholds for kappa analysis
kappa_deg_thresholds <- list(
  RMS = list(pct1 = 0.1, log2fc = 0.75),
  EWS = list(pct1 = 0.1, log2fc = 0.75),
  OS  = list(pct1 = 0.1, log2fc = 0.75),
  SS  = list(pct1 = 0.1, log2fc = 0.75)
)

# EnrichR databases used for kappa pathway analysis
kappa_databases  <- c("MSigDB_Hallmark_2020", "GO_Biological_Process_2023", "Reactome_2022")
kappa_db_prefixes <- c("Hallmark", "GO_BP", "Reactome")
names(kappa_db_prefixes) <- kappa_databases

# ============================================================================
# Part 1: Find DEGs
# ============================================================================
SUBTYPE <- "RMS"  # Change to: "RMS", "EWS", "OS", or "SS"

input_paths <- list(
  RMS = file.path(TUMOR_DIR, "RMS/RNA_combine_RMS_integrated_onlyTumor.rds"),
  EWS = file.path(TUMOR_DIR, "EWS/RNA_combine_EWS_integrated_onlyTumor.rds"),
  OS  = file.path(TUMOR_DIR, "OS/RNA_combine_OS_integrated_onlyTumor.rds"),
  SS  = file.path(TUMOR_DIR, "SS/RNA_combine_SS_integrated_onlyTumor.rds")
)

params <- deg_params[[SUBTYPE]]
seurat_obj <- readRDS(input_paths[[SUBTYPE]])

DefaultAssay(seurat_obj) <- "RNA"
Idents(seurat_obj) <- params$cluster_col

de.marker <- FindAllMarkers(
  seurat_obj,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.25,
  slot = "data",
  max.cells.per.ident = 50000
)

# Filter significant DEGs
de.marker <- de.marker[de.marker$p_val_adj < 0.05, ]
de.marker <- de.marker[order(de.marker$cluster, -de.marker$avg_log2FC), ]

# Apply subtype-specific thresholds for downstream use
de.marker_sub <- de.marker[de.marker$pct.1 > params$pct_threshold, ]
de.marker_sub <- de.marker_sub[de.marker_sub$avg_log2FC > params$fc_threshold, ]

print(table(de.marker_sub$cluster))

# Save DEGs
deg_dir <- file.path(TUMOR_DIR, SUBTYPE)
dir.create(deg_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(de.marker_sub, file.path(deg_dir, paste0("DEGs_Malignant_", SUBTYPE, "_final.rds")))
write.csv(de.marker_sub, file.path(deg_dir, paste0("DEGs_Malignant_", SUBTYPE, "_final.csv")),
          row.names = FALSE)

# ============================================================================
# Part 2: EnrichR pathway analysis
# ============================================================================
setEnrichrSite("Enrichr")
sele.dbs <- c("GO_Biological_Process_2023",
              "Reactome_2022", "MSigDB_Hallmark_2020")

fig_dir <- file.path(TUMOR_DIR, SUBTYPE, "RNA/Malignant/btw_clusters")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

target_clusters <- unique(as.character(de.marker_sub$cluster))

for (cell_cluster in target_clusters) {
  genes <- unique(de.marker_sub[de.marker_sub$cluster == cell_cluster, ]$gene)

  enriched_res <- enrichr(genes, sele.dbs)
  if (is.null(enriched_res)) {
    next
  }

  for (db in names(enriched_res)) {
    res <- data.table(enriched_res[[db]])
    res[, "Count" := as.numeric(unlist(strsplit(Overlap, "/", fixed = TRUE))[1]),
        by = Overlap]
    res <- res[order(P.value)]
    res[, "score" := -log10(P.value)]

    tmp <- res[Count >= 3 & P.value < 0.05]
    tmp <- tmp[order(P.value)]
    nmax <- min(15, nrow(tmp))
    if (nmax == 0) next

    pic.height <- ifelse(nmax < 5, 2, ifelse(nmax < 10, 5, 8))
    tmp <- tmp[1:nmax, ]
    tmp$Term <- factor(tmp$Term, levels = rev(tmp$Term))

    p0 <- ggplot(tmp, aes(Term, score, fill = score)) +
      geom_bar(stat = "identity") +
      coord_flip() + scale_fill_viridis(option = "D") +
      labs(x = "", title = paste0(db, ": ", cell_cluster),
           y = "-log10(pvalue)") +
      guides(fill = guide_legend(title = "-log10(pvalue)")) +
      theme_classic() + theme(axis.text.y = element_text(size = 12))

    db_dir <- file.path(fig_dir, paste0("enrichR_", db))
    dir.create(db_dir, showWarnings = FALSE, recursive = TRUE)
    filekey <- file.path(db_dir, paste0(db, "_", cell_cluster, "_seurat"))

    ggsave(p0, filename = paste0(filekey, ".pdf"),
           device = "pdf", width = 12, height = pic.height)
    fwrite(res[Count >= 3 & P.value < 0.05], sep = "\t",
           file = paste0(filekey, ".tsv"))
  }
}

# ============================================================================
# Shared Helper Functions (used by Parts 3 and 4)
# ============================================================================

#' Load and filter EnrichR TSV files
load_enrichr_tsvs_merge <- function(combo_dir, states, padj_cutoff = 0.05, count_min = 3) {
  all_results <- list()
  for (db in kappa_databases) {
    db_prefix <- kappa_db_prefixes[db]
    db_dir <- file.path(combo_dir, "EnrichR", paste0("enrichR_", db))
    if (!dir.exists(db_dir)) next

    for (state in states) {
      tsv_file <- file.path(db_dir, paste0(db, "_", state, "_seurat.tsv"))
      if (!file.exists(tsv_file)) next
      dt <- tryCatch(fread(tsv_file, sep = "\t"), error = function(e) NULL)
      if (is.null(dt) || nrow(dt) == 0) next
      dt <- dt[Adjusted.P.value < padj_cutoff & Count >= count_min]
      if (nrow(dt) == 0) next
      dt[, Term := gsub("\\s*\\(GO:\\d+\\)\\s*$", "", Term)]
      dt[, Term := trimws(str_to_title(Term))]
      dt[, Term_2 := paste0(db_prefix, "_", Term)]
      dt[, cell_state_2 := state]
      dt[, database := db]
      all_results[[length(all_results) + 1]] <- dt[, .(Term, Term_2, Adjusted.P.value,
                                                        Genes, Count, cell_state_2, database)]
    }
  }
  if (length(all_results) == 0) return(NULL)
  rbindlist(all_results)
}

#' Strip database prefix from Term_2 to get base name
get_base_name <- function(term_ids) {
  bn <- term_ids
  bn <- gsub("^Hallmark_", "", bn)
  bn <- gsub("^GO_BP_", "", bn)
  bn <- gsub("^Reactome_", "", bn)
  bn <- gsub("\\s+R-Hsa-\\d+$", "", bn)
  trimws(bn)
}

#' merge terms with same base name across databases into one cluster
force_merge_cross_db <- function(clusters, enrichment_df) {
  term_ids <- names(clusters)
  base_names <- get_base_name(term_ids)
  logp_lookup <- setNames(enrichment_df$LogP, enrichment_df$TermID)
  n_merged <- 0
  for (bn in unique(base_names)) {
    idx <- which(base_names == bn)
    if (length(idx) <= 1) next
    terms_in_group <- term_ids[idx]
    logps <- logp_lookup[terms_in_group]
    best_term <- terms_in_group[which.min(logps)]
    target_cluster <- clusters[best_term]
    old_clusters <- unique(clusters[terms_in_group])
    if (length(old_clusters) > 1) {
      clusters[terms_in_group] <- target_cluster
      n_merged <- n_merged + length(idx)
    }
  }
  cat(sprintf("  merged: %d terms reassigned across cross-DB duplicates\n", n_merged))
  return(clusters)
}

#' Recursively split clusters with >max_size terms at stricter kappa
split_mega_clusters <- function(clusters, kappa_mat, max_size = 50, step = 0.05) {
  cluster_sizes <- table(clusters)
  mega_ids <- as.integer(names(cluster_sizes[cluster_sizes > max_size]))
  if (length(mega_ids) == 0) {
    cat(sprintf("  No mega-clusters (all <= %d terms)\n", max_size))
    return(clusters)
  }
  max_cid <- max(clusters)
  for (cid in mega_ids) {
    members <- names(clusters[clusters == cid])
    n_members <- length(members)
    sub_kappa <- kappa_mat[members, members, drop = FALSE]
    sub_dist <- as.dist(1 - sub_kappa)
    sub_hc <- hclust(sub_dist, method = "average")
    if (is.unsorted(sub_hc$height)) sub_hc$height <- sort(sub_hc$height)
    split_kappa <- NA
    for (new_kappa in seq(0.35, 0.95, by = step)) {
      sub_clusters <- cutree(sub_hc, h = 1 - new_kappa)
      if (all(table(sub_clusters) <= max_size)) { split_kappa <- new_kappa; break }
    }
    if (is.na(split_kappa)) { sub_clusters <- cutree(sub_hc, h = 0.05); split_kappa <- 0.95 }
    new_ids <- sub_clusters + max_cid
    clusters[members] <- new_ids
    max_cid <- max_cid + max(sub_clusters)
    cat(sprintf("  Split mega-cluster %d (%d terms) -> %d sub-clusters (kappa=%.2f, max=%d)\n",
                cid, n_members, max(sub_clusters), split_kappa, max(table(sub_clusters))))
  }
  return(clusters)
}

#' Select top-N terms per state (best padj per kappa cluster)
select_top_per_state <- function(enrichr_dt, cluster_assignments, states, top_n = 10) {
  selected_terms <- list()
  for (state in states) {
    state_dt <- enrichr_dt[cell_state_2 == state]
    if (nrow(state_dt) == 0) next
    state_best <- state_dt[, .(best_padj = min(Adjusted.P.value)), by = Term_2]
    state_best[, ClusterID := cluster_assignments[Term_2]]
    state_best <- state_best[!is.na(ClusterID)]
    state_dedup <- state_best[, .SD[which.min(best_padj)], by = ClusterID]
    state_dedup <- state_dedup[order(best_padj)]
    state_top <- head(state_dedup, top_n)
    cat(sprintf("    %s: %d sig terms -> %d clusters -> top %d\n",
                state, nrow(state_best), nrow(state_dedup), nrow(state_top)))
    selected_terms[[state]] <- state_top$Term_2
  }
  final_terms <- unique(unlist(selected_terms))
  cat(sprintf("    Union: %d unique terms for heatmap\n", length(final_terms)))
  return(list(final_terms = final_terms, per_state = selected_terms))
}

#' Convert kappa Term_2 labels to display format
kappa_term_to_display <- function(term, max_chars = 90) {
  out <- term
  out <- sub("^Hallmark_", "MSigDB_", out)
  out <- sub("^GO_BP_", "GO_", out)
  too_long <- nchar(out) > max_chars
  out[too_long] <- paste0(substr(out[too_long], 1, max_chars - 3), "...")
  return(out)
}

# ============================================================================
# Part 3: Per-subtype kappa-clustered pathway heatmap
# ============================================================================
# Reads pre-computed EnrichR results and DEGs.

kappa_threshold  <- 0.30
padj_cutoff      <- 0.05
count_min        <- 3
score_cap        <- 10
top_n_per_state  <- 10
max_cluster_size <- 50

combo_config <- final_combos[[SUBTYPE]]
combo_dir <- file.path(FINAL_BASE, combo_config$combo)
states <- combo_config$col_order

cat(sprintf("\n=== Part 3: Kappa heatmap for %s (%s) ===\n", SUBTYPE, combo_config$combo))
cat(sprintf("States (%d): %s\n", length(states), paste(states, collapse = ", ")))

# Step 1: Load EnrichR TSVs
enrichr_dt <- load_enrichr_tsvs_merge(combo_dir, combo_config$all_states,
                                       padj_cutoff = padj_cutoff, count_min = count_min)

if (!is.null(enrichr_dt)) {
  # Step 2: Pool gene lists per term, compute min log10(padj)
  term_genes <- enrichr_dt[, {
    all_genes <- unique(unlist(strsplit(Genes, ";")))
    all_genes <- trimws(all_genes)
    all_genes <- all_genes[all_genes != ""]
    list(GeneID = paste(all_genes, collapse = "|"),
         LogP   = min(log10(Adjusted.P.value)))
  }, by = Term_2]

  enrichment_df <- data.frame(
    TermID      = term_genes$Term_2,
    Description = term_genes$Term_2,
    LogP        = term_genes$LogP,
    GeneID      = term_genes$GeneID,
    stringsAsFactors = FALSE
  )

  # Step 3: Load DEG universe
  deg_file <- file.path(combo_dir, "DEGs",
                        paste0(combo_config$combo, "_log2fc075.rds"))
  cat(sprintf("  Loading DEGs from: %s\n", deg_file))
  degs <- readRDS(deg_file)
  thresh <- kappa_deg_thresholds[[SUBTYPE]]
  degs <- degs[degs$pct.1 > thresh$pct1, ]
  degs <- degs[degs$avg_log2FC > thresh$log2fc, ]
  universe_genes <- unique(degs$gene)
  cat(sprintf("  Universe: %d DEG genes (log2FC > %g, pct.1 > %g)\n",
              length(universe_genes), thresh$log2fc, thresh$pct1))

  # Cap at 2000 terms
  if (nrow(enrichment_df) > 2000) {
    enrichment_df <- enrichment_df[order(enrichment_df$LogP), ]
    enrichment_df <- enrichment_df[1:2000, ]
  }

  if (nrow(enrichment_df) >= 3) {
    # Step 4: Build kappa matrix and cluster
    gene_lists <- setNames(
      lapply(enrichment_df$GeneID, function(x) unlist(strsplit(as.character(x), "\\|"))),
      enrichment_df$TermID
    )
    kappa_mat <- build_kappa_matrix(gene_lists, universe_genes)
    dist_mat <- as.dist(1 - kappa_mat)
    hc <- hclust(dist_mat, method = "average")
    if (is.unsorted(hc$height)) hc$height <- sort(hc$height)
    clusters <- cutree(hc, h = 1 - kappa_threshold)

    # Step 5: merge cross-DB same-name terms
    clusters <- force_merge_cross_db(clusters, enrichment_df)

    # Step 6: Split mega-clusters
    clusters <- split_mega_clusters(clusters, kappa_mat, max_size = max_cluster_size)

    # Step 7: Per-state top-10 selection
    selection <- select_top_per_state(enrichr_dt, clusters, states,
                                      top_n = top_n_per_state)

    if (length(selection$final_terms) > 0) {
      # Step 8: Build -log10(padj) score matrix (cap at 10)
      heatmap_terms <- selection$final_terms
      mat <- matrix(0, nrow = length(heatmap_terms), ncol = length(states),
                    dimnames = list(heatmap_terms, states))
      for (i in seq_along(heatmap_terms)) {
        term <- heatmap_terms[i]
        term_rows <- enrichr_dt[Term_2 == term]
        for (j in seq_along(states)) {
          state <- states[j]
          state_rows <- term_rows[cell_state_2 == state]
          if (nrow(state_rows) > 0) {
            best_padj <- min(state_rows$Adjusted.P.value)
            if (best_padj < padj_cutoff) mat[i, j] <- -log10(best_padj)
          }
        }
      }
      mat[mat > score_cap] <- score_cap

      # Step 9: Row ordering by state then rank
      top10_details <- rbindlist(lapply(names(selection$per_state), function(state) {
        data.table(cell_state = state, Term_2 = selection$per_state[[state]],
                   rank = seq_along(selection$per_state[[state]]))
      }))
      top10_details$cell_state <- factor(top10_details$cell_state, levels = states)
      top10_details <- top10_details[order(top10_details$cell_state, top10_details$rank)]
      row_order_terms <- unique(top10_details$Term_2)
      row_order_terms <- intersect(row_order_terms, rownames(mat))
      mat <- mat[row_order_terms, , drop = FALSE]

      # Convert labels to display format
      rownames(mat) <- kappa_term_to_display(rownames(mat))

      # Step 10: Generate pheatmap
      kappa_dir <- file.path(combo_dir, "Kappa_030")
      dir.create(kappa_dir, recursive = TRUE, showWarnings = FALSE)

      max_label_len <- max(nchar(rownames(mat)))
      dynamic_width <- max(10, 10 + (max_label_len - 70) * 0.04)

      out_file <- file.path(kappa_dir,
                            sprintf("Kappa030_%s_heatmap_enrichr_Padj005.pdf", SUBTYPE))
      aa <- pheatmap(mat, na_col = "white", border_color = NA,
                     main = paste0(SUBTYPE, " - enrichR: MSigDB+GO+Reactome (Padj < 0.05)"),
                     cluster_rows = FALSE, cluster_cols = FALSE, angle_col = 45)
      ggsave(aa, filename = out_file, device = "pdf",
             width = dynamic_width, height = 13)
      cat(sprintf("  Saved heatmap: %s\n", out_file))
    }
  }
}

# ============================================================================
# Part 4: Combined cross-subtype pathway heatmap
# ============================================================================
# It reads pre-computed EnrichR and DEG results.

cat("\n=== Part 4: Combined cross-subtype heatmap ===\n")

# Additional helper: Load EnrichR TSVs without Genes column
load_enrichr_tsvs_final <- function(config) {
  combo_dir_local <- file.path(FINAL_BASE, config$combo)
  all_results <- list()
  for (db in kappa_databases) {
    db_prefix <- kappa_db_prefixes[db]
    db_dir <- file.path(combo_dir_local, "EnrichR", paste0("enrichR_", db))
    if (!dir.exists(db_dir)) next
    for (state in config$all_states) {
      tsv_file <- file.path(db_dir, paste0(db, "_", state, "_seurat.tsv"))
      if (!file.exists(tsv_file)) next
      dt <- tryCatch(fread(tsv_file, sep = "\t"), error = function(e) NULL)
      if (is.null(dt) || nrow(dt) == 0) next
      dt <- dt[Adjusted.P.value < padj_cutoff & Count >= count_min]
      if (nrow(dt) == 0) next
      dt[, Term := gsub("\\s*\\(GO:\\d+\\)\\s*$", "", Term)]
      dt[, Term := trimws(str_to_title(Term))]
      dt[, Term_2 := paste0(db_prefix, "_", Term)]
      dt[, cell_state_2 := state]
      all_results[[length(all_results) + 1]] <- dt[, .(Term_2, Adjusted.P.value, cell_state_2)]
    }
  }
  if (length(all_results) == 0) return(NULL)
  rbindlist(all_results)
}

# Build -log10(padj) score matrix for one subtype
build_matrix <- function(subtype, target_terms, col_states) {
  config <- final_combos[[subtype]]
  enrichr_dt_local <- load_enrichr_tsvs_final(config)
  mat <- matrix(0, nrow = length(target_terms), ncol = length(col_states),
                dimnames = list(target_terms, col_states))
  if (is.null(enrichr_dt_local)) return(mat)
  for (i in seq_along(target_terms)) {
    term <- target_terms[i]
    term_rows <- enrichr_dt_local[Term_2 == term]
    for (j in seq_along(col_states)) {
      state <- col_states[j]
      state_rows <- term_rows[cell_state_2 == state]
      if (nrow(state_rows) > 0) {
        best_padj <- min(state_rows$Adjusted.P.value)
        if (best_padj < padj_cutoff) mat[i, j] <- -log10(best_padj)
      }
    }
  }
  mat[mat > 8] <- 8  # cap at 8 for combined heatmap
  return(mat)
}

# Recurrent pathway groups across subtypes
recurrent_groups <- list(
  Mesenchymal   = c("RMS_Mesenchymal", "OS_Mesenchymal", "SS_Mesenchymal"),
  Hypoxia       = c("RMS_Hypoxia", "EWS_Hypoxia", "OS_Hypoxia", "SS_Hypoxia"),
  Neural        = c("RMS_Neural", "EWS_Neural_1", "EWS_Neural_2",
                     "OS_Neural", "SS_Neural_1", "SS_Neural_2"),
  Proliferative = c("RMS_Proliferative_1", "RMS_Proliferative_2",
                     "EWS_Proliferative", "OS_Proliferative", "SS_Proliferative"),
  Translation   = c("EWS_Translation", "OS_Translation"),
  Interferon    = c("OS_Interferon", "SS_Interferon")
)

# Map states -> subtype
state_to_subtype <- character(0)
for (st in names(final_combos)) {
  for (s in final_combos[[st]]$all_states) {
    state_to_subtype[s] <- st
  }
}

# Load EnrichR TSVs with genes for all subtypes
enrichr_with_genes <- list()
for (st in c("RMS", "EWS", "OS", "SS")) {
  config <- final_combos[[st]]
  combo_dir_st <- file.path(FINAL_BASE, config$combo)
  enrichr_with_genes[[st]] <- load_enrichr_tsvs_merge(
    combo_dir_st, config$all_states, padj_cutoff = padj_cutoff, count_min = count_min)
  if (!is.null(enrichr_with_genes[[st]])) {
    enrichr_with_genes[[st]][, Subtype := st]
    cat(sprintf("  %s enrichR (with genes): %d rows\n", st, nrow(enrichr_with_genes[[st]])))
  }
}

# Load DEG files for universe construction
deg_genes <- list()
for (st in c("RMS", "EWS", "OS", "SS")) {
  combo <- final_combos[[st]]$combo
  deg_file <- file.path(FINAL_BASE, combo, "DEGs", paste0(combo, "_log2fc075.rds"))
  if (file.exists(deg_file)) {
    degs <- readRDS(deg_file)
    if ("pct.1" %in% colnames(degs) && "avg_log2FC" %in% colnames(degs)) {
      degs <- degs[degs$pct.1 > 0.1 & degs$avg_log2FC > 0.75, ]
    }
    deg_genes[[st]] <- unique(degs$gene)
    cat(sprintf("  %s DEGs: %d genes\n", st, length(deg_genes[[st]])))
  } else {
    deg_genes[[st]] <- character(0)
  }
}

# Per-group kappa clustering
approach2_terms <- character(0)
approach2_groups <- character(0)
approach2_group_reps <- list()

for (grp in names(recurrent_groups)) {
  grp_states <- recurrent_groups[[grp]]
  cat(sprintf("\n--- Group: %s ---\n", grp))

  # Collect significant terms from relevant states across subtypes
  grp_enrichr <- list()
  grp_subtypes <- character(0)
  for (st in c("RMS", "EWS", "OS", "SS")) {
    relevant_states <- intersect(grp_states, final_combos[[st]]$all_states)
    if (length(relevant_states) == 0) next
    dt <- enrichr_with_genes[[st]]
    if (is.null(dt)) next
    dt_grp <- dt[cell_state_2 %in% relevant_states]
    if (nrow(dt_grp) > 0) {
      grp_enrichr[[st]] <- dt_grp
      grp_subtypes <- c(grp_subtypes, st)
    }
  }

  if (length(grp_enrichr) == 0) { cat("  No data, skipping\n"); next }
  all_grp <- rbindlist(grp_enrichr, fill = TRUE)

  # Filter to terms in >=2 subtypes
  term_subtype_counts <- all_grp[, .(N_subtypes = uniqueN(Subtype)), by = Term_2]
  terms_pass <- term_subtype_counts[N_subtypes >= 2]$Term_2
  cat(sprintf("  Terms in >=2 subtypes: %d (of %d)\n", length(terms_pass), nrow(term_subtype_counts)))
  if (length(terms_pass) == 0) { cat("  Skipping\n"); next }

  all_grp_filtered <- all_grp[Term_2 %in% terms_pass]

  # Aggregate per Term_2: union genes, min logP, mean -log10 padj
  term_agg <- all_grp_filtered[, {
    all_genes <- unique(unlist(strsplit(Genes, ";")))
    all_genes <- trimws(all_genes)
    all_genes <- all_genes[all_genes != ""]
    list(GeneID = paste(all_genes, collapse = "|"),
         LogP = min(log10(Adjusted.P.value)),
         avg_neg_log10_padj = mean(-log10(Adjusted.P.value)))
  }, by = Term_2]
  term_agg <- merge(term_agg, term_subtype_counts, by = "Term_2", all.x = TRUE)

  enrichment_df_grp <- data.frame(
    TermID = term_agg$Term_2, Description = term_agg$Term_2,
    LogP = term_agg$LogP, GeneID = term_agg$GeneID,
    stringsAsFactors = FALSE
  )

  # Universe from DEGs of all involved subtypes
  universe <- unique(unlist(deg_genes[grp_subtypes]))
  cat(sprintf("  DEG universe: %d genes\n", length(universe)))

  # Kappa clustering
  kappa_result <- run_kappa_clustering(enrichment_df_grp, universe_genes = universe,
                                        kappa_threshold = 0.30, linkage = "average")
  kappa_mat_grp <- kappa_result$kappa_matrix
  hc_grp <- kappa_result$hclust_obj
  if (is.unsorted(hc_grp$height)) hc_grp$height <- sort(hc_grp$height)
  clusters_grp <- cutree(hc_grp, h = 1 - 0.30)

  clusters_grp <- force_merge_cross_db(clusters_grp, enrichment_df_grp)
  clusters_grp <- split_mega_clusters(clusters_grp, kappa_mat_grp, max_size = 50)

  # Per-cluster representative: rank by N_subtypes desc, avg enrichment desc
  term_ranking <- term_agg[Term_2 %in% names(clusters_grp)]
  term_ranking[, ClusterID := clusters_grp[Term_2]]
  cluster_reps <- term_ranking[order(-N_subtypes, -avg_neg_log10_padj)][
    , .SD[1], by = ClusterID]
  cluster_reps <- cluster_reps[order(-N_subtypes, -avg_neg_log10_padj)]

  # Keep top-5 per group
  group_top5 <- head(cluster_reps, 5)
  new_terms <- setdiff(group_top5$Term_2, approach2_terms)
  approach2_terms <- c(approach2_terms, new_terms)
  approach2_groups <- c(approach2_groups, rep(grp, length(new_terms)))
  approach2_group_reps[[grp]] <- cluster_reps
  cat(sprintf("  Top-5: %d new terms\n", length(new_terms)))
}

cat(sprintf("\n Top-5: %d terms \n", length(approach2_terms)))

group_order <- c("Proliferative","Mesenchymal", "Neural", "Hypoxia", "Translation", "Interferon")
reorder_idx <- order(match(approach2_groups, group_order))
approach2_terms  <- approach2_terms[reorder_idx]
approach2_groups <- approach2_groups[reorder_idx]

approach2_col_order <- list(
  RMS = c("RMS_Proliferative_1", "RMS_Proliferative_2",
    "RMS_Mesenchymal", "RMS_Neural",
          "RMS_Hypoxia"),
  EWS = c("EWS_Proliferative",
    "EWS_Neural_1", "EWS_Neural_2",
          "EWS_Hypoxia", "EWS_Translation"),
  OS  = c("OS_Proliferative",
    "OS_Mesenchymal", "OS_Neural", "OS_Hypoxia",
          "OS_Translation", "OS_Interferon"),
  SS  = c("SS_Proliferative",
    "SS_Mesenchymal", "SS_Neural_1", "SS_Neural_2",
          "SS_Hypoxia", "SS_Interferon")
)

# Build score matrices per subtype
cat("Building Top-5 matrices...\n")
approach2_mats <- list()
for (st in c("RMS", "EWS", "OS", "SS")) {
  cols <- approach2_col_order[[st]]
  approach2_mats[[st]] <- build_matrix(st, approach2_terms, cols)
  rownames(approach2_mats[[st]]) <- kappa_term_to_display(rownames(approach2_mats[[st]]))
  cat(sprintf("  %s: %d rows x %d cols\n", st,
              nrow(approach2_mats[[st]]), ncol(approach2_mats[[st]])))
}

# Pathway category colors for row annotation
group_to_category <- c(
  "Mesenchymal" = "Mesenchymal-like", "Hypoxia" = "Hypoxia",
  "Neural" = "Neural-like", "Proliferative" = "Proliferative",
  "Translation" = "Translation", "Interferon" = "Interferon"
)
category_color_map <- c(
  "Mesenchymal-like" = "#00A651", "Hypoxia" = "#00AEEF",
  "Neural-like" = "#EC008C", "Proliferative" = "#F7941E",
  "Translation" = "#21409A", "Interferon" = "#D7DF23"
)

categories <- group_to_category[approach2_groups]
cat_colors <- category_color_map[unique(categories)]

row_ha <- rowAnnotation(
  Category = categories,
  col = list(Category = cat_colors),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  width = unit(5, "mm")
)

# ComplexHeatmap: 4 side-by-side heatmaps
col_fun <- colorRamp2(c(0, 4, 8), c("blue", "white", "red"))

RMS_HM <- Heatmap(approach2_mats$RMS, name = "-log10(p.adj)", column_title = "RMS",
                   col = col_fun, cluster_rows = FALSE, cluster_columns = FALSE,
                   show_row_names = FALSE, show_heatmap_legend = FALSE,
                   use_raster = FALSE,
                   column_names_gp = gpar(fontsize = 5), column_names_rot = 45)
EWS_HM <- Heatmap(approach2_mats$EWS, name = "-log10(p.adj)_EWS", column_title = "EWS",
                   col = col_fun, cluster_rows = FALSE, cluster_columns = FALSE,
                   show_row_names = FALSE, show_heatmap_legend = FALSE,
                   use_raster = FALSE,
                   column_names_gp = gpar(fontsize = 5), column_names_rot = 45)
OS_HM  <- Heatmap(approach2_mats$OS, name = "-log10(p.adj)_OS", column_title = "OS",
                   col = col_fun, cluster_rows = FALSE, cluster_columns = FALSE,
                   show_row_names = FALSE, show_heatmap_legend = FALSE,
                   use_raster = FALSE,
                   column_names_gp = gpar(fontsize = 5), column_names_rot = 45)
SS_HM  <- Heatmap(approach2_mats$SS, name = "-log10(p.adj)_SS", column_title = "SS",
                   col = col_fun, cluster_rows = FALSE, cluster_columns = FALSE,
                   show_row_names = TRUE, row_names_side = "right",
                   row_names_gp = gpar(fontsize = 5),
                   show_heatmap_legend = FALSE, use_raster = FALSE,
                   column_names_gp = gpar(fontsize = 5), column_names_rot = 45)

# Output:
combined_dir <- file.path(FINAL_BASE, "Combined")
dir.create(combined_dir, showWarnings = FALSE, recursive = TRUE)
out_combined <- file.path(combined_dir, "Combined_Heatmap.pdf")
pdf(file = out_combined, width = 7, height = 7)
draw(row_ha + RMS_HM + EWS_HM + OS_HM + SS_HM,
     heatmap_legend_side = "right",
     annotation_legend_side = "right",
     merge_legend = TRUE)
dev.off()
cat(sprintf("  Saved combined heatmap: %s\n", out_combined))
