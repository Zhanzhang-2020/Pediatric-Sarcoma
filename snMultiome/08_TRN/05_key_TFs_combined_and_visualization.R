library(igraph)
library(dplyr)
library(ggplot2)
library(viridis)
library(data.table)

# -- Configuration -----------------------------------------------------------
BASE_DIR         <- "/path/to/your/snMultiome"
KEY_TF_INPUT_DIR <- file.path(BASE_DIR, "Script/TRN_analysis/Results/Key_TF_input")
OUTPUT_DIR       <- file.path(BASE_DIR, "Script/TRN_analysis/Results/Key_TFs_Combined")
NETWORK_DIR      <- file.path(OUTPUT_DIR, "multilayer_network")

TAM_ORDER <- c("C1QC_TAMs", "SPP1_TAMs", "MKI67_TAMs", "FCN1_TAMs",
               "IFIT1_TAMs", "CCL4_TAMs", "FGFR1_TAMs")

# Network visualization colors
COLOR_PRIMARY_TF    <- "#FFD700"   # Gold
COLOR_INTERMEDIATE  <- "#FF7F00"   # Orange
COLOR_UP_DEG        <- "#33A02C"   # Green
COLOR_DOWN_DEG      <- "#1F78B4"   # Blue

results_dir <- file.path(OUTPUT_DIR, "results")
figures_dir <- file.path(OUTPUT_DIR, "figures")
summary_dir <- file.path(OUTPUT_DIR, "summary")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(NETWORK_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1: COMBINED KEY TF ANALYSIS (use inputs from previous TRN analysis)
# ==============================================================================

# Load data (full TRN)
tf_regulons_full <- readRDS(file.path(KEY_TF_INPUT_DIR,
  "TRN_Multiome_TAMs.rds"))
degs_all <- readRDS(file.path(KEY_TF_INPUT_DIR,
  "DEGs_Multiome_TAMs.rds"))
dtf_all <- readRDS(file.path(KEY_TF_INPUT_DIR,
  "DTFs_Multiome_TAMs.rds"))

cs_col <- if ("cell_state" %in% colnames(tf_regulons_full)) "cell_state" else "Cell_state"
cell_states <- unique(tf_regulons_full[[cs_col]])
cell_states <- cell_states[!is.na(cell_states)]

all_results        <- list()
all_tf_out_degrees <- list()
network_stats      <- list()

for (cell_state in cell_states) {

  current_network <- tf_regulons_full[tf_regulons_full[[cs_col]] == cell_state, ]

  degs <- degs_all[degs_all$cluster == cell_state, ]
  if (nrow(degs) < 10) {
    next
  }

  if (0 %in% degs$p_val_adj) {
    nonzero_p <- sort(unique(degs$p_val_adj))[2]
    degs$p_val_adj[degs$p_val_adj == 0] <- nonzero_p
  }

  gene_col <- if ("gene_name" %in% colnames(current_network)) "gene_name" else "Gene"
  network_ints <- data.frame(
    TF = current_network$TF, GENE = current_network[[gene_col]],
    stringsAsFactors = FALSE)

  dtfs <- dtf_all[dtf_all$cluster1 == cell_state, ]
  colnames(dtfs)[colnames(dtfs) == "feature"]   <- "gene"
  colnames(dtfs)[colnames(dtfs) == "pv_adjust"] <- "p.adj"

  if (nrow(dtfs) < 3) { next }
  if (any(dtfs$p.adj == 0, na.rm = TRUE)) {
    nonzero_p <- sort(unique(dtfs$p.adj[dtfs$p.adj > 0]))[1]
    dtfs$p.adj[dtfs$p.adj == 0] <- nonzero_p
  }

  network_ints_filt <- network_ints %>%
    dplyr::filter(TF %in% dtfs$gene & GENE %in% degs$gene)
  network_ints_filt$p1 <- dtfs$p.adj[match(network_ints_filt$TF, dtfs$gene)]
  network_ints_filt$p2 <- degs$p_val_adj[match(network_ints_filt$GENE, degs$gene)]
  min_p <- min(c(min(dtfs$p.adj), min(degs$p_val_adj)))

  network_ints_filt <- network_ints_filt[
    !is.na(network_ints_filt$p1) & !is.na(network_ints_filt$p2), ]
  if (nrow(network_ints_filt) < 10) { next }

  denom <- 2 * log10(min_p)
  network_ints_filt$weight <- 1 - (log10(network_ints_filt$p1) +
                                    log10(network_ints_filt$p2)) / denom

  # Track edge types
  edge_types <- current_network$regulation_type[match(
    paste(network_ints_filt$TF, network_ints_filt$GENE),
    paste(current_network$TF, current_network[[gene_col]]))]

  network_stats[[cell_state]] <- data.frame(
    Cell_State = cell_state,
    N_TFs = length(unique(network_ints_filt$TF)),
    N_Genes = length(unique(network_ints_filt$GENE)),
    N_Edges = nrow(network_ints_filt),
    N_Activator = sum(edge_types == "activator", na.rm = TRUE),
    N_Repressor = sum(edge_types == "repressor", na.rm = TRUE))

  my_graph <- graph_from_data_frame(
    network_ints_filt[, c("TF", "GENE", "weight")], directed = TRUE)
  tfs_in_graph   <- unique(network_ints_filt$TF)
  genes_in_graph <- unique(network_ints_filt$GENE)

  distances_mat <- distances(my_graph,
    v = V(my_graph)[V(my_graph)$name %in% tfs_in_graph],
    to = V(my_graph)[V(my_graph)$name %in% genes_in_graph],
    mode = "out", algorithm = "dijkstra")
  distances_mat[is.na(distances_mat)] <- Inf

  tf_degrees <- degree(my_graph,
    v = V(my_graph)[V(my_graph)$name %in% tfs_in_graph], mode = "out")
  all_tf_out_degrees[[cell_state]] <- tf_degrees

  scores <- apply(distances_mat, 1, function(x) {
    fv <- x[is.finite(x)]
    if (length(fv) > 0) median(fv) else Inf
  })
  scores <- sort(scores[!is.infinite(scores)])
  if (length(scores) == 0) { next }

  # Permutation testing
  out <- sapply(1:500, function(i) {
    rg <- rewire(my_graph, with = keeping_degseq(niter = vcount(my_graph) * 10))
    verts <- ends(rg, E(rg))
    p1 <- dtfs$p.adj[match(verts[, 1], dtfs$gene)]
    p2 <- degs$p_val_adj[match(verts[, 2], degs$gene)]
    edge.attributes(rg)$weight <- 1 - (log10(p1) + log10(p2)) / denom
    s_tf  <- sample(tfs_in_graph, min(10, length(tfs_in_graph)))
    s_deg <- sample(degs$gene, min(100, nrow(degs)))
    d <- distances(rg, v = V(rg)[V(rg)$name %in% s_tf],
                   to = V(rg)[V(rg)$name %in% s_deg],
                   mode = "out", algorithm = "dijkstra")
    d[is.infinite(d)] <- NA
    rownames(d) <- NULL; colnames(d) <- NULL
    return(d)
  })

  out <- lapply(out, function(x) {
    df <- as.data.frame(x)
    if (ncol(df) == 0) return(df)
    if (is.null(colnames(df)) || all(colnames(df) == ""))
      colnames(df) <- paste0("V", seq_len(ncol(df)))
    df %>% select_if(~ any(is.finite(.)))
  })
  out <- out[sapply(out, ncol) > 1]
  if (length(out) < 5) { next }

  min_cols <- min(sapply(out, ncol))
  ml <- lapply(out, function(m) {
    m <- m[, 1:min_cols, drop = FALSE]
    colnames(m) <- paste0("V", seq_len(min_cols)); m
  })
  out2 <- apply(do.call(rbind, ml), 2, function(col) {
    fv <- col[is.finite(col)]
    if (length(fv) > 0) mean(fv) else NA
  })
  out2_finite <- out2[!is.na(out2)]
  if (length(out2_finite) == 0) { next }

  pvals <- sapply(scores, function(x)
    pnorm(x, mean = mean(out2_finite), sd = sd(out2_finite)))
  padj <- p.adjust(pvals, method = "fdr")

  results_df <- data.frame(
    TF = names(scores), Median_Distance = scores,
    P_value = pvals, Adjusted_P_value = padj,
    Significant = padj < 0.05, stringsAsFactors = FALSE)
  results_df <- results_df[order(results_df$Adjusted_P_value), ]

  all_results[[cell_state]] <- results_df
  write.table(results_df,
    file = file.path(results_dir, paste0("TF_rankings_", cell_state, ".tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE)
}

saveRDS(all_results, file.path(results_dir, "all_TF_rankings.rds"))

if (length(network_stats) > 0)
  write.csv(do.call(rbind, network_stats),
    file.path(summary_dir, "network_statistics.csv"), row.names = FALSE)

summary_stats <- do.call(rbind, lapply(names(all_results), function(cs) {
  df <- all_results[[cs]]
  data.frame(Cell_State = cs, Total_TFs = nrow(df),
             Significant_TFs = sum(df$Significant),
             Min_Distance = min(df$Median_Distance),
             Min_Padj = min(df$Adjusted_P_value))
}))
write.csv(summary_stats, file.path(summary_dir, "summary_statistics.csv"),
          row.names = FALSE)

top_tfs_df <- do.call(rbind, lapply(names(all_results), function(cs) {
  df <- head(all_results[[cs]], 10)
  data.frame(Cell_State = cs, Rank = seq_len(nrow(df)), TF = df$TF,
             Distance = round(df$Median_Distance, 4),
             P_adj = sprintf("%.2e", df$Adjusted_P_value))
}))
write.csv(top_tfs_df, file.path(summary_dir, "top10_TFs_all_states.csv"),
          row.names = FALSE)

# ==============================================================================
# 2: MULTILAYER NETWORK VISUALIZATION
# ==============================================================================

gene_col <- if ("gene_name" %in% colnames(tf_regulons_full)) "gene_name" else "Gene"

for (cell_state in TAM_ORDER) {
  if (!(cell_state %in% names(all_results))) next

  tam_tf_results <- all_results[[cell_state]]
  top5 <- tam_tf_results[tam_tf_results$Adjusted_P_value < 0.05, ]
  if (nrow(top5) < 1) {
    next
  }
  top5 <- head(top5[order(top5$Median_Distance), ], 5)
  top5_tfs <- top5$TF

  # Get DTFs for this cell state
  dtfs <- dtf_all[dtf_all$cluster1 == cell_state, ]
  colnames(dtfs)[colnames(dtfs) == "feature"] <- "gene"
  colnames(dtfs)[colnames(dtfs) == "pv_adjust"] <- "p.adj"
  dtf_tfs <- unique(dtfs$gene)

  # Get TRN edges and DEGs for this cell state
  trn_cs <- tf_regulons_full[tf_regulons_full[[cs_col]] == cell_state, ]
  degs_cs <- degs_all[degs_all$cluster == cell_state, ]

  # Intermediate TFs:
  intermediate_candidates <- trn_cs[
    trn_cs$TF %in% top5_tfs &
    trn_cs[[gene_col]] %in% dtf_tfs &
    trn_cs$regulation_type == "activator", ]
  intermediate_tfs <- setdiff(unique(intermediate_candidates[[gene_col]]), top5_tfs)

  if (length(intermediate_tfs) > 0 && cell_state %in% names(all_results)) {
    res <- all_results[[cell_state]]
    sig_intermediates <- res$TF[res$TF %in% intermediate_tfs &
                                 res$Adjusted_P_value < 0.1]
    intermediate_tfs <- sig_intermediates
  }

  # Target DEGs: top 50 UP + top 50 DOWN by |log2FC|
  up_degs <- degs_cs[degs_cs$avg_log2FC > 0, ]
  up_degs <- head(up_degs[order(-abs(up_degs$avg_log2FC)), ], 50)
  down_degs <- degs_cs[degs_cs$avg_log2FC < 0, ]
  down_degs <- head(down_degs[order(-abs(down_degs$avg_log2FC)), ], 50)

  all_source_tfs <- c(top5_tfs, intermediate_tfs)
  all_target_genes <- c(up_degs$gene, down_degs$gene)

  # Build edge list from TRN
  edges_df <- trn_cs[
    trn_cs$TF %in% all_source_tfs & trn_cs[[gene_col]] %in% all_target_genes, ]
  tf_tf_edges <- trn_cs[
    trn_cs$TF %in% top5_tfs & trn_cs[[gene_col]] %in% intermediate_tfs, ]

  if (nrow(edges_df) == 0 && nrow(tf_tf_edges) == 0) {
    next
  }

  # Combine all relevant edges
  all_trn_edges <- rbind(
    if (nrow(tf_tf_edges) > 0) tf_tf_edges,
    if (nrow(edges_df) > 0) edges_df
  )
  all_trn_edges <- unique(all_trn_edges)

  # Compute graph_distance_weighted for each edge
  dtfs_for_weight <- dtfs
  degs_for_weight <- degs_cs
  min_p_nw <- min(c(min(dtfs_for_weight$p.adj, na.rm = TRUE),
                     min(degs_for_weight$p_val_adj, na.rm = TRUE)))
  denom_nw <- 2 * log10(min_p_nw)

  all_trn_edges$TF_p_adj_weight <- dtfs_for_weight$p.adj[
    match(all_trn_edges$TF, dtfs_for_weight$gene)]
  all_trn_edges$Gene_p_adj_weight <- degs_for_weight$p_val_adj[
    match(all_trn_edges[[gene_col]], degs_for_weight$gene)]
  all_trn_edges$TF_p_adj_weight[is.na(all_trn_edges$TF_p_adj_weight)] <- 1.0
  all_trn_edges$Gene_p_adj_weight[is.na(all_trn_edges$Gene_p_adj_weight)] <- 1.0

  all_trn_edges$edge_weight <- 1 - (log10(all_trn_edges$TF_p_adj_weight) +
    log10(all_trn_edges$Gene_p_adj_weight)) / denom_nw
  all_trn_edges$edge_weight[all_trn_edges$edge_weight <= 0] <- 0.001

  g_nw <- graph_from_data_frame(
    data.frame(from = all_trn_edges$TF, to = all_trn_edges[[gene_col]],
               weight = all_trn_edges$edge_weight), directed = TRUE)
  dist_mat_nw <- distances(g_nw, mode = "out", algorithm = "dijkstra")

  all_trn_edges$graph_distance_weighted <- sapply(1:nrow(all_trn_edges), function(i) {
    tf <- all_trn_edges$TF[i]
    gn <- all_trn_edges[[gene_col]][i]
    if (tf %in% rownames(dist_mat_nw) && gn %in% colnames(dist_mat_nw)) {
      d <- dist_mat_nw[tf, gn]
      if (is.finite(d)) d else 999
    } else 999
  })

  # Build Cytoscape edge table with full metadata
  edge_cols <- c("TF", gene_col)
  trn_metadata_cols <- intersect(
    c("Estimate", "score", "peaks", "npeaks", "edge_strength"),
    colnames(all_trn_edges))
  edge_out <- all_trn_edges[, c(edge_cols, trn_metadata_cols,
                                 "regulation_type", "graph_distance_weighted")]
  edge_out$cell_state <- cell_state

  # Build Cytoscape vertex table with full metadata
  all_nodes <- unique(c(all_trn_edges$TF, all_trn_edges[[gene_col]]))
  vertex_df <- data.frame(gene_name = all_nodes, stringsAsFactors = FALSE)

  vertex_df$node_type <- ifelse(vertex_df$gene_name %in% top5_tfs, "Primary_Combined_TF",
    ifelse(vertex_df$gene_name %in% intermediate_tfs, "Intermediate_TF",
    ifelse(vertex_df$gene_name %in% up_degs$gene, "up_deg",
    ifelse(vertex_df$gene_name %in% down_degs$gene, "down_deg", "other"))))

  vertex_df$regulation_type <- ifelse(vertex_df$node_type == "Primary_Combined_TF", "combined",
    ifelse(vertex_df$node_type == "Intermediate_TF", "intermediate", "target"))

  vertex_df$DEG_direction <- ifelse(vertex_df$gene_name %in% up_degs$gene, "up",
    ifelse(vertex_df$gene_name %in% down_degs$gene, "down", NA))

  vertex_df$TF_median_distance <- tam_tf_results$Median_Distance[
    match(vertex_df$gene_name, tam_tf_results$TF)]
  vertex_df$TF_p_adj <- tam_tf_results$Adjusted_P_value[
    match(vertex_df$gene_name, tam_tf_results$TF)]
  vertex_df$DTF_p_adj <- dtfs$p.adj[match(vertex_df$gene_name, dtfs$gene)]
  vertex_df$DEG_log2FC <- degs_cs$avg_log2FC[match(vertex_df$gene_name, degs_cs$gene)]
  vertex_df$DEG_p_adj <- degs_cs$p_val_adj[match(vertex_df$gene_name, degs_cs$gene)]
  vertex_df$DEG_abs_log2FC <- abs(vertex_df$DEG_log2FC)

  # combined_p_adj
  vertex_df$combined_p_adj <- NA
  for (i in seq_len(nrow(vertex_df))) {
    if (vertex_df$node_type[i] %in% c("Primary_Combined_TF", "Intermediate_TF")) {
      pvals_avail <- c(vertex_df$TF_p_adj[i], vertex_df$DTF_p_adj[i])
      pvals_avail <- pvals_avail[!is.na(pvals_avail)]
      vertex_df$combined_p_adj[i] <- if (length(pvals_avail) > 0) min(pvals_avail) else NA
    } else {
      vertex_df$combined_p_adj[i] <- vertex_df$DEG_p_adj[i]
    }
  }

  # neg_log10_p: 
  vertex_df$neg_log10_p <- -log10(pmax(vertex_df$combined_p_adj, 1e-300))
  deg_mask <- vertex_df$node_type %in% c("up_deg", "down_deg")
  tf_mask <- vertex_df$node_type %in% c("Primary_Combined_TF", "Intermediate_TF")
  if (any(deg_mask & is.finite(vertex_df$neg_log10_p))) {
    max_deg_nlp <- max(vertex_df$neg_log10_p[deg_mask & is.finite(vertex_df$neg_log10_p)])
    vertex_df$neg_log10_p[tf_mask] <- max_deg_nlp
  }
  if (any(deg_mask)) {
    nonzero_nlp <- vertex_df$neg_log10_p[deg_mask & vertex_df$neg_log10_p > 0 &
                                          is.finite(vertex_df$neg_log10_p)]
    if (length(nonzero_nlp) > 0) {
      min_nlp <- min(nonzero_nlp)
      vertex_df$neg_log10_p[deg_mask & (is.na(vertex_df$neg_log10_p) |
                                         vertex_df$neg_log10_p == 0)] <- min_nlp
    }
  }

  # Save edge and vertex tables
  write.table(edge_out,
    file.path(NETWORK_DIR, paste0("edges_", cell_state, "_multilayer.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(vertex_df,
    file.path(NETWORK_DIR, paste0("vertices_", cell_state, "_multilayer.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE)

  # Network plot
  color_map <- c(Primary_Combined_TF = COLOR_PRIMARY_TF,
                 Intermediate_TF = COLOR_INTERMEDIATE,
                 up_deg = COLOR_UP_DEG, down_deg = COLOR_DOWN_DEG, other = "grey")
  g <- graph_from_data_frame(edge_out[, c("TF", gene_col)], directed = TRUE,
                              vertices = vertex_df[, c("gene_name", "node_type")])
  V(g)$color <- color_map[vertex_df$node_type[match(V(g)$name, vertex_df$gene_name)]]
  V(g)$size  <- ifelse(V(g)$name %in% top5_tfs, 12,
                 ifelse(V(g)$name %in% intermediate_tfs, 8, 5))
  V(g)$label <- ifelse(V(g)$name %in% c(top5_tfs, intermediate_tfs), V(g)$name, NA)
  V(g)$label.cex <- 0.7

  pdf(file.path(NETWORK_DIR, paste0("network_", cell_state, "_multilayer.pdf")),
      width = 12, height = 12)
  plot(g, layout = layout_with_fr(g),
       edge.arrow.size = 0.3, edge.color = "black",
       main = paste0(cell_state, " - Combined TRN Multilayer Network"))
  legend("bottomleft",
         legend = c("Primary TF", "Intermediate TF", "Up DEG", "Down DEG"),
         fill = c(COLOR_PRIMARY_TF, COLOR_INTERMEDIATE,
                  COLOR_UP_DEG, COLOR_DOWN_DEG),
         cex = 0.8, bty = "n")
  dev.off()

}

# ==============================================================================
# 3: DOTPLOT
# ==============================================================================

# Build dotplot data: top 10 TFs per TAM subset
dotplot_data <- NULL
for (cs in TAM_ORDER) {
  if (cs %in% names(all_results) && nrow(all_results[[cs]]) > 0) {
    df <- head(all_results[[cs]][order(all_results[[cs]]$Median_Distance), ], 10)
    df$Cell_State <- cs
    dotplot_data <- rbind(dotplot_data, df)
  }
}

if (!is.null(dotplot_data) && nrow(dotplot_data) > 0) {

  # Compute Diff_Scaled: (dist - min) / (max - min) within each TAM row
  dotplot_data$Diff_Scaled <- NA
  for (tam in TAM_ORDER) {
    tam_mask <- dotplot_data$Cell_State == tam
    if (sum(tam_mask) > 0) {
      tam_distances <- dotplot_data$Median_Distance[tam_mask]
      min_dist <- min(tam_distances, na.rm = TRUE)
      max_dist <- max(tam_distances, na.rm = TRUE)
      if (max_dist > min_dist) {
        dotplot_data$Diff_Scaled[tam_mask] <- (tam_distances - min_dist) / (max_dist - min_dist)
      } else {
        dotplot_data$Diff_Scaled[tam_mask] <- 0
      }
    }
  }

  tf_appearance_order <- c()
  for (tam in TAM_ORDER) {
    tam_tfs <- dotplot_data$TF[dotplot_data$Cell_State == tam]
    new_tfs <- tam_tfs[!tam_tfs %in% tf_appearance_order]
    tf_appearance_order <- c(tf_appearance_order, new_tfs)
  }

  # X-axis: TFs ordered left to right; Y-axis: TAMs bottom to top
  dotplot_data$TF <- factor(dotplot_data$TF, levels = tf_appearance_order)
  dotplot_data$Cell_State <- factor(dotplot_data$Cell_State, levels = TAM_ORDER)

  # Continuous -log10(p_adj) for point size
  dotplot_data$neg_log10_padj <- -log10(dotplot_data$Adjusted_P_value)
  dotplot_data$neg_log10_padj[dotplot_data$neg_log10_padj > 20] <- 20
  dotplot_data$Significant <- dotplot_data$Adjusted_P_value < 0.05

  # Two-layer approach: filled = significant, hollow = non-significant
  sig_data    <- subset(dotplot_data, Significant == TRUE)
  nonsig_data <- subset(dotplot_data, Significant == FALSE)

  p_diff <- ggplot(dotplot_data, aes(x = TF, y = Cell_State)) +
    # Layer 1: Non-significant (hollow with colored border)
    geom_point(data = nonsig_data,
               aes(color = Diff_Scaled, size = neg_log10_padj),
               shape = 21, fill = "white", stroke = 1) +
    # Layer 2: Significant (filled with color, thin black border)
    geom_point(data = sig_data,
               aes(fill = Diff_Scaled, size = neg_log10_padj),
               shape = 21, color = "black", stroke = 0.5) +
    scale_x_discrete(limits = levels(dotplot_data$TF)) +
    scale_y_discrete(limits = levels(dotplot_data$Cell_State)) +
    scale_fill_gradientn(colors = c("red", "white", "blue"),
                         limits = c(0, 1),
                         name = "Scaled\nDistance",
                         breaks = c(0, 0.25, 0.5, 0.75, 1),
                         labels = c("Best", "", "", "", "Worst")) +
    scale_color_gradientn(colors = c("red", "white", "blue"),
                          limits = c(0, 1),
                          guide = "none") +
    scale_size_continuous(name = "-log10(p-adj)",
                          range = c(1, 8),
                          breaks = c(0, 5, 10, 15, 20)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
          axis.text.y = element_text(size = 10, face = "bold"),
          axis.title = element_text(size = 11),
          legend.position = "right",
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8),
          panel.grid.major = element_line(color = "gray95", linewidth = 0.2),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          plot.margin = margin(t = 10, r = 10, b = 10, l = 10)) +
    labs(x = "Transcription Factor",
         y = "TAM Subset") +
    guides(fill = guide_colorbar(order = 1, barheight = 8),
           size = guide_legend(order = 2))

  pdf(file.path(figures_dir, "dotplot_top10_TFs_TAMs.pdf"),
      width = 17, height = 4)
  print(p_diff)
  dev.off()

}
