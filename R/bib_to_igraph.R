# Bridges bibliometrix's sparse co-occurrence matrices into igraph, bypassing
# bibliometrix::networkPlot() (which densifies the matrix and becomes the
# bottleneck past a few hundred nodes). biblioNetwork() itself stays fast at
# thousands of records because it never leaves sparse Matrix representation.

#' Convert a bibliometrix co-occurrence matrix (from biblioNetwork()) into an
#' igraph graph. The matrix diagonal is entity frequency (documents/citations
#' the entity appears in); it becomes vertex attribute `freq` and is dropped
#' from the edges. n / edges.min let you prune BEFORE layout or plotting,
#' which is where bibliometrix's networkPlot() loses scalability.
bib_matrix_to_igraph <- function(NetMatrix, n = NULL, edges.min = 1,
                                  remove.isolates = TRUE,
                                  largest.component = FALSE) {
  NetMatrix <- as(NetMatrix, "CsparseMatrix")
  freq <- Matrix::diag(NetMatrix)
  names(freq) <- rownames(NetMatrix)
  Matrix::diag(NetMatrix) <- 0

  if (!is.null(n) && n < nrow(NetMatrix)) {
    keep <- names(sort(freq, decreasing = TRUE))[seq_len(n)]
    NetMatrix <- NetMatrix[keep, keep]
    freq <- freq[keep]
  }

  g <- igraph::graph_from_adjacency_matrix(
    NetMatrix, mode = "undirected", weighted = TRUE, diag = FALSE
  )
  igraph::V(g)$freq <- freq[igraph::V(g)$name]

  if (edges.min > 1 && igraph::ecount(g) > 0) {
    g <- igraph::delete_edges(g, igraph::E(g)[weight < edges.min])
  }
  if (remove.isolates) {
    g <- igraph::delete_vertices(g, igraph::degree(g) == 0)
  }
  if (largest.component && igraph::vcount(g) > 0) {
    comp <- igraph::components(g)
    keep <- which(comp$membership == which.max(comp$csize))
    g <- igraph::induced_subgraph(g, keep)
  }
  g
}

#' One-call replacement for biblioNetwork() + networkPlot(): builds the
#' co-occurrence matrix and returns a pruned igraph graph directly. Extra
#' args (e.g. `short`) pass through to bibliometrix::biblioNetwork().
build_bib_network <- function(M, analysis, network, sep = ";",
                               n = NULL, edges.min = 1,
                               remove.isolates = TRUE,
                               largest.component = FALSE, ...) {
  NetMatrix <- bibliometrix::biblioNetwork(
    M, analysis = analysis, network = network, sep = sep, ...
  )
  bib_matrix_to_igraph(
    NetMatrix, n = n, edges.min = edges.min,
    remove.isolates = remove.isolates,
    largest.component = largest.component
  )
}

#' Community detection, stored as vertex attribute `community`. Leiden
#' scales far better than bibliometrix's default walktrap at thousands of
#' vertices and avoids modularity's resolution limit; walktrap is kept for
#' comparability with older bibliometrix output.
add_communities <- function(g, method = c("leiden", "louvain", "walktrap"),
                             weights = igraph::E(g)$weight, resolution = 1) {
  method <- match.arg(method)
  comm <- switch(method,
    leiden = igraph::cluster_leiden(g, objective_function = "modularity",
                                     weights = weights, resolution = resolution),
    louvain = igraph::cluster_louvain(g, weights = weights, resolution = resolution),
    walktrap = igraph::cluster_walktrap(g, weights = weights)
  )
  igraph::V(g)$community <- as.factor(igraph::membership(comm))
  g
}

#' Layout coordinates computed once and reusable across plot iterations.
#' Auto-picks a force-directed layout that stays responsive at graph size:
#' Fruchterman-Reingold below ~1500 vertices, DrL (built for large graphs)
#' above it.
layout_bib_graph <- function(g, method = NULL, seed = 1) {
  set.seed(seed)
  if (is.null(method)) {
    method <- if (igraph::vcount(g) > 1500) "drl" else "fr"
  }
  switch(method,
    fr = igraph::layout_with_fr(g, weights = igraph::E(g)$weight),
    drl = igraph::layout_with_drl(g),
    graphopt = igraph::layout_with_graphopt(g),
    kk = igraph::layout_with_kk(g),
    stop("Unknown layout method: ", method)
  )
}

#' ggraph rendering: node size by frequency, color by community, edge alpha
#' by weight, labels restricted to the top `label_top` nodes by frequency so
#' large graphs stay legible instead of a bibliometrix-style label smear.
plot_bib_network <- function(g, layout = NULL, title = NULL,
                              label_top = 20, color_by_community = TRUE,
                              min_edge_alpha = 0.05) {
  if (!requireNamespace("ggraph", quietly = TRUE)) {
    stop("ggraph is required for plot_bib_network(); install.packages('ggraph')")
  }
  if (is.null(layout)) layout <- layout_bib_graph(g)

  lay <- ggraph::create_layout(g, layout = "manual", x = layout[, 1], y = layout[, 2])

  label_nodes <- rep(NA_character_, igraph::vcount(g))
  if (!is.null(igraph::V(g)$freq)) {
    top <- order(igraph::V(g)$freq, decreasing = TRUE)[seq_len(min(label_top, igraph::vcount(g)))]
    label_nodes[top] <- igraph::V(g)$name[top]
  }

  p <- ggraph::ggraph(lay) +
    ggraph::geom_edge_link(ggplot2::aes(alpha = weight), show.legend = FALSE,
                            edge_colour = "grey60") +
    ggraph::scale_edge_alpha_continuous(range = c(min_edge_alpha, 0.8))

  if (color_by_community && !is.null(igraph::V(g)$community)) {
    p <- p + ggraph::geom_node_point(ggplot2::aes(size = freq, color = community))
  } else {
    p <- p + ggraph::geom_node_point(ggplot2::aes(size = freq))
  }

  p +
    ggraph::geom_node_text(ggplot2::aes(label = label_nodes), repel = TRUE,
                            size = 3, max.overlaps = 30, na.rm = TRUE) +
    ggplot2::scale_size_continuous(range = c(1, 10)) +
    ggplot2::labs(title = title) +
    ggraph::theme_graph(base_family = "sans")
}

#' Split a bibliometrix data frame into period slices for time-series
#' network analysis. `breaks` are period boundaries (e.g. seq(2005, 2025,
#' by = 5)); cumulative = TRUE grows each slice from the start year instead
#' of using a fixed window, useful for watching a field's structure emerge.
slice_by_year <- function(M, breaks, cumulative = FALSE, year.col = "PY") {
  years <- M[[year.col]]
  breaks <- sort(unique(breaks))
  n_periods <- length(breaks) - 1
  labels <- character(n_periods)
  slices <- vector("list", n_periods)

  for (i in seq_len(n_periods)) {
    lo <- breaks[i]
    hi <- breaks[i + 1]
    labels[i] <- paste0(lo, "-", hi - 1)
    slices[[i]] <- if (cumulative) M[years < hi, ] else M[years >= lo & years < hi, ]
  }
  names(slices) <- labels
  slices
}

#' Run build_bib_network() across every slice from slice_by_year(), returning
#' a named list of igraph graphs (one per period, NULL for empty slices).
build_bib_network_series <- function(M_list, analysis, network, sep = ";", ...) {
  lapply(M_list, function(M_i) {
    if (nrow(M_i) == 0) return(NULL)
    build_bib_network(M_i, analysis = analysis, network = network, sep = sep, ...)
  })
}

#' Quick structural summary: size, density, components, modularity (if
#' add_communities() was run), and top nodes by degree/betweenness. Weights
#' are inverted for betweenness since igraph treats edge weight as distance,
#' while ours is co-occurrence strength (higher = closer).
network_stats <- function(g, top = 10) {
  top_n <- min(top, igraph::vcount(g))
  list(
    n_vertices = igraph::vcount(g),
    n_edges = igraph::ecount(g),
    density = igraph::edge_density(g),
    components = igraph::components(g)$no,
    modularity = if (!is.null(igraph::V(g)$community)) {
      igraph::modularity(g, as.integer(igraph::V(g)$community))
    } else {
      NA
    },
    top_degree = sort(igraph::degree(g), decreasing = TRUE)[seq_len(top_n)],
    top_betweenness = sort(
      igraph::betweenness(g, weights = 1 / igraph::E(g)$weight),
      decreasing = TRUE
    )[seq_len(top_n)]
  )
}
