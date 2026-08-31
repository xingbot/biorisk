library(bibliometrix)
library(tidyverse)
library(igraph)
library(ggraph)

source("R/bib_to_igraph.R")

# Load Files
file = "BSxAI/biorisk.csv"

# First Dataframe
M <- convert2df(file,dbsource = "dimensions",format = "csv")

# # Basic results
results <- biblioAnalysis(M, sep=";")
summary(results)

## Network Analysis - Collaboration by author. For author p and q, size of edge is number of papers p and q have written together.
gCollab <- build_bib_network(M, analysis = "collaboration", network = "authors",
                              sep = ";", short = TRUE,
                              edges.min = 2, remove.isolates = TRUE)
gCollab <- add_communities(gCollab, method = "leiden")
plot_bib_network(gCollab, title = "Collaboration Network - by author (min 2 collaborations)")

## Network Analysis - Co-citation by reference. For p-q link, edge size is how many works cite both p and q
gCoC <- build_bib_network(M, analysis = "co-citation", network = "references",
                           sep = ";", short = FALSE,
                           edges.min = 6, remove.isolates = TRUE)
gCoC <- add_communities(gCoC, method = "leiden")
plot_bib_network(gCoC, title = "Co-citation Network - by reference (n=6, i.e. ~10% of corpus)")

# # Network Analysis - Coupling by references. For DOCUMENT p q, weight of edge is how many references are in common between p and q.
gRef <- build_bib_network(M, analysis = "coupling", network = "references",
                           sep = ";", short = FALSE,
                           edges.min = 5, remove.isolates = TRUE)
gRef <- add_communities(gRef, method = "leiden")
plot_bib_network(gRef, title = "Coupling Network - by Reference (min = 5)")

# # Network Analysis - Coupling by author. For authors p and q, weight of edge is how many citations are in common between p and q.
gAu <- build_bib_network(M, analysis = "coupling", network = "authors",
                          sep = ";", short = TRUE,
                          edges.min = 15, remove.isolates = TRUE)
gAu <- add_communities(gAu, method = "leiden")
plot_bib_network(gAu, title = "Coupling Network - Authors (min=20)")

## Time series - author collaboration network, growing 5-year cumulative windows
year_breaks <- seq(min(M$PY, na.rm = TRUE), max(M$PY, na.rm = TRUE) + 5, by = 5)
M_slices <- slice_by_year(M, year_breaks, cumulative = TRUE)
gCollab_series <- build_bib_network_series(M_slices, analysis = "collaboration",
                                            network = "authors", sep = ";", short = TRUE,
                                            edges.min = 2, remove.isolates = TRUE)

# structural stats per period, e.g. to watch collaboration density grow over time
collab_series_stats <- lapply(gCollab_series, function(g) {
  if (is.null(g) || igraph::vcount(g) == 0) return(NULL)
  network_stats(add_communities(g, method = "leiden"))
})
