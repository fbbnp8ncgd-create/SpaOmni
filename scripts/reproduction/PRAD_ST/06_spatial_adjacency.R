# Observed niche adjacency for Figure 4h; original directed k=10 counts.
source("00_setup.R")
suppressPackageStartupMessages(library(Seurat))
obj <- readRDS(CHECKPOINT)
niche_fac <- obj$spatial_niche
lv <- levels(niche_fac)
coords <- data.frame(x = obj$x, y = obj$y)
# The original analysis called this non-exported SpaOmni helper via pkgload.
compute_adjacency <- getFromNamespace(".compute_niche_adjacency", "SpaOmni")
adj <- compute_adjacency(coords, as.character(niche_fac), k = 10)
adj <- adj[lv, lv, drop = FALSE]
write_tab(data.frame(niche = rownames(adj), as.data.frame(adj), check.names = FALSE), "niche_adjacency_matrix")
adj_frac <- adj / pmax(rowSums(adj), 1)
write_tab(data.frame(niche = rownames(adj_frac), as.data.frame(round(adj_frac, 5)), check.names = FALSE), "niche_adjacency_fraction")
# Node coordinates are reported as tissue medians; the figure uses a circular layout.
nodes <- data.frame(niche = lv,
                    n_cells = as.integer(table(niche_fac)[lv]),
                    x = vapply(lv, function(n) median(coords$x[niche_fac == n]),
                               numeric(1)),
                    y = vapply(lv, function(n) median(coords$y[niche_fac == n]),
                               numeric(1)), row.names = NULL)
write_tab(nodes, "niche_interaction_network_nodes")
