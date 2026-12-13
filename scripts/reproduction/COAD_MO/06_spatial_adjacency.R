source("00_setup.R")

MO <- readRDS(MO_RDS)
joint <- MO$joint_cell
niche_lv <- levels(joint$joint_niche)
K <- length(niche_lv)
set.seed(SEED)

## Neighbourhood enrichment at single-object level: for every object, how often
## its 15 nearest neighbours carry each niche label, against the distribution
## obtained when the niche labels are permuted over the same point cloud.
mo_log("niche adjacency with ", 200, " label permutations ...")
xy <- as.matrix(joint@meta.data[, c("x", "y")])
nn <- FNN::get.knn(xy, k = 15, algorithm = "kd_tree")$nn.index
lab_int <- as.integer(joint$joint_niche)

contact_counts <- function(l) {
  nb <- matrix(l[nn], nrow = length(l))
  out <- matrix(0, K, K, dimnames = list(niche_lv, niche_lv))
  for (j in seq_len(ncol(nb))) {
    out <- out + unclass(table(factor(l, levels = seq_len(K)),
                               factor(nb[, j], levels = seq_len(K))))
  }
  out
}
obs_contact <- contact_counts(lab_int)
n_perm <- 200L
perm_sum <- matrix(0, K, K); perm_sq <- matrix(0, K, K)
for (b in seq_len(n_perm)) {
  set.seed(SEED + b)
  pc <- contact_counts(sample(lab_int))
  perm_sum <- perm_sum + pc; perm_sq <- perm_sq + pc^2
}
perm_mu <- perm_sum / n_perm
perm_sd <- sqrt(pmax(perm_sq / n_perm - perm_mu^2, 0))
adj_z <- (obs_contact - perm_mu) / pmax(perm_sd, 1)
dimnames(adj_z) <- list(niche_lv, niche_lv)
adj_long <- data.frame(
  niche_a = rep(niche_lv, K), niche_b = rep(niche_lv, each = K),
  observed_contacts = as.vector(obs_contact),
  expected_contacts = round(as.vector(perm_mu), 1),
  z_score = round(as.vector(adj_z), 2),
  contact_fraction = round(as.vector(obs_contact / pmax(rowSums(obs_contact), 1)), 4))
mo_write_result(adj_long, "T31_niche_adjacency")
mo_write_source(adj_long, "S16_niche_adjacency")
mo_log("strongest heterotypic adjacency: ",
       with(adj_long[adj_long$niche_a != adj_long$niche_b, ],
            paste0(niche_a[which.max(z_score)], "-", niche_b[which.max(z_score)],
                   " (z = ", round(max(z_score), 1), ")")))
