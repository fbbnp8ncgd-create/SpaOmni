source("00_setup.R")

MO <- readRDS(MO_RDS)
joint <- MO$joint_cell; st_bin <- MO$st_bin; sp_bin <- MO$sp_bin
niche_lv <- levels(joint$joint_niche)
K <- length(niche_lv)
set.seed(SEED)
mo_log("characterising ", K, " joint niches over ", ncol(joint), " objects / ",
       ncol(st_bin), " bins")

## 1. cell composition of each niche (full data, both modalities)
comp_tab <- table(niche = joint$joint_niche, identity = joint$joint_celltype)
## Rebuild as a plain numeric matrix: as.matrix() on a table keeps the "table"
## class and the dimnames NAMES, and as.data.frame() then dispatches to
## as.data.frame.table() and silently returns a LONG frame with niche/identity
## columns instead of the wide matrix every line below expects.
comp_mat <- matrix(as.numeric(comp_tab), nrow = nrow(comp_tab),
                   dimnames = list(rownames(comp_tab), colnames(comp_tab)))
rna_ids  <- grep("^RNA:",  colnames(comp_mat), value = TRUE)
prot_ids <- grep("^PROT:", colnames(comp_mat), value = TRUE)

## Within-modality fractions: the two platforms contribute different numbers of
## objects, so a single row-normalisation would make every niche look like a
## fixed 57% RNA / 43% protein mixture and hide the composition itself.
frac <- function(M) M / pmax(rowSums(M), 1)
comp_rna  <- frac(comp_mat[, rna_ids, drop = FALSE])
comp_prot <- frac(comp_mat[, prot_ids, drop = FALSE])
colnames(comp_rna)  <- sub("^RNA:", "", colnames(comp_rna))
colnames(comp_prot) <- sub("^PROT:", "", colnames(comp_prot))

comp_long <- rbind(
  data.frame(niche = rep(rownames(comp_rna), ncol(comp_rna)),
             modality = "ST (RNA) annotation",
             cell_type = rep(colnames(comp_rna), each = nrow(comp_rna)),
             fraction = as.vector(comp_rna)),
  data.frame(niche = rep(rownames(comp_prot), ncol(comp_prot)),
             modality = "SP (protein) annotation",
             cell_type = rep(colnames(comp_prot), each = nrow(comp_prot)),
             fraction = as.vector(comp_prot)))
comp_long$fraction <- round(comp_long$fraction, 5)
mo_write_source(comp_long, "S11_niche_composition")
mo_write_result(comp_long, "T18_niche_composition")
## niche size / geometry
size_tab <- data.frame(
  niche = niche_lv,
  n_objects = as.integer(table(joint$joint_niche)[niche_lv]),
  pct_objects = round(100 * as.numeric(table(joint$joint_niche)[niche_lv]) / ncol(joint), 2),
  n_st_cells = as.integer(table(joint$joint_niche[joint$modality == "ST"])[niche_lv]),
  n_sp_cells = as.integer(table(joint$joint_niche[joint$modality == "SP"])[niche_lv]),
  n_bins = as.integer(table(st_bin$joint_niche)[niche_lv]))
size_tab$area_mm2 <- round(size_tab$n_bins * (BIN_SIZE / 1000)^2, 3)
size_tab$pct_RNA_objects <- round(100 * size_tab$n_st_cells / size_tab$n_objects, 1)
mo_write_result(size_tab, "T20_niche_size")
print(size_tab)

# Plasma cell fraction in the ST component of N4.
plasma <- data.frame(niche = "N4",
                     n_plasma = sum(joint$joint_niche == "N4" & joint$modality == "ST" & joint$cell_type == "Plasma"),
                     n_ST = sum(joint$joint_niche == "N4" & joint$modality == "ST"))
plasma$fraction <- plasma$n_plasma / plasma$n_ST
mo_write_result(plasma, "N4_plasma_fraction")

mo_log("st_niche_markers() on ", ncol(st_bin), " bins x ", nrow(st_bin), " genes ...")
Seurat::DefaultAssay(st_bin) <- "Spatial"
rna_markers <- st_niche_markers(st_bin, niche_col = "joint_niche", assay = "Spatial",
                                test = "wilcox", top_n = NULL, only_pos = TRUE,
                                logfc_threshold = 0.25, min_pct = 0.1,
                                return_thresh = 0.05)
rna_markers$p_val_adj_BH <- stats::p.adjust(rna_markers$p_val, method = "BH")
mo_write_result(rna_markers, "T23_niche_rna_markers")
mo_log("RNA markers: ", nrow(rna_markers), " rows, ",
       sum(rna_markers$p_val_adj_BH < 0.05), " with BH q < 0.05")

top_rna <- do.call(rbind, lapply(split(rna_markers, rna_markers$cluster), function(d) {
  d <- d[order(-d$avg_log2FC), ]
  utils::head(d, 8)
}))
mo_write_result(top_rna, "T24_niche_rna_markers_top8")

mo_write_result(subset(rna_markers, cluster == "N4" & gene %in% c("MZB1", "TNFRSF17", "DERL3")), "N4_plasma_markers")
rna_data <- SeuratObject::LayerData(st_bin, assay = "Spatial", layer = "data")
niche_bin <- as.character(st_bin$joint_niche)
Seurat::DefaultAssay(sp_bin) <- "Protein"
prot_data <- as.matrix(SeuratObject::LayerData(sp_bin, assay = "Protein", layer = "data"))
prot_profile <- vapply(niche_lv, function(nv)
  rowMeans(prot_data[, niche_bin == nv, drop = FALSE]), numeric(nrow(prot_data)))
prot_profile_z <- t(scale(t(prot_profile)))
mo_write_source(
  data.frame(protein = rownames(prot_profile_z), round(as.data.frame(prot_profile_z), 4)),
  "S14_niche_protein_heatmap")
mo_write_result(
  data.frame(protein = rownames(prot_profile), round(as.data.frame(prot_profile), 4)),
  "T26_niche_protein_mean_intensity")

## Kruskal-Wallis across niches for every antibody, with epsilon-squared
kw_protein <- do.call(rbind, lapply(rownames(prot_data), function(pr) {
  kt <- stats::kruskal.test(prot_data[pr, ] ~ factor(niche_bin))
  n <- length(niche_bin)
  data.frame(feature = pr, modality = "protein", H = unname(kt$statistic),
             df = unname(kt$parameter), p_value = kt$p.value,
             epsilon_sq = unname((kt$statistic - K + 1) / (n - K)),
             n = n)
}))
kw_protein$p_BH <- stats::p.adjust(kw_protein$p_value, method = "BH")

## 5. RNA functional signatures (curated, restricted to the 5K panel)
## Candidate lists are hand-curated for colorectal tumour microenvironment
## biology.  They are intersected with the measured panel and only kept when at
## least five members survive; the surviving count is reported next to every
## score so the reader can see how much of each programme was measurable.
sig_candidates <- list(
  Proliferation      = c("MKI67","TOP2A","PCNA","CCNB1","CDK1","AURKA","BIRC5","TYMS","RRM2","MCM2","UBE2C","CENPF"),
  Hypoxia            = c("VEGFA","CA9","SLC2A1","LDHA","PGK1","HK2","ADM","NDRG1","BNIP3","ANKRD37","EGLN3","P4HA1"),
  Angiogenesis       = c("PECAM1","CD34","KDR","TEK","ANGPT2","ESM1","FLT1","NOTCH4","RAMP2","CLDN5","EMCN","SOX17"),
  Fibroblast_ECM     = c("FAP","PDGFRB","THY1","LUM","DCN","POSTN","SPARC","MMP2","TIMP1","FN1","COL5A1","COL6A3","INHBA"),
  Epithelial_tumour  = c("EPCAM","KRT20","CDH1","CEACAM5","CEACAM6","TFF3","LGALS4","MUC2","AGR2","REG4","SPINK4","PIGR"),
  WNT_stemness       = c("LGR5","ASCL2","AXIN2","MYC","CCND1","RNF43","SOX9","TCF7","EPHB2","OLFM4","PROM1"),
  Interferon_response= c("STAT1","IRF1","CXCL9","CXCL10","CXCL11","GBP1","GBP5","ISG15","IDO1","TAP1","PSMB9","WARS1"),
  Cytotoxicity       = c("GZMA","GZMB","GZMK","PRF1","GNLY","NKG7","KLRD1","IFNG","CST7","FASLG","CTSW"),
  T_exhaustion       = c("PDCD1","CTLA4","LAG3","HAVCR2","TIGIT","TOX","ENTPD1","LAYN","CXCL13","BATF"),
  Treg               = c("FOXP3","IL2RA","IKZF2","CTLA4","TNFRSF4","TNFRSF18","CCR8","LAYN"),
  Macrophage_M1      = c("CD68","NOS2","IL1B","TNF","CXCL9","CXCL10","SOCS3","IL6","CCL5","PTGS2"),
  Macrophage_M2      = c("CD163","MRC1","MSR1","MAF","SELENOP","F13A1","STAB1","LYVE1","CCL18","TREM2","APOE","C1QA"),
  B_plasma           = c("MS4A1","CD79A","CD79B","MZB1","JCHAIN","DERL3","TNFRSF17","POU2AF1","XBP1","IGHM"),
  Neutrophil         = c("MPO","FCGR3B","CSF3R","CXCR2","S100A8","S100A9","ELANE","PRTN3","SELL","IL1R2"),
  Antigen_presentation = c("CIITA","TAP1","TAP2","PSMB8","PSMB9","CD74","B2M","NLRC5","HLA-A","HLA-DRA"),
  Complement_inflam  = c("C1QA","C1QB","C1QC","C3","CFB","SERPING1","IL1B","CXCL8","NFKB1","PTGS2","TNFAIP3"))
all_genes <- rownames(st_bin)
sig_sets <- lapply(sig_candidates, function(g) intersect(g, all_genes))
sig_cov <- data.frame(signature = names(sig_candidates),
                      n_candidate = lengths(sig_candidates),
                      n_in_panel = lengths(sig_sets),
                      coverage_pct = round(100 * lengths(sig_sets) / lengths(sig_candidates), 1),
                      genes_used = vapply(sig_sets, paste, character(1), collapse = ";"))
sig_sets <- sig_sets[lengths(sig_sets) >= 5]
sig_cov$used <- sig_cov$signature %in% names(sig_sets)
mo_write_result(sig_cov, "T27_rna_signature_coverage")
mo_log("RNA signatures kept (>= 5 genes in panel): ", length(sig_sets), " of ",
       length(sig_candidates))

# The original environment did not contain GSVA; SpaOmni used its mean-z fallback.
if (requireNamespace("GSVA", quietly = TRUE)) {
  stop("Use an R library without GSVA to reproduce the original pathway scoring fallback.")
}
sig_by_niche <- st_niche_pathway(st_bin, niche_col = "joint_niche",
                                 pathway_db = "GSVA", gene_sets = sig_sets,
                                 per_cell = FALSE)
sig_by_niche <- sig_by_niche[, niche_lv, drop = FALSE]
mo_write_result(data.frame(signature = rownames(sig_by_niche),
                           round(as.data.frame(sig_by_niche), 4)),
                "T28_niche_rna_signature_scores")
mo_write_source(data.frame(signature = rownames(sig_by_niche),
                           round(as.data.frame(sig_by_niche), 4)),
                "S15_niche_rna_signature_scores")

## per-bin signature scores, so the across-niche test has real observations
scaled_sig <- t(scale(t(as.matrix(rna_data[unique(unlist(sig_sets)), , drop = FALSE]))))
scaled_sig[is.na(scaled_sig)] <- 0
sig_bin <- t(vapply(sig_sets, function(g) colMeans(scaled_sig[g, , drop = FALSE]),
                    numeric(ncol(rna_data))))
kw_rna <- do.call(rbind, lapply(rownames(sig_bin), function(s) {
  kt <- stats::kruskal.test(sig_bin[s, ] ~ factor(niche_bin))
  n <- length(niche_bin)
  data.frame(feature = s, modality = "RNA signature", H = unname(kt$statistic),
             df = unname(kt$parameter), p_value = kt$p.value,
             epsilon_sq = unname((kt$statistic - K + 1) / (n - K)), n = n)
}))
kw_rna$p_BH <- stats::p.adjust(kw_rna$p_value, method = "BH")

kw_all <- rbind(kw_rna, kw_protein)
kw_all$p_BH_all <- stats::p.adjust(kw_all$p_value, method = "BH")
kw_all[, c("H", "epsilon_sq")] <- round(kw_all[, c("H", "epsilon_sq")], 4)
mo_write_result(kw_all, "T29_niche_feature_tests")
print(kw_all[order(-kw_all$epsilon_sq), ][1:12, c("feature", "modality", "epsilon_sq", "p_BH_all")])

MO$st_bin <- st_bin; MO$sp_bin <- sp_bin
MO$niche <- list(levels = niche_lv, K = K, size = size_tab,
                 composition_counts = comp_mat, composition_rna = comp_rna,
                 composition_protein = comp_prot, rna_markers = rna_markers,
                 protein_profile = prot_profile, protein_profile_z = prot_profile_z,
                 signature_coverage = sig_cov, signature_by_niche = sig_by_niche,
                 feature_tests = kw_all)
MO$tables$niche_size <- size_tab
MO$tables$feature_tests <- kw_all
saveRDS(MO, MO_RDS, compress = TRUE)
