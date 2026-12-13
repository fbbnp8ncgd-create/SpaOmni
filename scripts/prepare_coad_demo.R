#!/usr/bin/env Rscript
# Build the tutorial RDS objects from the cropped H5AD export.
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/prepare_coad_demo.R <example_dir>")
data_dir <- args[1]
src <- file.path(data_dir, ".coad_demo_import")

set.seed(42)
crop <- list(x = c(5000, 7500), y = c(4000, 6000))
read_obs <- function(name) {
  d <- read.csv(file.path(src, name), colClasses = "character",
                check.names = FALSE, na.strings = "")
  stopifnot(!anyNA(d$cell_id), !anyDuplicated(d$cell_id))
  rownames(d) <- d$cell_id
  d$cell_id <- NULL
  d$x <- as.numeric(d$x)
  d$y <- as.numeric(d$y)
  stopifnot(all(is.finite(d$x)), all(is.finite(d$y)))
  d
}

# Spatial transcriptomics: original high-quality crop, then gene detection filter.
st_meta <- read_obs("st_obs.csv")
st_genes <- readLines(file.path(src, "st_features.txt"))
shape <- scan(file.path(src, "st_shape.txt"), quiet = TRUE)
stopifnot(length(shape) == 3L, shape[1] == nrow(st_meta),
          shape[2] == length(st_genes))
st_meta$high_quality <- as.integer(st_meta$high_quality)
if ("codex_common" %in% names(st_meta)) {
  st_meta$codex_common <- as.integer(st_meta$codex_common)
}
stopifnot(all(st_meta$high_quality == 1L), !anyNA(st_meta$annotation),
          all(nzchar(st_meta$annotation)))
x <- readBin(file.path(src, "st_data.f32"), "numeric",
             n = shape[3], size = 4, endian = "little")
i <- readBin(file.path(src, "st_indices.i32"), "integer",
             n = shape[3], size = 4, endian = "little")
p <- readBin(file.path(src, "st_indptr.i32"), "integer",
             n = shape[1] + 1, size = 4, endian = "little")
stopifnot(length(x) == shape[3], length(i) == shape[3],
          length(p) == shape[1] + 1, tail(p, 1) == shape[3])
counts <- Matrix::sparseMatrix(
  i = i + 1L, p = p, x = x,
  dims = c(length(st_genes), nrow(st_meta)),
  dimnames = list(st_genes, rownames(st_meta))
)
rm(x, i, p)
st <- CreateSeuratObject(counts = counts, assay = "Spatial",
                         project = "COAD_ST", meta.data = st_meta)
rm(counts)
counts <- SeuratObject::LayerData(st, assay = "Spatial", layer = "counts")
st <- subset(st, features = rownames(counts)[Matrix::rowSums(counts > 0) >= 10])
st$annotation <- droplevels(factor(as.character(st$annotation)))
st$spatial_cluster <- factor(as.character(st$spatial_cluster))
st$orig.ident <- "COAD_ST"
st@misc$spaomni_crop <- crop
saveRDS(st, file.path(data_dir, "st_coad.rds"))
message("ST input: ", ncol(st), " cells x ", nrow(st), " genes")
if (ncol(st) != 30763L || nrow(st) != 4911L) {
  warning("ST dimensions differ from the tutorial reference; verify source release.")
}
rm(st, counts, st_meta)
invisible(gc())

# Spatial proteomics: original crop and float32 intensity import; no normalization.
sp_meta <- read_obs("sp_obs.csv")
proteins <- readLines(file.path(src, "sp_features.txt"))
x <- readBin(file.path(src, "sp_data.f32"), "numeric",
             n = nrow(sp_meta) * length(proteins), size = 4, endian = "little")
stopifnot(length(x) == nrow(sp_meta) * length(proteins))
X <- matrix(x, nrow = length(proteins), ncol = nrow(sp_meta),
            dimnames = list(proteins, rownames(sp_meta)))
sp <- CreateSeuratObject(counts = Matrix::Matrix(X, sparse = FALSE),
                         assay = "Protein", project = "COAD_SP")
sp$x <- sp_meta[colnames(sp), "x"]
sp$y <- sp_meta[colnames(sp), "y"]
sp$annotation <- factor(sp_meta[colnames(sp), "annotation"])
sp$spatial_cluster <- factor(sp_meta[colnames(sp), "spatial_cluster"])
sp@misc$panel_info <- data.frame(protein = proteins, target = proteins,
                                  row.names = proteins, stringsAsFactors = FALSE)
sp@misc$spaomni_crop <- crop
saveRDS(sp, file.path(data_dir, "sp_coad.rds"))
message("SP input: ", ncol(sp), " cells x ", nrow(sp), " proteins")
if (ncol(sp) != 22284L || nrow(sp) != 16L) {
  warning("SP dimensions differ from the tutorial reference; verify source release.")
}

write.csv(t(as.matrix(SeuratObject::LayerData(sp, assay = "Protein", layer = "counts"))),
          file.path(data_dir, "sp_protein_expression.csv"))
write.csv(data.frame(cell_id = colnames(sp), x = sp$x, y = sp$y),
          file.path(data_dir, "sp_coordinates.csv"), row.names = FALSE)
