#!/usr/bin/env Rscript
# SpaOmni release-candidate checks (run from a clean R session).
# Usage: Rscript run_checks.R [--document] [--force-suggests]
# By default, check the committed Rd/NAMESPACE files without regenerating them.
# --document explicitly requests regeneration; review the resulting source diff.
# --force-suggests requires all optional dependencies for R CMD check.
# Results are retained in a timestamped sibling directory outside the package.

args <- commandArgs(trailingOnly = TRUE)
unknown <- setdiff(args, c("--document", "--force-suggests"))
if (length(unknown)) stop("Unknown argument(s): ", paste(unknown, collapse = ", "))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
pkg <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1L]), mustWork = TRUE))
} else {
  normalizePath(getwd(), mustWork = TRUE)
}
if (!file.exists(file.path(pkg, "DESCRIPTION")) ||
    read.dcf(file.path(pkg, "DESCRIPTION"), fields = "Package")[1L, 1L] != "SpaOmni") {
  stop("Run this script from the SpaOmni package source directory.")
}
setwd(pkg)

# These backends are required to exercise the core release smoke tests rather
# than silently skip MSGD, CCX Delaunay/Leiden or ST-SP spatial matching.
required <- c("devtools", "testthat", "Seurat", "SeuratObject", "Matrix", "FNN", "igraph")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages first: ", paste(missing, collapse = ", "))
if (!requireNamespace("geometry", quietly = TRUE) &&
    !requireNamespace("deldir", quietly = TRUE)) {
  stop("Install geometry or deldir to exercise the CCX Delaunay contact graph.")
}

if ("--document" %in% args) {
  cat("=== SpaOmni: regenerating documentation ===\n")
  devtools::document(pkg = pkg)
} else {
  cat("=== SpaOmni: preserving committed documentation ===\n")
}

cat("=== SpaOmni: running testthat suite ===\n")
devtools::test(pkg = pkg, stop_on_failure = TRUE)

force_suggests <- "--force-suggests" %in% args
check_dir <- tempfile(pattern = paste0("SpaOmni-check-", format(Sys.time(), "%Y%m%d-%H%M%S"), "-"),
                      tmpdir = dirname(pkg))
if (!dir.create(check_dir, recursive = TRUE)) stop("Cannot create check directory: ", check_dir)
cat("=== SpaOmni: running R CMD check ===\n")
cat("Check output: ", check_dir, "\n", sep = "")
cat("Require all Suggests: ", force_suggests, "\n", sep = "")
# A nonzero Rscript exit status is intentional when tests fail or the package
# check reports any ERROR or WARNING. NOTE items require manual review.
result <- devtools::check(pkg = pkg, document = FALSE,
                          force_suggests = force_suggests,
                          error_on = "warning", check_dir = check_dir)
if (length(result$notes)) {
  cat("\nNOTE items require manual review before release.\n")
}
cat("\n=== Checks completed with no R CMD check ERROR or WARNING. ===\n")
cat("Review test skips, notes and check logs before tagging a release.\n")
