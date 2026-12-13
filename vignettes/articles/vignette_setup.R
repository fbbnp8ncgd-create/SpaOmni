# Shared setup for the SpaOmni tutorial articles (sourced from each .Rmd setup
# chunk; the working directory is this file's directory).
#
# These articles live under vignettes/articles/, so they are built into the
# pkgdown site but excluded from the package tarball by .Rbuildignore -- the
# figures they carry are far too large to ship. They are not vignettes and are
# not available through vignette(); read them at the package website.
#
# The articles form one pipeline: each writes its outputs under `out_dir` and
# the next reads them back, so they must all agree on where that is. Point
# SPAOMNI_OUT_DIR at a directory of your own to keep results between sessions;
# with nothing set, everything lands in a per-session temporary directory, which
# is the only default that is guaranteed to be writable on someone else's
# machine.

if (requireNamespace("SpaOmni", quietly = TRUE)) {
  suppressPackageStartupMessages(library(SpaOmni))
} else if (requireNamespace("devtools", quietly = TRUE) && dir.exists("../../R")) {
  # Building from a source checkout rather than an installed package. The
  # package root is two levels up from vignettes/articles/, not one.
  suppressPackageStartupMessages(devtools::load_all("../..", quiet = TRUE))
}

out_dir <- Sys.getenv("SPAOMNI_OUT_DIR",
                      unset = file.path(tempdir(), "SpaOmni_run"))
for (.d in c("plots", "tables", "rds")) {
  dir.create(file.path(out_dir, .d), recursive = TRUE, showWarnings = FALSE)
}
rm(.d)

# Where the COAD objects (st_coad.rds / sp_coad.rds) live. Defined here rather
# than per-article because each article renders in a fresh session, and several
# of them read `data_dir` without setting it.
data_dir <- Sys.getenv("SPAOMNI_DATA_DIR", unset = ".")

# Verbose progress messages and a fixed seed, so a re-run reproduces the
# clustering and UMAP layouts shown in the text.
options(SpaOmni.verbose = TRUE, SpaOmni.seed = 42)

# `eval = FALSE` keeps knitr from running the pipeline while the article is
# rendered: the figures are pre-computed and the COAD objects are not shipped.
# `purl = FALSE` is the other half of that -- tangling ignores `eval`, so
# without it any tool that extracts and sources the code re-runs the whole
# pipeline against data that is not there.
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  eval = FALSE,
  purl = FALSE
)
