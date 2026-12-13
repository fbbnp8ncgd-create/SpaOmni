# SpaOmni

**A unified R toolkit for spatial transcriptomics, spatial proteomics and multi-omics integration.**

SpaOmni provides modular workflows for analyzing tissue architecture, cell neighborhoods, spatial niches, marker expression and cross-modal correspondence. Its functions use a Seurat-based data framework and a shared plotting style across spatial transcriptomics (**ST**), spatial proteomics (**SP**) and multimodal analysis (**MO**).

**Version 1.0.0** · **R ≥ 4.1.0** · **Seurat ≥ 5.0** · **MIT license**

[Website](https://fbbnp8ncgd-create.github.io/SpaOmni/) · [Quick Start](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v01_quick_start.html) · [Figure Gallery](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v00_gallery.html) · [Function Reference](https://fbbnp8ncgd-create.github.io/SpaOmni/reference/index.html)

## At a glance

| Platform | Prefix | Selected capabilities |
|:--|:--|:--|
| **Spatial transcriptomics** | `st_*` | Data loading, QC, annotation, neighborhoods, MSGD niches, ligand–receptor analyses, trajectories, expression programs, enrichment and CNV-related workflows |
| **Spatial proteomics** | `sp_*` | Protein preprocessing, cell-type annotation, spatial domains, CCX niche characterization, marker and pathway analysis |
| **Multi-omics integration** | `mo_*` | Spatial registration, marker mapping, RNA–protein association, joint embeddings, domains and niches |

Each analysis module has its own tutorial. The ST and SP workflows can be used independently before invoking the integrative functions. Some specialized analyses require optional packages; consult the corresponding function reference and vignette for prerequisites.

## Analytical framework

[![SpaOmni overview showing data preparation, modality-specific niches, downstream analysis and multi-omics integration](docs/assets/spaomni-framework-preview.webp)](docs/assets/spaomni-framework-full.png)

**Figure 1.** SpaOmni analytical framework. (a) Data input and preprocessing; (b) spatial niche identification, including MSGD for ST and CCX for SP; (c) downstream characterization; (d) multi-omics integration. The full-resolution original diagram is available above.

## Representative outputs

The illustrated workflows use the SPATCH colon adenocarcinoma (COAD) example. After tutorial quality control, 29,018 Xenium cells and 22,284 CODEX cells are retained.

| ST: spatial niches | SP: protein niches | MO: joint niches |
|:--:|:--:|:--:|
| [![ST niche map](docs/assets/thumbs/st-niche.webp)](docs/articles/figures/06_st_niche_spatial.png) | [![SP niche map](docs/assets/thumbs/sp-niche.webp)](docs/articles/figures/14_sp_niche_spatial.png) | [![MO joint niches](docs/assets/thumbs/mo-joint.webp)](docs/articles/figures/16_mo_joint_niche_spatial.png) |

See the [complete figure gallery](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v00_gallery.html) for individual functions and examples. The website also displays representative ST markers, SP protein marker profiles and spatial registration plots.

## Installation

### Requirements

- R 4.1.0 or later
- Seurat 5.0 or later
- Installation of optional analysis backends only for functions that require them

### Option 1: Install from the source archive (recommended)

The source archive is the smaller download (883 KB). Install the required dependencies listed in [DESCRIPTION](https://github.com/fbbnp8ncgd-create/SpaOmni/blob/main/DESCRIPTION) before using this method.

```r
install.packages(
  "https://raw.githubusercontent.com/fbbnp8ncgd-create/SpaOmni/main/SpaOmni_1.0.0.tar.gz",
  repos = NULL, type = "source"
)
library(SpaOmni)
```

### Option 2: Install from GitHub

Install `devtools` if needed. This method downloads the full repository.

```r
devtools::install_github("fbbnp8ncgd-create/SpaOmni")
library(SpaOmni)
```

If you have a local package source checkout, use `devtools::install(".")` from that directory. For the full dependency matrix, see the [Quick Start tutorial](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v01_quick_start.html).

## Example data

The tutorials use a spatial subset of the [SPATCH COAD dataset](https://spatch.pku-genomics.org/download) (Ren et al., *Nature Communications*, 2025; [doi:10.1038/s41467-025-64292-3](https://doi.org/10.1038/s41467-025-64292-3)). Xenium 5K and CODEX 16-plex data from adjacent tissue sections are cropped to the same window (5000 ≤ x < 7500 μm; 4000 ≤ y < 6000 μm).

| Input object | Platform | Cells | Features |
|:--|:--|--:|--:|
| `st_coad.rds` | Xenium 5K | 30,763 | 4,911 genes |
| `sp_coad.rds` | CODEX 16-plex | 22,284 | 16 proteins |

The ST input also retains the source high-quality cells and genes detected in at least 10 cropped cells. The SP input retains the original panel. The subsequent tutorial QC retains 29,018 ST cells and 22,284 SP cells.

See the [Example Data tutorial](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v00_example_data.html) for the exact download location, preparation scripts, software requirements and loading instructions.

## Minimal ST workflow

```r
library(SpaOmni)

obj <- load_st_data("/path/to/visium")
obj <- st_qc(obj, min_counts = 200, min_features = 50, max_mt_pct = 30)
obj <- st_filter(obj, min_counts = 500, max_mt_pct = 20)
obj <- st_normalize(obj, method = "SCT")
obj <- st_dimred(obj, npcs = 30, dims = 1:30, resolution = 1.2, algorithm = 4)

plot_st_spatial_cluster(obj, save_path = "plots/spatial_clusters.png")
```

`load_st_data()` also supports other documented formats, including Visium HD, Xenium, AnnData `.h5ad`, expression tables with coordinates, and Seurat RDS objects. Spatial proteomics can be loaded using `load_sp_data()` / `sp_read_data()`.

For new datasets, use marker-based annotation or an appropriate reference dataset.

## Documentation

- [Quick Start / tutorial index](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v01_quick_start.html)
- [ST preprocessing](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v02_st_preprocessing.html) and [ST niche analysis](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v06_st_niche.html)
- [SP preprocessing](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v11_sp_preprocessing.html) and [SP niche analysis](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v14_sp_niche.html)
- [ST + SP integration](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v16_multiomics_integration.html)
- [Plotting and figure export](https://fbbnp8ncgd-create.github.io/SpaOmni/articles/v17_theme_and_palette.html)
- [API reference](https://fbbnp8ncgd-create.github.io/SpaOmni/reference/index.html)

## Reproducibility and citation

Save intermediate Seurat objects with `saveRDS()` and record the input data, software versions, relevant dependencies, parameters and random seeds for reproducible analyses. Plotting functions provide a common `save_path` interface; `spaomni_style()` and `spaomni_save()` support consistent output formats.

Please use the [package citation](https://fbbnp8ncgd-create.github.io/SpaOmni/authors.html#citation) when referencing SpaOmni. The package is licensed under [MIT](https://fbbnp8ncgd-create.github.io/SpaOmni/LICENSE.html).

**Website maintainers:** this archive includes the R package source, vignette source files, and the prebuilt `docs/` site. The `site-src/` directory contains the customized homepage source files.
