# SpaOmni case studies

Analysis scripts for the three spatial omics case studies in the SpaOmni manuscript.

## Usage

Install [SpaOmni v1.0.0](https://github.com/fbbnp8ncgd-create/SpaOmni) and the required dependencies. Place data in each case's `input/` directory and run the numbered scripts from `01` onward using `Rscript` in the corresponding case directory.

## Data

| Case | Data resource | Local inputs | Manuscript figures and table |
| --- | --- | --- | --- |
| `PRAD_ST` | [SpatialFusion](https://zenodo.org/records/20934900) | `preprocessed_PRAD.h5ad`; TCGA-PRAD data retrieved in step 07 | Fig. 4, Figs. S1–S2 |
| `TNBC_SP` | [MIBI](https://doi.org/10.6084/m9.figshare.19224720.v1) | `tnbc.h5ad`, [clinical data](https://raw.githubusercontent.com/aalokpatwa/rasp-mibi/main/intermediate_data/covariate_rsf_data.csv), [Point4 images](https://www.angelolab.com/mibi-data) | Fig. 5, Fig. S3 |
| `COAD_MO` | [SPATCH](https://spatch.pku-genomics.org/) | `adata.h5ad`, `adata_codex.h5ad` | Fig. 6b–h, Figs. S4–S5, Table S1 |

## Additional requirements

- **PRAD:** GSVA.
- **TNBC:** `deldir` (use an R library without `geometry`); Sample4 CSVs can be extracted in step 01. Place the five marker TIFFs in `input/Point4/`.
- **COAD:** Python 3 with `numpy` and `h5py`; use an R library without GSVA for mean-z scoring.
