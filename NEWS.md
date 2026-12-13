# SpaOmni 1.0.0

Initial public-release series of SpaOmni, an R toolkit for spatial
transcriptomics (ST), spatial proteomics (SP), and ST–SP integration.

## Features

- ST workflows for preprocessing, annotation, spatial domains, neighborhoods,
  multi-scale graph-diffusion (MSGD) niche analysis, communication,
  co-expression, functional enrichment, pseudotime, RNA velocity and CNV inference.
- SP workflows for preprocessing, annotation, spatial domains, cellular-contact
  and functional-state (CCX) niche analysis, and functional enrichment. CCX
  combines neighborhood composition, protein state and co-occurrence features.
- ST–SP integration, including coordinate registration, sample matching,
  RNA–protein marker mapping, joint embeddings and matched-pair niche validation.
- A consistent plotting style and figure export interface for PNG, PDF, SVG and TIFF.
- Function reference documentation and illustrated tutorials on the project website.

## Release preparation

- Align the CCX tutorial and website search examples with the default Delaunay
  contact-graph interface and documented channel weights.
- Include a release check script and synthetic-data tests for core MSGD, CCX
  and ST–SP integration workflows.

Requires R >= 4.1.0 and Seurat >= 5.0.0. Some workflows require optional
analysis backends; consult the package documentation for their requirements.
