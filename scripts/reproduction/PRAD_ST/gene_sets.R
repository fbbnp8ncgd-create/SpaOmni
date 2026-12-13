# Curated functional programs assembled from canonical Hallmark/Reactome/GO members and prostate literature markers.
# These are the original custom lists, not unmodified downloaded MSigDB sets.
MIN_SET_SIZE <- 5L

FUNCTIONAL_PROGRAMS <- list(

  Proliferation = c(
    "MKI67", "TOP2A", "CCNB1", "CCNA2", "CDK1", "PCNA", "BIRC5", "AURKA",
    "AURKB", "TYMS", "RRM2", "UBE2C", "CENPF", "NUSAP1", "TPX2", "MCM2",
    "MCM7", "PLK1", "FOXM1", "E2F1", "CDC20", "KIF11", "TK1", "CHEK1"),

  `AR signaling` = c(
    "AR", "KLK3", "KLK2", "NKX3-1", "TMPRSS2", "FOLH1", "FKBP5", "STEAP4",
    "PMEPA1", "ABCC4", "NDRG1", "ZBTB16", "SLC45A3", "ACP3", "ACPP",
    "CAMKK2", "HOMER2", "SOCS2", "ELL2", "GNMT", "MAF", "PCA3", "TMEFF2",
    "PCGEM1", "STEAP1", "STEAP2"),

  # Junction / polarity / epithelial-integrity genes. The basal hemidesmosome
  # genes the panel does carry (LAMB3, ITGB4, DST, ...) are deliberately left
  # out: they would turn this into a basal program and collide with the
  # basal/progenitor niche rather than measuring differentiation.
  `Epithelial differentiation` = c(
    "KRT8", "KRT18", "KRT19", "KRT7", "KRT20", "CDH1", "EPCAM", "CLDN3",
    "CLDN4", "CLDN7", "ESRP1", "GRHL2", "MUC1", "SPINT1", "RAB25", "ELF3",
    "KRT15", "OCLN", "TJP1", "SCNN1A"),

  EMT = c(
    "VIM", "FN1", "CDH2", "SNAI1", "SNAI2", "TWIST1", "ZEB1", "ZEB2",
    "SPARC", "TGFBI", "SERPINE1", "TAGLN", "THBS2", "COL1A1", "COL5A2",
    "MMP2", "ITGB1", "LOXL2", "CALD1", "MSN", "TPM1"),

  Hypoxia = c(
    "HIF1A", "VEGFA", "CA9", "SLC2A1", "ADM", "NDRG1", "PGK1", "LDHA",
    "ALDOA", "ENO1", "BNIP3", "P4HA1", "EGLN3", "ANKRD37", "DDIT4",
    "PLOD2", "ERO1A", "VHL"),

  Glycolysis = c(
    "HK1", "HK2", "PFKP", "PFKL", "ALDOA", "GAPDH", "PGK1", "PGAM1",
    "ENO1", "ENO2", "PKM", "LDHA", "SLC2A1", "SLC16A3", "TPI1", "GPI"),

  `WNT / stemness` = c(
    "WNT5A", "WNT7B", "WNT2", "LGR5", "AXIN2", "LEF1", "TCF7", "CTNNB1",
    "SOX9", "SOX2", "NOTCH1", "PROM1", "ALDH1A1", "FZD1", "FZD7", "RSPO3",
    "DKK1", "SFRP1", "SFRP2", "TCF7L2", "JAG1"),

  `Fibroblast / ECM` = c(
    "COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "COL6A2", "COL6A3",
    "FN1", "LUM", "DCN", "POSTN", "FBN1", "FAP", "PDGFRA", "PDGFRB",
    "THY1", "SPARC", "MMP2", "MMP11", "TIMP1", "VCAN", "BGN", "FBLN1",
    "CCDC80", "ELN", "COL4A1", "COL5A1", "COL5A2", "COL10A1", "COL11A1",
    "COL18A1", "SULF1", "INHBA", "CTHRC1", "ASPN", "MFAP5", "TNC",
    "LRRC15"),

  `TGF-beta` = c(
    "TGFB1", "TGFB2", "TGFB3", "TGFBR1", "TGFBR2", "TGFBR3", "SMAD3",
    "SMAD7", "SERPINE1", "SKIL", "THBS1", "LTBP1", "LTBP2", "JUNB",
    "ID1", "ID3", "CCN2", "BMP4", "BMP5"),

  Angiogenesis = c(
    "PECAM1", "VWF", "CDH5", "KDR", "FLT1", "TEK", "ANGPT2", "ESM1",
    "VEGFA", "VEGFB", "VEGFC", "NOTCH4", "PLVAP", "EGFL7", "RAMP2",
    "SOX17", "ENG", "CLDN5", "EPAS1", "CAVIN2", "THBD"),

  `Inflammatory response` = c(
    "IL1B", "IL6", "CXCL1", "CXCL2", "CXCL3", "CXCL8", "CCL2", "CCL20",
    "TNF", "PTGS2", "NFKB1", "NFKBIA", "SOD2", "SERPINA3", "S100A8",
    "S100A9", "ICAM1", "SELE", "IL1A", "IL1RN", "CFB", "C3"),

  `Interferon response` = c(
    "ISG15", "IFI6", "IFI44L", "IFIT1", "IFIT3", "MX1", "OAS1", "OAS2",
    "STAT1", "STAT2", "IRF1", "IRF7", "B2M", "HLA-A", "HLA-B", "HLA-C",
    "HLA-DRA", "CXCL9", "CXCL10", "CXCL11", "GBP1", "PSMB9", "TAP1"),

  Cytotoxicity = c(
    "CD8A", "CD8B", "GZMA", "GZMB", "GZMK", "GZMH", "PRF1", "NKG7",
    "KLRD1", "KLRG1", "IFNG", "CCL5", "CST7", "GNLY", "EOMES", "CD3E",
    "CD3D", "CD2"),

  Macrophage = c(
    "CD68", "CD163", "MRC1", "MSR1", "CSF1R", "MARCO", "C1QA", "C1QB",
    "C1QC", "LYZ", "ITGAM", "SIRPA", "TREM2", "APOE", "SPP1", "MERTK",
    "CD14", "FCGR1A", "AIF1"),

  Neutrophil = c(
    "FCGR3B", "CSF3R", "CXCR1", "CXCR2", "S100A8", "S100A9", "S100A12",
    "ELANE", "MPO", "FPR1", "FPR2", "AQP9", "TREM1", "SELL", "IL1R2",
    "CEACAM3", "NCF2", "CLEC4D", "C5AR1", "FCAR", "BCL2A1")
)
