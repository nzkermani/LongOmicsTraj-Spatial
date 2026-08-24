# ==============================================================================
# 01_prepare_DLPFC_data.R
# ==============================================================================
#
# Purpose
# -------
# Prepare the publicly available spatialLIBD DLPFC dataset for two independent
# downstream representations:
#
#   1. LongOmicsTraj / OTS using layer-level aggregated expression
#   2. TERRA using original spot-level Visium counts and spatial coordinates
#
# The two branches remain separate until the final representation-concordance
# analysis.
#
# Data source
# -----------
# spatialLIBD processed dorsolateral prefrontal cortex (DLPFC) dataset.
#
# Expected objects created
# ------------------------
# sce_layer
#   Layer-level aggregated SingleCellExperiment used for LongOmicsTraj.
#
# spe
#   Spot-level SingleCellExperiment containing raw counts and Visium metadata.
#
# expr
#   Layer-level log-normalised expression matrix with gene symbols where possible.
#
# metadata
#   Metadata describing sample and cortical-layer ordering.
#
# ==============================================================================


# ==============================================================================
# 1. PACKAGE INSTALLATION
# ==============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c(
  "spatialLIBD",
  "SingleCellExperiment",
  "SummarizedExperiment",
  "S4Vectors"
)

for (pkg in bioc_packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    
    BiocManager::install(
      pkg,
      ask = FALSE,
      update = FALSE
    )
  }
}


if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}


if (!requireNamespace("LongOmicsTraj", quietly = TRUE)) {
  
  remotes::install_github(
    "nzkermani/LongOmicsTraj",
    upgrade = "never"
  )
}


# ==============================================================================
# 2. LOAD PACKAGES
# ==============================================================================

library(spatialLIBD)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(S4Vectors)
library(LongOmicsTraj)


# ==============================================================================
# 3. DOWNLOAD LAYER-LEVEL DLPFC DATA
# ==============================================================================

sce_layer <- spatialLIBD::fetch_data(
  type = "sce_layer"
)

cat("\n=== Layer-level DLPFC object ===\n")
print(sce_layer)

cat("\nDimensions:\n")
print(dim(sce_layer))

cat("\nAvailable assays:\n")
print(
  SummarizedExperiment::assayNames(
    sce_layer
  )
)


# ==============================================================================
# 4. EXTRACT LAYER-LEVEL EXPRESSION
# ==============================================================================

expr <- SummarizedExperiment::assay(
  sce_layer,
  "logcounts"
)

cat("\nLayer-level expression dimensions:\n")
print(dim(expr))


# ==============================================================================
# 5. REPLACE ENSEMBL IDS WITH UNIQUE GENE SYMBOLS WHERE AVAILABLE
# ==============================================================================

rd_layer <- as.data.frame(
  SummarizedExperiment::rowData(
    sce_layer
  )
)

if (!"gene_name" %in% colnames(rd_layer)) {
  stop(
    "rowData(sce_layer) does not contain 'gene_name'."
  )
}

gene_names <- as.character(
  rd_layer$gene_name
)

good_gene <- (
  !is.na(gene_names) &
    gene_names != "" &
    !duplicated(gene_names)
)

expr <- expr[
  good_gene,
  ,
  drop = FALSE
]

rownames(expr) <- gene_names[
  good_gene
]

cat(
  "\nGenes retained after symbol cleaning:",
  nrow(expr),
  "\n"
)


# ==============================================================================
# 6. BUILD LAYER-LEVEL METADATA
# ==============================================================================

cd_layer <- as.data.frame(
  SummarizedExperiment::colData(
    sce_layer
  )
)

sample_layer_names <- colnames(
  sce_layer
)

# Expected naming pattern:
#
#   151507_Layer1
#   151507_Layer2
#   ...
#   151507_WM
#
# Parse sample and layer directly from column names.

sample_id <- sub(
  "_.*$",
  "",
  sample_layer_names
)

layer_raw <- sub(
  "^[^_]+_",
  "",
  sample_layer_names
)

# Standardise cortical-layer labels.
layer <- layer_raw

layer[
  layer %in% c(
    "Layer1",
    "L1"
  )
] <- "L1"

layer[
  layer %in% c(
    "Layer2",
    "L2"
  )
] <- "L2"

layer[
  layer %in% c(
    "Layer3",
    "L3"
  )
] <- "L3"

layer[
  layer %in% c(
    "Layer4",
    "L4"
  )
] <- "L4"

layer[
  layer %in% c(
    "Layer5",
    "L5"
  )
] <- "L5"

layer[
  layer %in% c(
    "Layer6",
    "L6"
  )
] <- "L6"

layer[
  grepl(
    "^WM$|white",
    layer,
    ignore.case = TRUE
  )
] <- "WM"


layer_order <- c(
  "L1",
  "L2",
  "L3",
  "L4",
  "L5",
  "L6",
  "WM"
)

metadata <- data.frame(
  sample_id = sample_id,
  layer = factor(
    layer,
    levels = layer_order,
    ordered = TRUE
  ),
  column_id = sample_layer_names,
  stringsAsFactors = FALSE
)


cat("\nLayer-level metadata:\n")
print(
  head(
    metadata,
    20
  )
)

cat("\nLayer counts:\n")
print(
  table(
    metadata$layer,
    useNA = "ifany"
  )
)


# ==============================================================================
# 7. DOWNLOAD SPOT-LEVEL DLPFC DATA
# ==============================================================================

# The spot-level object is used only for the independent TERRA branch.

spe <- spatialLIBD::fetch_data(
  type = "spe"
)

cat("\n=== Spot-level DLPFC object ===\n")
print(class(spe))
print(dim(spe))

cat("\nAvailable spot-level assays:\n")
print(
  SummarizedExperiment::assayNames(
    spe
  )
)


# ==============================================================================
# 8. VERIFY SPOT-LEVEL METADATA
# ==============================================================================

cd_spot <- as.data.frame(
  SummarizedExperiment::colData(
    spe
  )
)

rd_spot <- as.data.frame(
  SummarizedExperiment::rowData(
    spe
  )
)

required_spot_columns <- c(
  "barcode",
  "sample_id",
  "subject",
  "row",
  "col",
  "imagerow",
  "imagecol"
)

missing_spot_columns <- setdiff(
  required_spot_columns,
  colnames(cd_spot)
)

if (length(missing_spot_columns) > 0) {
  stop(
    "Missing required spot metadata columns: ",
    paste(
      missing_spot_columns,
      collapse = ", "
    )
  )
}


if (!"gene_name" %in% colnames(rd_spot)) {
  stop(
    "rowData(spe) does not contain 'gene_name'."
  )
}


# ==============================================================================
# 9. VERIFY RAW COUNTS
# ==============================================================================

counts_spot <- SummarizedExperiment::assay(
  spe,
  "counts"
)

set.seed(20260822)

rr <- sample(
  seq_len(
    nrow(counts_spot)
  ),
  min(
    500,
    nrow(counts_spot)
  )
)

cc <- sample(
  seq_len(
    ncol(counts_spot)
  ),
  min(
    500,
    ncol(counts_spot)
  )
)

vals <- as.numeric(
  counts_spot[
    rr,
    cc
  ]
)

stopifnot(
  all(
    vals >= 0,
    na.rm = TRUE
  )
)

stopifnot(
  all(
    abs(
      vals -
        round(vals)
    ) < 1e-8,
    na.rm = TRUE
  )
)

cat("\nRaw-count validation passed.\n")

cat(
  "Spot-level dimensions:",
  nrow(counts_spot),
  "genes x",
  ncol(counts_spot),
  "spots\n"
)


# ==============================================================================
# 10. CHARACTERISE SAMPLE STRUCTURE
# ==============================================================================

cat("\nSpots per sample:\n")
print(
  table(
    cd_spot$sample_id
  )
)

cat("\nSample by subject:\n")
print(
  table(
    cd_spot$sample_id,
    cd_spot$subject
  )
)


# ==============================================================================
# 11. SAVE R OBJECTS
# ==============================================================================

output_dir <- "data/derived/DLPFC"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  sce_layer,
  file.path(
    output_dir,
    "sce_layer.rds"
  )
)

saveRDS(
  spe,
  file.path(
    output_dir,
    "spe_spot_level.rds"
  )
)

saveRDS(
  expr,
  file.path(
    output_dir,
    "layer_expression_logcounts.rds"
  )
)

write.csv(
  metadata,
  file.path(
    output_dir,
    "layer_metadata.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 12. SAVE SESSION INFORMATION
# ==============================================================================

sink(
  file.path(
    output_dir,
    "R_sessionInfo_prepare_DLPFC.txt"
  )
)

print(
  sessionInfo()
)

sink()


cat(
  "\n============================================\n",
  "DLPFC PREPARATION COMPLETE\n",
  "============================================\n",
  sep = ""
)

cat(
  "Layer-level genes:",
  nrow(expr),
  "\n"
)

cat(
  "Layer-level observations:",
  ncol(expr),
  "\n"
)

cat(
  "Spot-level genes:",
  nrow(spe),
  "\n"
)

cat(
  "Spot-level observations:",
  ncol(spe),
  "\n"
)