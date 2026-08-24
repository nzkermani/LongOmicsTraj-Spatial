# ==============================================================================
# 02_export_TERRA_input.R
# ==============================================================================
#
# Purpose
# -------
# Export raw spot-level Visium data from the DLPFC SingleCellExperiment for
# zero-shot TERRA inference.
#
# TERRA receives:
#   - raw counts
#   - unique gene symbols
#   - tissue-section identity
#   - globally unique spot IDs
#   - Visium array coordinates
#
# TERRA does NOT receive:
#   - LongOmicsTraj topology labels
#   - OTS values
#   - GO/Reactome results
#
# The LongOmicsTraj labels are exported into a separate file and joined only
# after TERRA inference.
#
# Expected objects
# ----------------
# spe
# ots_spatial
#
# ==============================================================================


# ==============================================================================
# 1. PACKAGES
# ==============================================================================

library(Matrix)
library(dplyr)
library(SingleCellExperiment)
library(SummarizedExperiment)


# ==============================================================================
# 2. OUTPUT DIRECTORY
# ==============================================================================

terra_export_dir <- "data/derived/TERRA_input"

dir.create(
  terra_export_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# 3. CHECK REQUIRED OBJECTS
# ==============================================================================

if (!exists("spe")) {
  stop(
    "Object 'spe' was not found."
  )
}

if (!exists("ots_spatial")) {
  stop(
    "Object 'ots_spatial' was not found."
  )
}


# ==============================================================================
# 4. EXTRACT DATA
# ==============================================================================

counts_spot <- SummarizedExperiment::assay(
  spe,
  "counts"
)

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


# ==============================================================================
# 5. CLEAN GENE SYMBOLS
# ==============================================================================

gene_symbols_original <- as.character(
  rd_spot$gene_name
)

valid_symbol <- (
  !is.na(gene_symbols_original) &
    gene_symbols_original != ""
)

duplicated_symbol <- duplicated(
  gene_symbols_original
)

keep_gene <- (
  valid_symbol &
    !duplicated_symbol
)

gene_filter_log <- data.frame(
  gene_id = if (
    "gene_id" %in% colnames(rd_spot)
  ) {
    rd_spot$gene_id
  } else {
    rownames(rd_spot)
  },
  gene_name = gene_symbols_original,
  retained = keep_gene,
  stringsAsFactors = FALSE
)

write.csv(
  gene_filter_log,
  file.path(
    terra_export_dir,
    "TERRA_gene_symbol_filter_log.csv"
  ),
  row.names = FALSE
)


counts_spot <- counts_spot[
  keep_gene,
  ,
  drop = FALSE
]

gene_symbols <- gene_symbols_original[
  keep_gene
]

rownames(
  counts_spot
) <- gene_symbols


if (anyDuplicated(
  gene_symbols
) > 0) {
  stop(
    "Duplicated gene symbols remain."
  )
}


# ==============================================================================
# 6. DEFINE SAMPLES
# ==============================================================================

sample_ids <- sort(
  unique(
    as.character(
      cd_spot$sample_id
    )
  )
)

sample_ids <- sample_ids[
  !is.na(sample_ids) &
    sample_ids != ""
]


# ==============================================================================
# 7. EXPORT EACH TISSUE SECTION
# ==============================================================================

for (sid in sample_ids) {
  
  cat(
    "\nExporting sample:",
    sid,
    "\n"
  )
  
  keep_spots <- (
    as.character(
      cd_spot$sample_id
    ) == sid
  )
  
  mat <- counts_spot[
    ,
    keep_spots,
    drop = FALSE
  ]
  
  meta <- cd_spot[
    keep_spots,
    ,
    drop = FALSE
  ]
  
  if (ncol(mat) != nrow(meta)) {
    stop(
      "Matrix/metadata mismatch for sample ",
      sid
    )
  }
  
  
  original_barcode <- as.character(
    meta$barcode
  )
  
  unique_spot_id <- paste(
    sid,
    original_barcode,
    sep = "_"
  )
  
  if (anyDuplicated(
    unique_spot_id
  ) > 0) {
    
    unique_spot_id <- make.unique(
      unique_spot_id,
      sep = "_dup"
    )
  }
  
  
  # AnnData expects observations x variables.
  mat_t <- Matrix::t(
    mat
  )
  
  rownames(
    mat_t
  ) <- unique_spot_id
  
  colnames(
    mat_t
  ) <- gene_symbols
  
  
  # --------------------------------------------------------------------------
  # Filenames
  # --------------------------------------------------------------------------
  
  counts_file <- file.path(
    terra_export_dir,
    paste0(
      "sample_",
      sid,
      "_counts.mtx"
    )
  )
  
  genes_file <- file.path(
    terra_export_dir,
    paste0(
      "sample_",
      sid,
      "_genes.tsv"
    )
  )
  
  spots_file <- file.path(
    terra_export_dir,
    paste0(
      "sample_",
      sid,
      "_spots.tsv"
    )
  )
  
  
  # --------------------------------------------------------------------------
  # Matrix
  # --------------------------------------------------------------------------
  
  Matrix::writeMM(
    mat_t,
    counts_file
  )
  
  
  # --------------------------------------------------------------------------
  # Genes
  # --------------------------------------------------------------------------
  
  write.table(
    data.frame(
      gene = colnames(
        mat_t
      )
    ),
    genes_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  
  # --------------------------------------------------------------------------
  # Spot metadata
  # --------------------------------------------------------------------------
  
  spot_metadata <- data.frame(
    
    spot_id =
      rownames(
        mat_t
      ),
    
    barcode =
      original_barcode,
    
    sample_id =
      as.character(
        meta$sample_id
      ),
    
    subject =
      as.character(
        meta$subject
      ),
    
    position =
      if (
        "position" %in% colnames(meta)
      ) {
        as.character(
          meta$position
        )
      } else {
        NA_character_
      },
    
    replicate =
      if (
        "replicate" %in% colnames(meta)
      ) {
        as.character(
          meta$replicate
        )
      } else {
        NA_character_
      },
    
    array_row =
      as.integer(
        meta$row
      ),
    
    array_col =
      as.integer(
        meta$col
      ),
    
    image_row =
      as.numeric(
        meta$imagerow
      ),
    
    image_col =
      as.numeric(
        meta$imagecol
      ),
    
    stringsAsFactors = FALSE
  )
  
  
  write.table(
    spot_metadata,
    spots_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )
  
  cat(
    "Spots:",
    nrow(mat_t),
    "| Genes:",
    ncol(mat_t),
    "\n"
  )
}


# ==============================================================================
# 8. REBUILD SUMMARY DIRECTLY FROM EXPORTED FILES
# ==============================================================================

export_summary <- dplyr::bind_rows(
  lapply(
    sample_ids,
    function(sid) {
      
      spots_file <- file.path(
        terra_export_dir,
        paste0(
          "sample_",
          sid,
          "_spots.tsv"
        )
      )
      
      genes_file <- file.path(
        terra_export_dir,
        paste0(
          "sample_",
          sid,
          "_genes.tsv"
        )
      )
      
      counts_file <- file.path(
        terra_export_dir,
        paste0(
          "sample_",
          sid,
          "_counts.mtx"
        )
      )
      
      
      stopifnot(
        file.exists(spots_file),
        file.exists(genes_file),
        file.exists(counts_file)
      )
      
      
      spots <- read.delim(
        spots_file,
        stringsAsFactors = FALSE
      )
      
      genes <- read.delim(
        genes_file,
        header = FALSE,
        stringsAsFactors = FALSE
      )
      
      
      data.frame(
        sample_id = sid,
        subject = unique(
          spots$subject
        )[1],
        n_spots = nrow(
          spots
        ),
        n_genes = nrow(
          genes
        ),
        counts_file = basename(
          counts_file
        ),
        genes_file = basename(
          genes_file
        ),
        spots_file = basename(
          spots_file
        ),
        stringsAsFactors = FALSE
      )
    }
  )
)


# ==============================================================================
# 9. VALIDATE EXPORT
# ==============================================================================

expected_samples <- length(
  sample_ids
)

expected_spots <- ncol(
  spe
)

expected_genes <- length(
  gene_symbols
)


stopifnot(
  nrow(export_summary) ==
    expected_samples
)

stopifnot(
  sum(export_summary$n_spots) ==
    expected_spots
)

stopifnot(
  all(
    export_summary$n_genes ==
      expected_genes
  )
)


cat(
  "\nEXPORT VALIDATION PASSED\n"
)

cat(
  "Samples:",
  nrow(export_summary),
  "\n"
)

cat(
  "Total spots:",
  sum(export_summary$n_spots),
  "\n"
)

cat(
  "Genes per sample:",
  expected_genes,
  "\n"
)


write.csv(
  export_summary,
  file.path(
    terra_export_dir,
    "TERRA_export_summary.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 10. EXPORT LONGOMICSTRAJ LABELS SEPARATELY
# ==============================================================================

topology_labels <- ots_spatial |>
  dplyr::select(
    gene,
    shape_family
  ) |>
  dplyr::filter(
    !is.na(gene),
    gene != "",
    !is.na(shape_family),
    shape_family != ""
  ) |>
  dplyr::distinct()


write.csv(
  topology_labels,
  file.path(
    terra_export_dir,
    "LongOmicsTraj_topology_labels.csv"
  ),
  row.names = FALSE
)


cat(
  "\nTopology-labelled genes:",
  nrow(topology_labels),
  "\n"
)


# ==============================================================================
# 11. FILE CHECKSUMS
# ==============================================================================

files_for_checksum <- list.files(
  terra_export_dir,
  full.names = TRUE
)

checksums <- tools::md5sum(
  files_for_checksum
)

checksum_table <- data.frame(
  file = basename(
    names(checksums)
  ),
  md5 = unname(
    checksums
  ),
  stringsAsFactors = FALSE
)

write.csv(
  checksum_table,
  file.path(
    terra_export_dir,
    "TERRA_file_checksums_md5.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 12. SESSION INFORMATION
# ==============================================================================

sink(
  file.path(
    terra_export_dir,
    "R_sessionInfo_export_TERRA.txt"
  )
)

print(
  sessionInfo()
)

sink()


cat(
  "\n============================================\n",
  "TERRA INPUT EXPORT COMPLETE\n",
  "============================================\n",
  sep = ""
)

cat(
  "Output directory:\n",
  terra_export_dir,
  "\n"
)

cat(
  "\nTERRA input contains no topology labels.\n"
)

cat(
  "Topology labels remain in a separate file until after TERRA inference.\n"
)