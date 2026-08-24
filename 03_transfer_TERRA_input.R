# ==============================================================================
# 03_transfer_TERRA_input.R
# ==============================================================================
#
# Purpose
# -------
# Copy the validated TERRA input directory from the local workstation to a
# Google Drive for Desktop location used by Google Colab.
#
# This script does NOT generate or modify biological data.
# It only transfers already validated files and verifies that the copied files
# are complete and identical.
#
# Recommended repository location:
#
# inst/case_studies/spatial_DLPFC_TERRA/03_transfer_TERRA_input.R
#
# ==============================================================================


# ==============================================================================
# 1. USER SETTINGS
# ==============================================================================

# Local directory created by 02_export_TERRA_input.R
#
# For a fully portable GitHub workflow, preferably point this to the repository
# derived-data location:
#
# data/derived/TERRA_input
#
# If using your existing local analysis directory, change this path accordingly.

local_input_dir <- "data/derived/TERRA_input"


# ------------------------------------------------------------------------------
# Google Drive root
#
# Recommended:
# Define this outside the script using an environment variable.
#
# Example local .Renviron entry:
#
# LONGOMICSTRAJ_GOOGLE_DRIVE=J:/My Drive
#
# Do NOT commit your personal .Renviron file to GitHub.
# ------------------------------------------------------------------------------

google_drive_root <- Sys.getenv(
  "LONGOMICSTRAJ_GOOGLE_DRIVE"
)


# ------------------------------------------------------------------------------
# Optional fallback for interactive local use.
#
# Set to your mounted Google Drive path if the environment variable has not
# yet been configured.
# ------------------------------------------------------------------------------

if (google_drive_root == "") {
  
  google_drive_root <- "J:/My Drive"
  
  warning(
    paste0(
      "LONGOMICSTRAJ_GOOGLE_DRIVE is not set. ",
      "Using local fallback path: ",
      google_drive_root
    )
  )
}


google_input_dir <- file.path(
  google_drive_root,
  "LongOmicsTraj_TERRA",
  "input"
)


# ==============================================================================
# 2. CHECK SOURCE AND DESTINATION
# ==============================================================================

cat(
  "\n============================================================\n",
  "TERRA INPUT TRANSFER\n",
  "============================================================\n",
  sep = ""
)

cat(
  "\nLocal source:\n",
  local_input_dir,
  "\n",
  sep = ""
)

cat(
  "\nGoogle Drive destination:\n",
  google_input_dir,
  "\n",
  sep = ""
)


if (!dir.exists(
  local_input_dir
)) {
  stop(
    "Local TERRA input directory does not exist:\n",
    local_input_dir
  )
}


if (!dir.exists(
  google_drive_root
)) {
  stop(
    "Google Drive root does not exist:\n",
    google_drive_root
  )
}


dir.create(
  google_input_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


if (!dir.exists(
  google_input_dir
)) {
  stop(
    "Could not create Google Drive input directory:\n",
    google_input_dir
  )
}


# ==============================================================================
# 3. VALIDATE LOCAL EXPORT BEFORE TRANSFER
# ==============================================================================

local_files <- list.files(
  local_input_dir,
  recursive = TRUE,
  full.names = TRUE
)


if (length(
  local_files
) == 0) {
  stop(
    "No files found in local TERRA input directory."
  )
}


n_counts <- sum(
  grepl(
    "_counts\\.mtx$",
    local_files
  )
)

n_genes <- sum(
  grepl(
    "_genes\\.tsv$",
    local_files
  )
)

n_spots <- sum(
  grepl(
    "_spots\\.tsv$",
    local_files
  )
)


cat(
  "\nLocal input file summary:\n"
)

cat(
  "Count matrices: ",
  n_counts,
  "\n",
  sep = ""
)

cat(
  "Gene files: ",
  n_genes,
  "\n",
  sep = ""
)

cat(
  "Spot files: ",
  n_spots,
  "\n",
  sep = ""
)


if (
  n_counts != 12 ||
  n_genes != 12 ||
  n_spots != 12
) {
  stop(
    paste0(
      "Local export does not contain the expected 12 count, ",
      "12 gene and 12 spot files."
    )
  )
}


# ==============================================================================
# 4. CHECK EXPORT SUMMARY IF AVAILABLE
# ==============================================================================

summary_file <- file.path(
  local_input_dir,
  "TERRA_export_summary.csv"
)


if (file.exists(
  summary_file
)) {
  
  export_summary <- read.csv(
    summary_file,
    stringsAsFactors = FALSE
  )
  
  cat(
    "\nTERRA export summary:\n"
  )
  
  print(
    export_summary
  )
  
  
  stopifnot(
    nrow(
      export_summary
    ) == 12
  )
  
  
  stopifnot(
    sum(
      export_summary$n_spots
    ) == 47681
  )
  
  
  if (length(
    unique(
      export_summary$n_genes
    )
  ) != 1) {
    stop(
      "Number of genes is not identical across tissue sections."
    )
  }
  
  
  cat(
    "\nExport-summary validation passed.\n"
  )
  
} else {
  
  warning(
    "TERRA_export_summary.csv was not found. ",
    "Proceeding with file-level validation only."
  )
}


# ==============================================================================
# 5. CONSTRUCT DESTINATION PATHS
# ==============================================================================

relative_paths <- substring(
  local_files,
  nchar(
    local_input_dir
  ) + 2
)


destination_files <- file.path(
  google_input_dir,
  relative_paths
)


# ==============================================================================
# 6. COPY FILES
# ==============================================================================

copy_success <- logical(
  length(
    local_files
  )
)


cat(
  "\n============================================================\n",
  "COPYING FILES\n",
  "============================================================\n",
  sep = ""
)


for (i in seq_along(
  local_files
)) {
  
  destination_file <- destination_files[i]
  
  
  dir.create(
    dirname(
      destination_file
    ),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  copy_success[i] <- file.copy(
    from = local_files[i],
    to = destination_file,
    overwrite = TRUE,
    copy.mode = TRUE,
    copy.date = TRUE
  )
  
  
  cat(
    sprintf(
      "%3d/%3d  %-50s %s\n",
      i,
      length(local_files),
      basename(
        local_files[i]
      ),
      ifelse(
        copy_success[i],
        "OK",
        "FAILED"
      )
    )
  )
}


if (!all(
  copy_success
)) {
  
  failed <- local_files[
    !copy_success
  ]
  
  stop(
    "The following files failed to copy:\n",
    paste(
      failed,
      collapse = "\n"
    )
  )
}


cat(
  "\nAll files copied successfully.\n"
)


# ==============================================================================
# 7. VALIDATE DESTINATION FILE COUNTS
# ==============================================================================

drive_files <- list.files(
  google_input_dir,
  recursive = TRUE,
  full.names = TRUE
)


drive_n_counts <- sum(
  grepl(
    "_counts\\.mtx$",
    drive_files
  )
)

drive_n_genes <- sum(
  grepl(
    "_genes\\.tsv$",
    drive_files
  )
)

drive_n_spots <- sum(
  grepl(
    "_spots\\.tsv$",
    drive_files
  )
)


cat(
  "\nGoogle Drive input summary:\n"
)

cat(
  "Count matrices: ",
  drive_n_counts,
  "\n",
  sep = ""
)

cat(
  "Gene files: ",
  drive_n_genes,
  "\n",
  sep = ""
)

cat(
  "Spot files: ",
  drive_n_spots,
  "\n",
  sep = ""
)


stopifnot(
  drive_n_counts == 12
)

stopifnot(
  drive_n_genes == 12
)

stopifnot(
  drive_n_spots == 12
)


cat(
  "\nGoogle Drive file-count validation passed.\n"
)


# ==============================================================================
# 8. VERIFY COPIED FILE SIZES
# ==============================================================================

local_info <- file.info(
  local_files
)

drive_info <- file.info(
  destination_files
)


size_check <- data.frame(
  
  file =
    basename(
      local_files
    ),
  
  local_size =
    local_info$size,
  
  drive_size =
    drive_info$size,
  
  identical_size =
    local_info$size ==
    drive_info$size,
  
  stringsAsFactors = FALSE
)


if (!all(
  size_check$identical_size
)) {
  
  print(
    size_check[
      !size_check$identical_size,
      ,
      drop = FALSE
    ]
  )
  
  stop(
    "One or more copied files differ in size."
  )
}


cat(
  "File-size validation passed.\n"
)


# ==============================================================================
# 9. MD5 VALIDATION
# ==============================================================================

cat(
  "\n============================================================\n",
  "CHECKSUM VALIDATION\n",
  "============================================================\n",
  sep = ""
)


local_md5 <- tools::md5sum(
  local_files
)

drive_md5 <- tools::md5sum(
  destination_files
)


checksum_validation <- data.frame(
  
  file =
    basename(
      local_files
    ),
  
  local_md5 =
    unname(
      local_md5
    ),
  
  drive_md5 =
    unname(
      drive_md5
    ),
  
  identical =
    unname(
      local_md5
    ) ==
    unname(
      drive_md5
    ),
  
  stringsAsFactors = FALSE
)


if (!all(
  checksum_validation$identical
)) {
  
  print(
    checksum_validation[
      !checksum_validation$identical,
      ,
      drop = FALSE
    ]
  )
  
  stop(
    "MD5 validation failed for one or more files."
  )
}


cat(
  "\nMD5 validation passed for all transferred files.\n"
)


# ==============================================================================
# 10. SAVE TRANSFER LOG
# ==============================================================================

transfer_log <- data.frame(
  
  source =
    normalizePath(
      local_files,
      winslash = "/",
      mustWork = FALSE
    ),
  
  destination =
    normalizePath(
      destination_files,
      winslash = "/",
      mustWork = FALSE
    ),
  
  copied =
    copy_success,
  
  local_size =
    local_info$size,
  
  destination_size =
    drive_info$size,
  
  local_md5 =
    unname(
      local_md5
    ),
  
  destination_md5 =
    unname(
      drive_md5
    ),
  
  checksum_identical =
    checksum_validation$identical,
  
  stringsAsFactors = FALSE
)


transfer_log_file <- file.path(
  local_input_dir,
  "TERRA_GoogleDrive_transfer_log.csv"
)


write.csv(
  transfer_log,
  transfer_log_file,
  row.names = FALSE
)


cat(
  "\nTransfer log written to:\n",
  transfer_log_file,
  "\n",
  sep = ""
)


# ==============================================================================
# 11. WRITE TRANSFER METADATA
# ==============================================================================

transfer_metadata <- c(
  
  "LongOmicsTraj / TERRA input transfer",
  
  "",
  
  paste0(
    "Transfer time: ",
    Sys.time()
  ),
  
  "",
  
  paste0(
    "Local source: ",
    normalizePath(
      local_input_dir,
      winslash = "/",
      mustWork = FALSE
    )
  ),
  
  paste0(
    "Google Drive destination: ",
    normalizePath(
      google_input_dir,
      winslash = "/",
      mustWork = FALSE
    )
  ),
  
  "",
  
  paste0(
    "Files transferred: ",
    length(
      local_files
    )
  ),
  
  paste0(
    "Count matrices: ",
    drive_n_counts
  ),
  
  paste0(
    "Gene files: ",
    drive_n_genes
  ),
  
  paste0(
    "Spot files: ",
    drive_n_spots
  ),
  
  "",
  
  "All transferred files passed:",
  "- file-copy check",
  "- file-size comparison",
  "- MD5 checksum comparison",
  
  "",
  
  "The Google Drive directory is used as the persistent data bridge",
  "between the local R workflow and the Google Colab TERRA environment."
)


writeLines(
  transfer_metadata,
  file.path(
    local_input_dir,
    "TERRA_transfer_metadata.txt"
  )
)


# ==============================================================================
# 12. FINAL SUMMARY
# ==============================================================================

cat(
  "\n============================================================\n",
  "TERRA INPUT TRANSFER COMPLETE\n",
  "============================================================\n",
  sep = ""
)


cat(
  "\nSource:\n",
  local_input_dir,
  "\n",
  sep = ""
)

cat(
  "\nDestination:\n",
  google_input_dir,
  "\n",
  sep = ""
)

cat(
  "\nFiles transferred: ",
  length(
    local_files
  ),
  "\n",
  sep = ""
)

cat(
  "Count matrices: ",
  drive_n_counts,
  "\n",
  sep = ""
)

cat(
  "Gene files: ",
  drive_n_genes,
  "\n",
  sep = ""
)

cat(
  "Spot files: ",
  drive_n_spots,
  "\n",
  sep = ""
)

cat(
  "\nAll copied files have identical MD5 checksums.\n"
)

cat(
  "\nGoogle Colab should now see these files under:\n"
)

cat(
  "/content/drive/MyDrive/LongOmicsTraj_TERRA/input\n"
)

cat(
  "\n============================================================\n"
)