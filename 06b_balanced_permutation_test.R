# ==============================================================================
# 06b_balanced_permutation_test.R
# ==============================================================================
#
# Purpose
# -------
# Test whether the positive LongOmicsTraj–TERRA topology-family separation
# observed after balancing family sizes exceeds that expected under random
# assignment of topology labels.
#
# For each TERRA representation:
#   1. randomly sample the same number of genes from each topology family;
#   2. calculate observed separation:
#
#          Delta = mean(between-family cosine distance)
#                  - mean(within-family cosine distance)
#
#   3. permute topology labels within the balanced gene set;
#   4. calculate a permutation p-value;
#   5. repeat across multiple independently balanced samples.
#
# Positive Delta means genes belonging to the same LongOmicsTraj topology
# family are closer in TERRA representation space than genes belonging to
# different families.
#
# ==============================================================================


# ==============================================================================
# 1. PACKAGES
# ==============================================================================

library(dplyr)
library(readr)
library(reticulate)


# ==============================================================================
# 2. CONFIGURATION
# ==============================================================================

sample_id <- "151507"

drive_root <- "J:/My Drive"

project_dir <- file.path(
  drive_root,
  "LongOmicsTraj_TERRA"
)

embedding_dir <- file.path(
  project_dir,
  "embeddings"
)

output_dir <- file.path(
  project_dir,
  "terra_output",
  "topology_separation"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Reproducible random seed
set.seed(20260822)


# Number of independently balanced datasets
n_balanced_iterations <- 100


# Number of label permutations within each balanced dataset
n_permutations <- 1000


# ==============================================================================
# 3. LOAD GENE METADATA
# ==============================================================================

metadata_file <- file.path(
  embedding_dir,
  paste0(
    "sample_",
    sample_id,
    "_TERRA_gene_metadata_valid.csv"
  )
)

gene_metadata <- readr::read_csv(
  metadata_file,
  show_col_types = FALSE
)


cat(
  "\n============================================================\n",
  "BALANCED TERRA TOPOLOGY PERMUTATION TEST\n",
  "============================================================\n"
)


cat(
  "\nGenes:",
  nrow(gene_metadata),
  "\n\n"
)


print(
  table(
    gene_metadata$shape_family
  )
)


# ==============================================================================
# 4. LOAD EMBEDDINGS
# ==============================================================================

reticulate::py_require("numpy")

np <- reticulate::import("numpy")


load_embedding <- function(filename) {
  
  x <- np$load(
    file.path(
      embedding_dir,
      filename
    )
  )
  
  x <- reticulate::py_to_r(x)
  
  as.matrix(x)
}


embedding_list <- list(
  
  Intrinsic =
    load_embedding(
      paste0(
        "sample_",
        sample_id,
        "_TERRA_gene_cell_valid.npy"
      )
    ),
  
  Spatial =
    load_embedding(
      paste0(
        "sample_",
        sample_id,
        "_TERRA_gene_spatial_valid.npy"
      )
    ),
  
  Neighborhood =
    load_embedding(
      paste0(
        "sample_",
        sample_id,
        "_TERRA_gene_neighborhood_valid.npy"
      )
    )
)


# ==============================================================================
# 5. VALIDATE EMBEDDINGS
# ==============================================================================

for (representation in names(embedding_list)) {
  
  x <- embedding_list[[representation]]
  
  stopifnot(
    nrow(x) ==
      nrow(gene_metadata)
  )
  
  stopifnot(
    all(is.finite(x))
  )
  
  cat(
    representation,
    ":",
    nrow(x),
    "genes x",
    ncol(x),
    "dimensions\n"
  )
}


# ==============================================================================
# 6. COSINE DISTANCE
# ==============================================================================

cosine_distance_matrix <- function(x) {
  
  norms <- sqrt(
    rowSums(x^2)
  )
  
  if (any(norms == 0)) {
    stop("Zero-length embedding vector detected.")
  }
  
  x <- x / norms
  
  similarity <- tcrossprod(x)
  
  similarity[
    similarity > 1
  ] <- 1
  
  similarity[
    similarity < -1
  ] <- -1
  
  1 - similarity
}


# ==============================================================================
# 7. SEPARATION STATISTIC
# ==============================================================================

separation_statistic <- function(
    distance_matrix,
    labels
) {
  
  same_family <- outer(
    labels,
    labels,
    FUN = "=="
  )
  
  upper <- upper.tri(
    distance_matrix
  )
  
  within <- distance_matrix[
    upper & same_family
  ]
  
  between <- distance_matrix[
    upper & !same_family
  ]
  
  mean(between) -
    mean(within)
}


# ==============================================================================
# 8. DETERMINE BALANCED FAMILY SIZE
# ==============================================================================

family_indices <- split(
  seq_len(nrow(gene_metadata)),
  gene_metadata$shape_family
)

family_sizes <- vapply(
  family_indices,
  length,
  integer(1)
)

balanced_n <- min(
  family_sizes
)


cat(
  "\nBalanced genes per family:",
  balanced_n,
  "\n"
)

cat(
  "Number of topology families:",
  length(family_indices),
  "\n"
)

cat(
  "Genes per balanced dataset:",
  balanced_n *
    length(family_indices),
  "\n"
)


# ==============================================================================
# 9. PRECOMPUTE DISTANCE MATRICES
# ==============================================================================

distance_list <- lapply(
  embedding_list,
  cosine_distance_matrix
)


# ==============================================================================
# 10. BALANCED PERMUTATION ANALYSIS
# ==============================================================================

all_results <- list()

result_counter <- 1


for (
  representation in names(distance_list)
) {
  
  cat(
    "\n============================================================\n"
  )
  
  cat(
    "Representation:",
    representation,
    "\n"
  )
  
  
  full_distance <- distance_list[[
    representation
  ]]
  
  
  for (
    iteration in seq_len(
      n_balanced_iterations
    )
  ) {
    
    # --------------------------------------------------------------------------
    # Equal number of genes from every topology family
    # --------------------------------------------------------------------------
    
    selected_indices <- unlist(
      
      lapply(
        
        family_indices,
        
        function(idx) {
          
          sample(
            idx,
            balanced_n,
            replace = FALSE
          )
        }
      ),
      
      use.names = FALSE
    )
    
    
    balanced_labels <- gene_metadata$shape_family[
      selected_indices
    ]
    
    
    balanced_distance <- full_distance[
      selected_indices,
      selected_indices,
      drop = FALSE
    ]
    
    
    # --------------------------------------------------------------------------
    # Observed separation
    # --------------------------------------------------------------------------
    
    observed_delta <- separation_statistic(
      balanced_distance,
      balanced_labels
    )
    
    
    # --------------------------------------------------------------------------
    # Null distribution generated by topology-label permutation
    # --------------------------------------------------------------------------
    
    null_delta <- numeric(
      n_permutations
    )
    
    
    for (
      permutation in seq_len(
        n_permutations
      )
    ) {
      
      permuted_labels <- sample(
        balanced_labels,
        replace = FALSE
      )
      
      
      null_delta[
        permutation
      ] <- separation_statistic(
        balanced_distance,
        permuted_labels
      )
    }
    
    
    # --------------------------------------------------------------------------
    # One-sided permutation test
    #
    # Alternative:
    # within-family distances are smaller than between-family distances,
    # therefore Delta > 0.
    # --------------------------------------------------------------------------
    
    permutation_p <- (
      1 +
        sum(
          null_delta >=
            observed_delta
        )
    ) /
      (
        n_permutations +
          1
      )
    
    
    all_results[[
      result_counter
    ]] <- data.frame(
      
      representation =
        representation,
      
      iteration =
        iteration,
      
      n_per_family =
        balanced_n,
      
      n_genes =
        length(
          selected_indices
        ),
      
      observed_delta =
        observed_delta,
      
      null_mean =
        mean(
          null_delta
        ),
      
      null_sd =
        sd(
          null_delta
        ),
      
      permutation_p =
        permutation_p
      
    )
    
    
    result_counter <-
      result_counter + 1
    
    
    if (
      iteration %% 10 == 0
    ) {
      
      cat(
        "Completed",
        iteration,
        "of",
        n_balanced_iterations,
        "\n"
      )
    }
  }
}


all_results <- bind_rows(
  all_results
)


# ==============================================================================
# 11. SUMMARISE RESULTS
# ==============================================================================

summary_results <- all_results %>%
  
  group_by(
    representation
  ) %>%
  
  summarise(
    
    median_delta =
      median(
        observed_delta
      ),
    
    delta_lower_95 =
      quantile(
        observed_delta,
        0.025
      ),
    
    delta_upper_95 =
      quantile(
        observed_delta,
        0.975
      ),
    
    proportion_delta_positive =
      mean(
        observed_delta > 0
      ),
    
    median_permutation_p =
      median(
        permutation_p
      ),
    
    proportion_p_lt_0_05 =
      mean(
        permutation_p < 0.05
      ),
    
    .groups = "drop"
  )


# ==============================================================================
# 12. SAVE RESULTS
# ==============================================================================

write.csv(
  
  all_results,
  
  file.path(
    output_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_balanced_permutation_iterations.csv"
    )
  ),
  
  row.names = FALSE
)


write.csv(
  
  summary_results,
  
  file.path(
    output_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_balanced_permutation_summary.csv"
    )
  ),
  
  row.names = FALSE
)


# ==============================================================================
# 13. PRINT FINAL RESULTS
# ==============================================================================

cat(
  "\n============================================================\n"
)

cat(
  "BALANCED PERMUTATION TEST COMPLETE\n"
)

cat(
  "============================================================\n"
)


print(
  summary_results
)


cat(
  "\nInterpretation guide:\n"
)

cat(
  "median_delta > 0 = same-family genes are closer in TERRA space\n"
)

cat(
  "median_permutation_p = typical permutation-test evidence\n"
)

cat(
  "proportion_p_lt_0_05 = stability of statistical evidence across balanced draws\n"
)


cat(
  "\nResults saved to:\n",
  output_dir,
  "\n"
)

cat(
  "============================================================\n"
)
summary_results |>
  dplyr::select(
    representation,
    median_delta,
    delta_lower_95,
    delta_upper_95,
    proportion_delta_positive,
    median_permutation_p,
    proportion_p_lt_0_05
  ) |>
  print(width = Inf)
