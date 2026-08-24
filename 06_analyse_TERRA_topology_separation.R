# ==============================================================================
# 06_analyse_TERRA_topology_separation.R
# ==============================================================================
#
# Purpose
# -------
# Test whether LongOmicsTraj topology families occupy distinct regions of
# TERRA-96M gene-representation space.
#
# Input
# -----
# Google Drive:
#
#   LongOmicsTraj_TERRA/embeddings/
#       sample_151507_TERRA_gene_metadata_valid.csv
#       sample_151507_TERRA_gene_cell_valid.npy
#       sample_151507_TERRA_gene_spatial_valid.npy
#       sample_151507_TERRA_gene_neighborhood_valid.npy
#
# Analysis
# --------
# For each TERRA representation:
#
#   1. calculate pairwise cosine distances;
#   2. compare within-family and between-family distances;
#   3. define a separation statistic:
#
#          S = mean(between-family distance)
#              - mean(within-family distance)
#
#      Positive S indicates greater similarity among genes within the same
#      LongOmicsTraj topology family than between different families.
#
#   4. test S using permutation of topology-family labels;
#   5. repeat the analysis after balancing family sizes by random downsampling.
#
# The topology labels were not used as input to TERRA.
#
# ==============================================================================


# ==============================================================================
# 1. PACKAGES
# ==============================================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "reticulate",
  "purrr",
  "readr"
)


missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]


if (
  length(
    missing_packages
  ) > 0
) {
  
  install.packages(
    missing_packages
  )
}


library(dplyr)
library(tidyr)
library(ggplot2)
library(reticulate)
library(purrr)
library(readr)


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


figure_dir <- file.path(
  project_dir,
  "figures"
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# 3. ANALYSIS SETTINGS
# ==============================================================================

set.seed(
  20260822
)


n_permutations <- 10000


n_balanced_iterations <- 1000


# ==============================================================================
# 4. LOAD METADATA
# ==============================================================================

metadata_file <- file.path(
  embedding_dir,
  paste0(
    "sample_",
    sample_id,
    "_TERRA_gene_metadata_valid.csv"
  )
)


if (
  !file.exists(
    metadata_file
  )
) {
  
  stop(
    "Metadata file not found:\n",
    metadata_file
  )
}


gene_metadata <- readr::read_csv(
  metadata_file,
  show_col_types = FALSE
)


required_columns <- c(
  "gene",
  "ensembl_id",
  "shape_family"
)


if (
  !all(
    required_columns %in%
    colnames(
      gene_metadata
    )
  )
) {
  
  stop(
    "Required metadata columns are missing."
  )
}


cat(
  "\nGenes in common valid set:",
  nrow(
    gene_metadata
  ),
  "\n"
)


print(
  table(
    gene_metadata$shape_family
  )
)


# ==============================================================================
# 5. LOAD NUMPY MATRICES
# ==============================================================================

np <- reticulate::import(
  "numpy"
)


load_npy <- function(
    filename
) {
  
  path <- file.path(
    embedding_dir,
    filename
  )
  
  
  if (
    !file.exists(
      path
    )
  ) {
    
    stop(
      "Embedding file not found:\n",
      path
    )
  }
  
  
  matrix(
    np$load(
      path
    ),
    nrow = nrow(
      gene_metadata
    ),
    byrow = FALSE
  )
}


cell_embedding <- load_npy(
  paste0(
    "sample_",
    sample_id,
    "_TERRA_gene_cell_valid.npy"
  )
)


spatial_embedding <- load_npy(
  paste0(
    "sample_",
    sample_id,
    "_TERRA_gene_spatial_valid.npy"
  )
)


neighborhood_embedding <- load_npy(
  paste0(
    "sample_",
    sample_id,
    "_TERRA_gene_neighborhood_valid.npy"
  )
)


# ==============================================================================
# 6. VALIDATE MATRICES
# ==============================================================================

embedding_list <- list(
  
  Intrinsic =
    cell_embedding,
  
  Spatial =
    spatial_embedding,
  
  Neighborhood =
    neighborhood_embedding
  
)


for (
  name in names(
    embedding_list
  )
) {
  
  x <- embedding_list[[
    name
  ]]
  
  
  if (
    nrow(
      x
    ) !=
    nrow(
      gene_metadata
    )
  ) {
    
    stop(
      name,
      " embedding row number does not match metadata."
    )
  }
  
  
  if (
    any(
      !is.finite(
        x
      )
    )
  ) {
    
    stop(
      name,
      " embedding contains non-finite values."
    )
  }
  
  
  cat(
    name,
    ":",
    nrow(x),
    "genes x",
    ncol(x),
    "dimensions\n"
  )
}


# ==============================================================================
# 7. COSINE DISTANCE
# ==============================================================================

cosine_distance_matrix <- function(
    x
) {
  
  norms <- sqrt(
    rowSums(
      x^2
    )
  )
  
  
  if (
    any(
      norms == 0
    )
  ) {
    
    stop(
      "Zero-length embedding vector detected."
    )
  }
  
  
  x_norm <- x / norms
  
  
  similarity <- tcrossprod(
    x_norm
  )
  
  
  similarity[
    similarity > 1
  ] <- 1
  
  
  similarity[
    similarity < -1
  ] <- -1
  
  
  1 - similarity
}


# ==============================================================================
# 8. CREATE PAIR TABLE
# ==============================================================================

make_pair_table <- function(
    distance_matrix,
    labels
) {
  
  pair_index <- which(
    upper.tri(
      distance_matrix
    ),
    arr.ind = TRUE
  )
  
  
  data.frame(
    
    i =
      pair_index[, 1],
    
    j =
      pair_index[, 2],
    
    distance =
      distance_matrix[
        pair_index
      ],
    
    family_i =
      labels[
        pair_index[, 1]
      ],
    
    family_j =
      labels[
        pair_index[, 2]
      ],
    
    stringsAsFactors = FALSE
    
  ) %>%
    
    mutate(
      
      pair_type =
        ifelse(
          family_i == family_j,
          "Within family",
          "Between families"
        )
    )
}


# ==============================================================================
# 9. SEPARATION STATISTIC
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
    upper &
      same_family
  ]
  
  
  between <- distance_matrix[
    upper &
      !same_family
  ]
  
  
  mean_between <- mean(
    between
  )
  
  
  mean_within <- mean(
    within
  )
  
  
  data.frame(
    
    mean_within =
      mean_within,
    
    mean_between =
      mean_between,
    
    separation =
      mean_between -
      mean_within
    
  )
}


# ==============================================================================
# 10. PERMUTATION TEST
# ==============================================================================

permutation_test <- function(
    distance_matrix,
    labels,
    n_perm = 10000
) {
  
  observed <- separation_statistic(
    distance_matrix,
    labels
  )
  
  
  permuted_statistics <- numeric(
    n_perm
  )
  
  
  for (
    b in seq_len(
      n_perm
    )
  ) {
    
    permuted_labels <- sample(
      labels,
      replace = FALSE
    )
    
    
    permuted_statistics[
      b
    ] <- separation_statistic(
      distance_matrix,
      permuted_labels
    )$separation
  }
  
  
  p_value <- (
    1 +
      sum(
        permuted_statistics >=
          observed$separation
      )
  ) /
    (
      n_perm +
        1
    )
  
  
  list(
    
    observed =
      observed,
    
    permutation_distribution =
      permuted_statistics,
    
    p_value =
      p_value
    
  )
}


# ==============================================================================
# 11. PRIMARY ANALYSIS
# ==============================================================================

primary_results <- list()


pair_tables <- list()


permutation_distributions <- list()


for (
  representation in names(
    embedding_list
  )
) {
  
  cat(
    "\n============================================\n"
  )
  
  cat(
    "Representation:",
    representation,
    "\n"
  )
  
  
  embedding <- embedding_list[[
    representation
  ]]
  
  
  distance_matrix <- cosine_distance_matrix(
    embedding
  )
  
  
  pair_table <- make_pair_table(
    distance_matrix,
    gene_metadata$shape_family
  )
  
  
  test <- permutation_test(
    distance_matrix,
    gene_metadata$shape_family,
    n_perm =
      n_permutations
  )
  
  
  result <- test$observed %>%
    
    mutate(
      
      representation =
        representation,
      
      permutation_p =
        test$p_value,
      
      n_genes =
        nrow(
          gene_metadata
        ),
      
      n_permutations =
        n_permutations
      
    )
  
  
  print(
    result
  )
  
  
  primary_results[[
    representation
  ]] <- result
  
  
  pair_tables[[
    representation
  ]] <- pair_table
  
  
  permutation_distributions[[
    representation
  ]] <- data.frame(
    
    representation =
      representation,
    
    permuted_separation =
      test$permutation_distribution
    
  )
}


primary_results <- bind_rows(
  primary_results
)


pair_results <- bind_rows(
  pair_tables,
  .id = "representation"
)


permutation_results <- bind_rows(
  permutation_distributions
)


# ==============================================================================
# 12. FAMILY-BALANCED SENSITIVITY ANALYSIS
# ==============================================================================

family_sizes <- table(
  gene_metadata$shape_family
)


minimum_family_size <- min(
  family_sizes
)


cat(
  "\nMinimum family size:",
  minimum_family_size,
  "\n"
)


balanced_results <- list()


for (
  representation in names(
    embedding_list
  )
) {
  
  embedding <- embedding_list[[
    representation
  ]]
  
  
  distance_matrix <- cosine_distance_matrix(
    embedding
  )
  
  
  iteration_results <- vector(
    "list",
    n_balanced_iterations
  )
  
  
  for (
    b in seq_len(
      n_balanced_iterations
    )
  ) {
    
    selected_indices <- unlist(
      
      lapply(
        
        split(
          seq_len(
            nrow(
              gene_metadata
            )
          ),
          gene_metadata$shape_family
        ),
        
        function(
    idx
        ) {
          
          sample(
            idx,
            minimum_family_size,
            replace = FALSE
          )
        }
      )
    )
    
    
    selected_labels <- gene_metadata$shape_family[
      selected_indices
    ]
    
    
    selected_distance <- distance_matrix[
      selected_indices,
      selected_indices,
      drop = FALSE
    ]
    
    
    stat <- separation_statistic(
      selected_distance,
      selected_labels
    )
    
    
    iteration_results[[
      b
    ]] <- data.frame(
      
      iteration =
        b,
      
      representation =
        representation,
      
      separation =
        stat$separation,
      
      mean_within =
        stat$mean_within,
      
      mean_between =
        stat$mean_between
      
    )
  }
  
  
  balanced_results[[
    representation
  ]] <- bind_rows(
    iteration_results
  )
}


balanced_results <- bind_rows(
  balanced_results
)


balanced_summary <- balanced_results %>%
  
  group_by(
    representation
  ) %>%
  
  summarise(
    
    median_separation =
      median(
        separation
      ),
    
    lower_95 =
      quantile(
        separation,
        0.025
      ),
    
    upper_95 =
      quantile(
        separation,
        0.975
      ),
    
    proportion_positive =
      mean(
        separation > 0
      ),
    
    .groups = "drop"
    
  )


# ==============================================================================
# 13. SAVE RESULTS
# ==============================================================================

write.csv(
  
  primary_results,
  
  file.path(
    output_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_topology_primary_results.csv"
    )
  ),
  
  row.names = FALSE
)


write.csv(
  
  balanced_results,
  
  file.path(
    output_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_topology_balanced_iterations.csv"
    )
  ),
  
  row.names = FALSE
)


write.csv(
  
  balanced_summary,
  
  file.path(
    output_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_topology_balanced_summary.csv"
    )
  ),
  
  row.names = FALSE
)


write.csv(
  
  permutation_results,
  
  file.path(
    output_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_topology_permutation_distributions.csv"
    )
  ),
  
  row.names = FALSE
)


# ==============================================================================
# 14. FIGURE — WITHIN VS BETWEEN DISTANCE
# ==============================================================================

distance_plot <- pair_results %>%
  
  ggplot(
    aes(
      x = pair_type,
      y = distance
    )
  ) +
  
  geom_boxplot(
    outlier.shape = NA
  ) +
  
  facet_wrap(
    ~ representation,
    scales = "free_y"
  ) +
  
  labs(
    
    x = NULL,
    
    y = "Cosine distance",
    
    title =
      "TERRA representation distance by LongOmicsTraj topology relationship"
    
  ) +
  
  theme_classic(
    base_size = 12
  )


ggsave(
  
  file.path(
    figure_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_within_between_distance.pdf"
    )
  ),
  
  distance_plot,
  
  width = 9,
  
  height = 4.5
)


# ==============================================================================
# 15. FIGURE — PERMUTATION DISTRIBUTION
# ==============================================================================

observed_lines <- primary_results %>%
  
  select(
    representation,
    separation
  )


permutation_plot <- permutation_results %>%
  
  ggplot(
    aes(
      x = permuted_separation
    )
  ) +
  
  geom_histogram(
    bins = 60
  ) +
  
  geom_vline(
    
    data =
      observed_lines,
    
    aes(
      xintercept =
        separation
    ),
    
    linewidth = 0.8
    
  ) +
  
  facet_wrap(
    ~ representation,
    scales = "free"
  ) +
  
  labs(
    
    x =
      "Separation statistic under label permutation",
    
    y =
      "Permutation count",
    
    title =
      "Permutation test of topology-family separation"
    
  ) +
  
  theme_classic(
    base_size = 12
  )


ggsave(
  
  file.path(
    figure_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_topology_permutation.pdf"
    )
  ),
  
  permutation_plot,
  
  width = 9,
  
  height = 4.5
)


# ==============================================================================
# 16. FIGURE — FAMILY-BALANCED SENSITIVITY
# ==============================================================================

balanced_plot <- balanced_results %>%
  
  ggplot(
    aes(
      x = representation,
      y = separation
    )
  ) +
  
  geom_boxplot(
    outlier.shape = NA
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  
  labs(
    
    x = NULL,
    
    y =
      "Balanced topology-family separation",
    
    title =
      "Family-balanced sensitivity analysis"
    
  ) +
  
  theme_classic(
    base_size = 12
  )


ggsave(
  
  file.path(
    figure_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_topology_balanced_sensitivity.pdf"
    )
  ),
  
  balanced_plot,
  
  width = 7,
  
  height = 4.5
)


# ==============================================================================
# 17. FINAL SUMMARY
# ==============================================================================

cat(
  "\n============================================================\n"
)

cat(
  "TERRA TOPOLOGY-SEPARATION ANALYSIS COMPLETE\n"
)

cat(
  "============================================================\n"
)


cat(
  "\nGenes analysed:",
  nrow(
    gene_metadata
  ),
  "\n"
)


cat(
  "\nPrimary results:\n"
)


print(
  primary_results
)


cat(
  "\nFamily-balanced sensitivity:\n"
)


print(
  balanced_summary
)


cat(
  "\nResults saved to:\n",
  output_dir,
  "\n"
)


cat(
  "\nFigures saved to:\n",
  figure_dir,
  "\n"
)


cat(
  "\n============================================================\n"
)

