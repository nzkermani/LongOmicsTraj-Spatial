# ==============================================================================
# 07_topology_specific_TERRA_tests.R
# ==============================================================================
#
# Purpose
# -------
# Determine which components of LongOmicsTraj trajectory topology account for
# concordance with TERRA-96M gene representations.
#
# Prespecified topology hypotheses:
#
#   H1. Directional topology
#       R = 0 Increasing versus R = 0 Decreasing
#
#   H2. Single-reversal geometry
#       R = 1 Peak versus R = 1 Valley
#
#   H3. Reversal complexity
#       R = 0 versus R = 1 versus R = 2 versus R >= 3
#
# Each hypothesis is tested separately in:
#
#   - intrinsic TERRA gene representation
#   - spatially contextualised TERRA gene representation
#   - neighbourhood TERRA gene representation
#
# Primary inferential analysis:
#   PERMANOVA on cosine-distance matrices from the original 384-dimensional
#   TERRA embeddings.
#
# UMAP coordinates are NOT used for inference.
#
# Because PERMANOVA can be affected by differences in multivariate dispersion,
# each primary test is accompanied by a permutation test of dispersion.
#
# Multiple testing:
#   3 hypotheses x 3 representations = 9 primary tests.
#   Benjamini-Hochberg correction is applied across these nine tests.
#
# Sensitivity analysis:
#   Each topology comparison is repeated after balancing group sizes by random
#   subsampling. The descriptive separation statistic is:
#
#       Delta = mean(between-group cosine distance)
#               - mean(within-group cosine distance)
#
# Positive Delta means that genes belonging to the same topology group are
# closer in TERRA representation space than genes belonging to different groups.
#
# LongOmicsTraj topology labels were not supplied to TERRA during inference.
#
# ==============================================================================


# ==============================================================================
# 1. PACKAGES
# ==============================================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "readr",
  "ggplot2",
  "reticulate",
  "vegan",
  "purrr"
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
library(readr)
library(ggplot2)
library(reticulate)
library(vegan)
library(purrr)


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
  "topology_specific_tests"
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

set.seed(
  20260822
)

n_permutations <- 9999

n_balanced_iterations <- 1000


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

required_metadata_columns <- c(
  "gene",
  "ensembl_id",
  "shape_family"
)

if (
  !all(
    required_metadata_columns %in%
    colnames(
      gene_metadata
    )
  )
) {
  
  stop(
    "Required columns are missing from gene metadata."
  )
}

cat(
  "\n============================================================\n"
)

cat(
  "TOPOLOGY-SPECIFIC TERRA ANALYSIS\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nGenes:",
  nrow(
    gene_metadata
  ),
  "\n"
)

cat(
  "\nTopology families:\n"
)

print(
  table(
    gene_metadata$shape_family
  )
)


# ==============================================================================
# 4. LOAD NUMPY EMBEDDINGS
# ==============================================================================

reticulate::py_require(
  "numpy"
)

np <- reticulate::import(
  "numpy"
)

load_embedding <- function(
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
  
  x <- np$load(
    path
  )
  
  x <- reticulate::py_to_r(
    x
  )
  
  as.matrix(
    x
  )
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

for (
  representation in names(
    embedding_list
  )
) {
  
  x <- embedding_list[[
    representation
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
      representation,
      " row count does not match gene metadata."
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
      representation,
      " contains non-finite values."
    )
  }
  
  cat(
    representation,
    ": ",
    nrow(x),
    " genes x ",
    ncol(x),
    " dimensions\n",
    sep = ""
  )
}


# ==============================================================================
# 6. COSINE DISTANCE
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
  
  x_normalised <- x / norms
  
  similarity <- tcrossprod(
    x_normalised
  )
  
  similarity[
    similarity > 1
  ] <- 1
  
  similarity[
    similarity < -1
  ] <- -1
  
  distance_matrix <- 1 - similarity
  
  diag(
    distance_matrix
  ) <- 0
  
  distance_matrix
}


# ==============================================================================
# 7. WITHIN/BETWEEN SEPARATION STATISTIC
# ==============================================================================

separation_statistic <- function(
    distance_matrix,
    labels
) {
  
  labels <- as.character(
    labels
  )
  
  same_group <- outer(
    labels,
    labels,
    FUN = "=="
  )
  
  upper <- upper.tri(
    distance_matrix
  )
  
  within <- distance_matrix[
    upper &
      same_group
  ]
  
  between <- distance_matrix[
    upper &
      !same_group
  ]
  
  data.frame(
    
    mean_within =
      mean(
        within
      ),
    
    mean_between =
      mean(
        between
      ),
    
    delta =
      mean(
        between
      ) -
      mean(
        within
      )
  )
}


# ==============================================================================
# 8. DEFINE PRESPECIFIED TOPOLOGY VARIABLES
# ==============================================================================

analysis_metadata <- gene_metadata %>%
  
  mutate(
    
    direction =
      case_when(
        
        shape_family ==
          "R = 0 · Increasing" ~
          "Increasing",
        
        shape_family ==
          "R = 0 · Decreasing" ~
          "Decreasing",
        
        TRUE ~
          NA_character_
      ),
    
    reversal_geometry =
      case_when(
        
        shape_family ==
          "R = 1 · Peak" ~
          "Peak",
        
        shape_family ==
          "R = 1 · Valley" ~
          "Valley",
        
        TRUE ~
          NA_character_
      ),
    
    reversal_complexity =
      case_when(
        
        grepl(
          "^R = 0",
          shape_family
        ) ~
          "R = 0",
        
        grepl(
          "^R = 1",
          shape_family
        ) ~
          "R = 1",
        
        grepl(
          "^R = 2",
          shape_family
        ) ~
          "R = 2",
        
        grepl(
          "^R ≥ 3",
          shape_family
        ) ~
          "R ≥ 3",
        
        TRUE ~
          NA_character_
      )
  )


analysis_metadata$direction <- factor(
  analysis_metadata$direction,
  levels = c(
    "Decreasing",
    "Increasing"
  )
)

analysis_metadata$reversal_geometry <- factor(
  analysis_metadata$reversal_geometry,
  levels = c(
    "Peak",
    "Valley"
  )
)

analysis_metadata$reversal_complexity <- factor(
  analysis_metadata$reversal_complexity,
  levels = c(
    "R = 0",
    "R = 1",
    "R = 2",
    "R ≥ 3"
  )
)


# ==============================================================================
# 9. GROUP COUNTS
# ==============================================================================

cat(
  "\nDirectional topology:\n"
)

print(
  table(
    analysis_metadata$direction,
    useNA = "ifany"
  )
)

cat(
  "\nSingle-reversal geometry:\n"
)

print(
  table(
    analysis_metadata$reversal_geometry,
    useNA = "ifany"
  )
)

cat(
  "\nReversal complexity:\n"
)

print(
  table(
    analysis_metadata$reversal_complexity,
    useNA = "ifany"
  )
)


# ==============================================================================
# 10. PERMANOVA + DISPERSION FUNCTION
# ==============================================================================

run_distance_test <- function(
    embedding,
    groups,
    hypothesis_name,
    representation,
    permutations = 9999
) {
  
  keep <- !is.na(
    groups
  )
  
  x <- embedding[
    keep,
    ,
    drop = FALSE
  ]
  
  group <- droplevels(
    factor(
      groups[
        keep
      ]
    )
  )
  
  if (
    nlevels(
      group
    ) < 2
  ) {
    
    stop(
      "Fewer than two groups for ",
      hypothesis_name
    )
  }
  
  distance_matrix <- cosine_distance_matrix(
    x
  )
  
  distance_object <- stats::as.dist(
    distance_matrix
  )
  
  model_data <- data.frame(
    topology_group =
      group
  )
  
  permanova <- vegan::adonis2(
    
    distance_object ~
      topology_group,
    
    data =
      model_data,
    
    permutations =
      permutations,
    
    by = NULL
  )
  
  # adonis2(by = NULL) returns rows:
  # Model, Residual, Total
  
  if (
    !"Model" %in%
    rownames(
      permanova
    )
  ) {
    
    stop(
      "Could not identify the PERMANOVA Model row."
    )
  }
  
  permanova_row <- permanova[
    "Model",
    ,
    drop = FALSE
  ]
  
  pseudo_F <- as.numeric(
    permanova_row[
      1,
      "F"
    ]
  )
  
  R2 <- as.numeric(
    permanova_row[
      1,
      "R2"
    ]
  )
  
  permanova_p <- as.numeric(
    permanova_row[
      1,
      "Pr(>F)"
    ]
  )
  
  
  # ---------------------------------------------------------------------------
  # Multivariate dispersion
  # ---------------------------------------------------------------------------
  
  dispersion <- vegan::betadisper(
    distance_object,
    group
  )
  
  dispersion_test <- vegan::permutest(
    dispersion,
    permutations =
      permutations
  )
  
  dispersion_p <- as.numeric(
    dispersion_test$tab[
      "Groups",
      "Pr(>F)"
    ]
  )
  
  
  # ---------------------------------------------------------------------------
  # Descriptive within/between separation
  # ---------------------------------------------------------------------------
  
  separation <- separation_statistic(
    distance_matrix,
    group
  )
  
  
  group_counts <- paste(
    
    names(
      table(
        group
      )
    ),
    
    as.integer(
      table(
        group
      )
    ),
    
    sep = "=",
    
    collapse = "; "
  )
  
  
  data.frame(
    
    hypothesis =
      hypothesis_name,
    
    representation =
      representation,
    
    n_genes =
      length(
        group
      ),
    
    n_groups =
      nlevels(
        group
      ),
    
    group_counts =
      group_counts,
    
    pseudo_F =
      pseudo_F,
    
    R2 =
      R2,
    
    permanova_p =
      permanova_p,
    
    dispersion_p =
      dispersion_p,
    
    mean_within =
      separation$mean_within,
    
    mean_between =
      separation$mean_between,
    
    delta =
      separation$delta,
    
    stringsAsFactors = FALSE
  )
}


# ==============================================================================
# 11. PRIMARY TOPOLOGY-SPECIFIC TESTS
# ==============================================================================

hypothesis_definitions <- list(
  
  Direction =
    analysis_metadata$direction,
  
  Peak_vs_Valley =
    analysis_metadata$reversal_geometry,
  
  Reversal_complexity =
    analysis_metadata$reversal_complexity
)

primary_results <- list()

counter <- 1


for (
  representation in names(
    embedding_list
  )
) {
  
  for (
    hypothesis_name in names(
      hypothesis_definitions
    )
  ) {
    
    cat(
      "\n============================================================\n"
    )
    
    cat(
      hypothesis_name,
      "|",
      representation,
      "\n"
    )
    
    result <- run_distance_test(
      
      embedding =
        embedding_list[[
          representation
        ]],
      
      groups =
        hypothesis_definitions[[
          hypothesis_name
        ]],
      
      hypothesis_name =
        hypothesis_name,
      
      representation =
        representation,
      
      permutations =
        n_permutations
    )
    
    print(
      result
    )
    
    primary_results[[
      counter
    ]] <- result
    
    counter <-
      counter + 1
  }
}


primary_results <- dplyr::bind_rows(
  primary_results
)


# ==============================================================================
# 12. MULTIPLE-TESTING CORRECTION
# ==============================================================================

primary_results <- primary_results %>%
  
  mutate(
    
    permanova_q =
      p.adjust(
        permanova_p,
        method = "BH"
      ),
    
    dispersion_q =
      p.adjust(
        dispersion_p,
        method = "BH"
      )
  )


# ==============================================================================
# 13. BALANCED SUBSAMPLING FUNCTION
# ==============================================================================

balanced_sensitivity <- function(
    embedding,
    groups,
    hypothesis_name,
    representation,
    n_iterations = 1000
) {
  
  keep <- !is.na(
    groups
  )
  
  x <- embedding[
    keep,
    ,
    drop = FALSE
  ]
  
  group <- droplevels(
    factor(
      groups[
        keep
      ]
    )
  )
  
  distance_matrix <- cosine_distance_matrix(
    x
  )
  
  group_indices <- split(
    seq_len(
      nrow(
        x
      )
    ),
    group
  )
  
  minimum_group_size <- min(
    vapply(
      group_indices,
      length,
      integer(1)
    )
  )
  
  iteration_results <- vector(
    "list",
    n_iterations
  )
  
  for (
    iteration in seq_len(
      n_iterations
    )
  ) {
    
    selected <- unlist(
      
      lapply(
        
        group_indices,
        
        function(
    idx
        ) {
          
          sample(
            idx,
            minimum_group_size,
            replace = FALSE
          )
        }
      ),
    
    use.names = FALSE
    )
    
    selected_distance <- distance_matrix[
      selected,
      selected,
      drop = FALSE
    ]
    
    selected_groups <- group[
      selected
    ]
    
    stat <- separation_statistic(
      selected_distance,
      selected_groups
    )
    
    iteration_results[[
      iteration
    ]] <- data.frame(
      
      hypothesis =
        hypothesis_name,
      
      representation =
        representation,
      
      iteration =
        iteration,
      
      n_per_group =
        minimum_group_size,
      
      n_genes =
        length(
          selected
        ),
      
      mean_within =
        stat$mean_within,
      
      mean_between =
        stat$mean_between,
      
      delta =
        stat$delta
    )
  }
  
  dplyr::bind_rows(
    iteration_results
  )
}


# ==============================================================================
# 14. RUN BALANCED SENSITIVITY
# ==============================================================================

balanced_results <- list()

counter <- 1


for (
  representation in names(
    embedding_list
  )
) {
  
  for (
    hypothesis_name in names(
      hypothesis_definitions
    )
  ) {
    
    cat(
      "\nBalanced sensitivity:",
      hypothesis_name,
      "|",
      representation,
      "\n"
    )
    
    result <- balanced_sensitivity(
      
      embedding =
        embedding_list[[
          representation
        ]],
      
      groups =
        hypothesis_definitions[[
          hypothesis_name
        ]],
      
      hypothesis_name =
        hypothesis_name,
      
      representation =
        representation,
      
      n_iterations =
        n_balanced_iterations
    )
    
    balanced_results[[
      counter
    ]] <- result
    
    counter <-
      counter + 1
  }
}


balanced_results <- dplyr::bind_rows(
  balanced_results
)


balanced_summary <- balanced_results %>%
  
  group_by(
    hypothesis,
    representation
  ) %>%
  
  summarise(
    
    n_per_group =
      first(
        n_per_group
      ),
    
    median_delta =
      median(
        delta
      ),
    
    delta_lower_95 =
      quantile(
        delta,
        0.025
      ),
    
    delta_upper_95 =
      quantile(
        delta,
        0.975
      ),
    
    proportion_delta_positive =
      mean(
        delta > 0
      ),
    
    .groups = "drop"
  )


# ==============================================================================
# 15. SECONDARY PAIRWISE REVERSAL-COMPLEXITY TESTS
# ==============================================================================

complexity_levels <- levels(
  analysis_metadata$reversal_complexity
)

complexity_pairs <- combn(
  complexity_levels,
  2,
  simplify = FALSE
)

pairwise_results <- list()

counter <- 1


for (
  representation in names(
    embedding_list
  )
) {
  
  embedding <- embedding_list[[
    representation
  ]]
  
  for (
    pair in complexity_pairs
  ) {
    
    keep <- (
      !is.na(
        analysis_metadata$reversal_complexity
      ) &
        analysis_metadata$reversal_complexity %in%
        pair
    )
    
    pair_groups <- droplevels(
      analysis_metadata$reversal_complexity[
        keep
      ]
    )
    
    result <- run_distance_test(
      
      embedding =
        embedding[
          keep,
          ,
          drop = FALSE
        ],
      
      groups =
        pair_groups,
      
      hypothesis_name =
        paste(
          pair,
          collapse = " vs "
        ),
      
      representation =
        representation,
      
      permutations =
        n_permutations
    )
    
    result$analysis_type <-
      "Secondary pairwise reversal-complexity contrast"
    
    pairwise_results[[
      counter
    ]] <- result
    
    counter <-
      counter + 1
  }
}


pairwise_results <- dplyr::bind_rows(
  pairwise_results
)


pairwise_results <- pairwise_results %>%
  
  mutate(
    
    permanova_q =
      p.adjust(
        permanova_p,
        method = "BH"
      ),
    
    dispersion_q =
      p.adjust(
        dispersion_p,
        method = "BH"
      )
  )


# ==============================================================================
# 16. SAVE RESULTS
# ==============================================================================

write.csv(
  
  primary_results,
  
  file.path(
    output_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_topology_specific_primary_tests.csv"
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
      "_TERRA_topology_specific_balanced_iterations.csv"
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
      "_TERRA_topology_specific_balanced_summary.csv"
    )
  ),
  
  row.names = FALSE
)


write.csv(
  
  pairwise_results,
  
  file.path(
    output_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_reversal_complexity_pairwise_tests.csv"
    )
  ),
  
  row.names = FALSE
)


# ==============================================================================
# 17. PREPARE PLOT DATA
# ==============================================================================

primary_plot_data <- primary_results %>%
  
  mutate(
    
    hypothesis_display =
      recode(
        
        hypothesis,
        
        "Direction" =
          "Increasing vs Decreasing",
        
        "Peak_vs_Valley" =
          "Peak vs Valley",
        
        "Reversal_complexity" =
          "Reversal complexity"
      ),
    
    representation =
      factor(
        
        representation,
        
        levels = c(
          "Intrinsic",
          "Spatial",
          "Neighborhood"
        )
      )
  )


balanced_plot_data <- balanced_summary %>%
  
  mutate(
    
    hypothesis_display =
      recode(
        
        hypothesis,
        
        "Direction" =
          "Increasing vs Decreasing",
        
        "Peak_vs_Valley" =
          "Peak vs Valley",
        
        "Reversal_complexity" =
          "Reversal complexity"
      ),
    
    representation =
      factor(
        
        representation,
        
        levels = c(
          "Intrinsic",
          "Spatial",
          "Neighborhood"
        )
      )
  )


# ==============================================================================
# 18. FIGURE — PERMANOVA EFFECT SIZE
# ==============================================================================

effect_plot <- ggplot(
  
  primary_plot_data,
  
  aes(
    x = hypothesis_display,
    y = R2,
    group = representation,
    shape = representation
  )
  
) +
  
  geom_point(
    position = position_dodge(
      width = 0.45
    ),
    size = 3
  ) +
  
  labs(
    
    x = NULL,
    
    y = expression(
      "PERMANOVA " * R^2
    ),
    
    title =
      "Topology-specific concordance with TERRA representations"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 20,
        hjust = 1
      )
  )


ggsave(
  
  file.path(
    figure_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_topology_specific_PERMANOVA_R2.pdf"
    )
  ),
  
  effect_plot,
  
  width = 8,
  
  height = 5
)


# ==============================================================================
# 19. FIGURE — BALANCED DELTA
# ==============================================================================

balanced_effect_plot <- ggplot(
  
  balanced_plot_data,
  
  aes(
    x = hypothesis_display,
    y = median_delta,
    group = representation,
    shape = representation
  )
  
) +
  
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  
  geom_errorbar(
    
    aes(
      ymin =
        delta_lower_95,
      
      ymax =
        delta_upper_95
    ),
    
    position =
      position_dodge(
        width = 0.45
      ),
    
    width = 0.15
  ) +
  
  geom_point(
    
    position =
      position_dodge(
        width = 0.45
      ),
    
    size = 3
  ) +
  
  labs(
    
    x = NULL,
    
    y =
      expression(
        Delta ==
          bar(d)[between] -
          bar(d)[within]
      ),
    
    title =
      "Balanced topology-specific separation"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    
    axis.text.x =
      element_text(
        angle = 20,
        hjust = 1
      )
  )


ggsave(
  
  file.path(
    figure_dir,
    paste0(
      "sample_",
      sample_id,
      "_TERRA_topology_specific_balanced_delta.pdf"
    )
  ),
  
  balanced_effect_plot,
  
  width = 8,
  
  height = 5
)


# ==============================================================================
# 20. FINAL SUMMARY
# ==============================================================================

cat(
  "\n============================================================\n"
)

cat(
  "TOPOLOGY-SPECIFIC TERRA TESTS COMPLETE\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nPRIMARY TESTS\n\n"
)



print(
  primary_results %>%
    dplyr::select(
      hypothesis,
      representation,
      n_genes,
      group_counts,
      pseudo_F,
      R2,
      permanova_p,
      permanova_q,
      dispersion_p,
      dispersion_q,
      mean_within,
      mean_between,
      delta
    )
)

cat(
  "\nBALANCED SENSITIVITY\n\n"
)


print(
  balanced_summary,
  width = Inf
)


cat(
  "\nSECONDARY REVERSAL-COMPLEXITY PAIRWISE TESTS\n\n"
)


print(
  
  pairwise_results %>%
    
    select(
      
      hypothesis,
      representation,
      n_genes,
      group_counts,
      R2,
      permanova_p,
      permanova_q,
      dispersion_p,
      dispersion_q,
      delta
    )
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

