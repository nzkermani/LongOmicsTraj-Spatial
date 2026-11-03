# Threshold sensitivity of cross-donor depth-topology reproducibility (DLPFC).
# Uncentred pseudobulk input + lot_compute_deltas(center = "median").
# For each threshold setting: fraction of genes with the same OTS in all 3 donors,
# Fleiss kappa, flat_flat fraction, and a permutation null (window order shuffled
# within sections; NPERM permutations; same setting).
suppressPackageStartupMessages(library(LongOmicsTraj))
dir <- "dlpfc_out/lot"
E <- as.matrix(read.csv(file.path(dir, "lot_expression.csv"), row.names = 1, check.names = FALSE))
M <- read.csv(file.path(dir, "lot_metadata.csv"), stringsAsFactors = FALSE); rownames(M) <- M$sample_id
visits <- c("upper", "deep", "WM"); A <- "transcriptomics"
NPERM <- as.integer(Sys.getenv("NPERM", "50"))

settings <- list(
  list(method = "fixed"),
  list(method = "global_mad", k = 0.25), list(method = "global_mad", k = 0.5), list(method = "global_mad", k = 1),
  list(method = "gene_mad", k = 0.25), list(method = "gene_mad", k = 0.5), list(method = "gene_mad", k = 1),
  list(method = "hybrid", k = 0.25), list(method = "hybrid", k = 0.5), list(method = "hybrid", k = 1),
  list(method = "quantile", prob = 0.5), list(method = "quantile", prob = 0.75), list(method = "quantile", prob = 0.9)
)

run_ots <- function(meta, st) {
  l <- lot_create(expression = E, metadata = meta, assay = A, visit_levels = visits,
                  time_values = c(upper = 1, deep = 2, WM = 3), feature_type = "gene")
  l <- lot_from_empirical(l, assay = A, visits = visits, group_col = "group", visit_col = "visit",
                          estimator = "empirical", overwrite = TRUE, verbose = FALSE)
  l <- lot_compute_deltas(l, assay = A, visits = visits, overwrite = TRUE, center = "median")
  args <- c(list(object = l, assay = A, visits = visits, overwrite = TRUE, verbose = FALSE), st)
  l <- do.call(lot_compute_thresholds, args)
  l <- lot_map_to_ots(l, assay = A, visits = visits, overwrite = TRUE, verbose = FALSE)
  o <- as.data.frame(l@ots)
  W <- reshape(o[, c("object_id", "group", "topology_label")], idvar = "object_id",
               timevar = "group", direction = "wide")
  W <- W[complete.cases(W), ]
  m <- as.matrix(W[, -1]); rownames(m) <- W$object_id
  m
}
agree <- function(lab) mean(lab[, 1] == lab[, 2] & lab[, 2] == lab[, 3])
fleiss <- function(lab) {
  cats <- sort(unique(as.vector(lab)))
  nij <- t(apply(lab, 1, function(r) table(factor(r, levels = cats)))); n <- ncol(lab)
  Pbar <- mean((rowSums(nij^2) - n) / (n * (n - 1))); pj <- colSums(nij) / (nrow(nij) * n)
  (Pbar - sum(pj^2)) / (1 - sum(pj^2))
}

out <- list()
for (st in settings) {
  lab <- run_ots(M, st)
  set.seed(1); nul <- numeric(NPERM)
  for (b in seq_len(NPERM)) {
    Mb <- M
    for (s in unique(Mb$subject_id)) { i <- which(Mb$subject_id == s); Mb$visit[i] <- sample(Mb$visit[i]) }
    nul[b] <- agree(run_ots(Mb, st))
  }
  a <- agree(lab)
  row <- data.frame(method = st$method, k = if (is.null(st$k)) NA else st$k,
                    prob = if (is.null(st$prob)) NA else st$prob,
                    same_all3 = round(a, 3), fleiss_kappa = round(fleiss(lab), 3),
                    flat_flat = round(mean(lab == "flat_flat"), 3),
                    null_median = round(median(nul), 3), null_max = round(max(nul), 3),
                    p = round((sum(nul >= a) + 1) / (NPERM + 1), 4),
                    myelin_up_up = {
                      g <- intersect(c("MBP", "MOBP", "PLP1", "CNP"), rownames(lab))
                      sprintf("%d/%d", sum(lab[g, ] == "up_up"), length(lab[g, ]))
                    })
  print(row); flush.console()
  out[[length(out) + 1]] <- row
}
R <- do.call(rbind, out)
write.csv(R, file.path(dir, "threshold_sensitivity.csv"), row.names = FALSE)
print(R)
