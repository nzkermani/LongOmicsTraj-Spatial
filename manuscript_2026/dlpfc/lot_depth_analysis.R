# LongOmicsTraj on DLPFC depth windows (spatial "visits").
# Visits = ordered depth windows (upper L1-L3, deep L4-L6, WM) from consensus GASTON;
# subjects = 12 sections; groups = 3 donors. Pseudobulk built by lot_prepare.py.
# Steps follow the package's own workflow (README / clustering vignette):
# empirical VMM -> deltas -> hybrid thresholds -> OTS -> clustering -> purity/coverage.
suppressPackageStartupMessages({
  library(LongOmicsTraj); library(S4Vectors); library(SummarizedExperiment)
  library(MultiAssayExperiment); library(ggplot2)
})
dir <- Sys.getenv("LOT_OUT", "dlpfc_out/lot")
E <- as.matrix(read.csv(file.path(dir, "lot_expression.csv"), row.names = 1, check.names = FALSE))
M <- read.csv(file.path(dir, "lot_metadata.csv"), stringsAsFactors = FALSE)
rownames(M) <- M$sample_id
visits <- c("upper", "deep", "WM")
CEN <- Sys.getenv("LOT_CENTER", "none")   # passed to lot_compute_deltas(center = )
A <- "transcriptomics"

lot <- lot_create(expression = E, metadata = M, assay = A, visit_levels = visits,
                  time_values = c(upper = 1, deep = 2, WM = 3), feature_type = "gene")
lot_f <- lot_from_empirical(object = lot, assay = A, visits = visits, group_col = "group",
                            visit_col = "visit", estimator = "empirical", overwrite = TRUE, verbose = FALSE)
lot_f <- lot_compute_deltas(object = lot_f, assay = A, visits = visits, overwrite = TRUE, center = CEN)
lot_f <- lot_compute_thresholds(object = lot_f, assay = A, method = "hybrid", visits = visits,
                                overwrite = TRUE, verbose = FALSE)
lot_f <- lot_map_to_ots(object = lot_f, assay = A, visits = visits, overwrite = TRUE, verbose = FALSE)
ots <- as.data.frame(lot_f@ots)
cat("OTS columns:", paste(names(ots), collapse = ", "), "\n")
write.csv(ots, file.path(dir, "ots_by_donor.csv"), row.names = FALSE)
print(table(ots$group, ots$topology_label))

# ---- 1. cross-donor reproducibility of depth topology (Fleiss' kappa) -------
W <- reshape(ots[, c("object_id", "group", "topology_label")], idvar = "object_id",
             timevar = "group", direction = "wide")
W <- W[complete.cases(W), ]
lab <- as.matrix(W[, -1])
same3 <- mean(lab[, 1] == lab[, 2] & lab[, 2] == lab[, 3])
cats <- sort(unique(as.vector(lab)))
nij <- t(apply(lab, 1, function(r) table(factor(r, levels = cats))))
n <- ncol(lab); Pi <- (rowSums(nij^2) - n) / (n * (n - 1)); Pbar <- mean(Pi)
pj <- colSums(nij) / (nrow(nij) * n); Pe <- sum(pj^2)
kappa <- (Pbar - Pe) / (1 - Pe)
# permutation null: shuffle window labels within each section, recompute agreement
set.seed(1); B <- as.integer(Sys.getenv("NPERM", "200")); null_same <- numeric(B)
for (b in seq_len(B)) {
  Mb <- M
  for (s in unique(Mb$subject_id)) { i <- which(Mb$subject_id == s); Mb$visit[i] <- sample(Mb$visit[i]) }
  lb <- lot_create(expression = E, metadata = Mb, assay = A, visit_levels = visits,
                   time_values = c(upper = 1, deep = 2, WM = 3), feature_type = "gene")
  lb <- lot_from_empirical(lb, assay = A, visits = visits, group_col = "group", visit_col = "visit",
                           estimator = "empirical", overwrite = TRUE, verbose = FALSE)
  lb <- lot_compute_deltas(lb, assay = A, visits = visits, overwrite = TRUE, center = CEN)
  lb <- lot_compute_thresholds(lb, assay = A, method = "hybrid", visits = visits, overwrite = TRUE, verbose = FALSE)
  lb <- lot_map_to_ots(lb, assay = A, visits = visits, overwrite = TRUE, verbose = FALSE)
  ob <- as.data.frame(lb@ots)
  Wb <- reshape(ob[, c("object_id", "group", "topology_label")], idvar = "object_id",
                timevar = "group", direction = "wide")
  Wb <- Wb[complete.cases(Wb), ]; lbb <- as.matrix(Wb[, -1])
  null_same[b] <- mean(lbb[, 1] == lbb[, 2] & lbb[, 2] == lbb[, 3])
}
p_same <- (sum(null_same >= same3) + 1) / (B + 1)
cat(sprintf("\nSame OTS in all 3 donors: %.3f (null median %.3f, max %.3f; p = %.4f); Fleiss kappa = %.3f\n",
            same3, median(null_same), max(null_same), p_same, kappa))

# ---- 2. positive controls ----------------------------------------------------
ctrl <- intersect(c("MOBP", "MBP", "PLP1", "MOG", "CNP"), W$object_id)
cat("\nMyelin controls (expected to rise into WM):\n"); print(W[W$object_id %in% ctrl, ])

# ---- 3. cross-donor query (spatial analogue of the cross-arm query) ----------
cons <- lapply(setdiff(unique(as.vector(lab)), "flat_flat"), function(t) {
  q <- lot_query(object = lot_f, conditions = setNames(list(t, t, t), c("Donor1", "Donor2", "Donor3")))
  data.frame(topology = t, n_genes_all_donors = length(unique(as.data.frame(q)$object_id)))
})
cons <- do.call(rbind, cons); cons <- cons[order(-cons$n_genes_all_donors), ]
cat("\nGenes sharing the same non-flat depth topology in all three donors:\n"); print(cons)
write.csv(cons, file.path(dir, "consensus_topologies.csv"), row.names = FALSE)

# ---- 4. topology-aware clustering, k = 3..9 ----------------------------------
diag <- list()
for (k in 3:9) {
  lc <- lot_from_clusters(object = lot_f, assay = A, group_col = "group", visit_col = "visit",
                          visits = visits, k = as.integer(k), estimator = "kmeans", scale_features = TRUE,
                          seed = 1L, require_gene_ots = TRUE, overwrite = TRUE, verbose = FALSE)
  pa <- as.data.frame(lc@results$gene_ots)
  pa <- data.frame(gene_id = as.character(pa$object_id), cluster = as.character(pa$cluster_id),
                   group = as.character(pa$group), topology_label = as.character(pa$topology_label))
  pur <- lot_cluster_purity(assignments = pa, purity_threshold = 0.90)
  mcs <- min(as.data.frame(lc@results$cluster_sizes)$n_features)
  ts <- lot_cluster_topology_score(purity = pur, k = k, minimum_cluster_size = mcs)
  diag[[as.character(k)]] <- cbind(k = k, as.data.frame(pur$overall), as.data.frame(ts$overall))
  if (k == 6) lc6 <- lc
}
D <- do.call(rbind, diag); print(D)
write.csv(D, file.path(dir, "cluster_diagnostics.csv"), row.names = FALSE)
saveRDS(list(lot_features = lot_f, lot_k6 = lc6), file.path(dir, "lot_objects.rds"))

# ---- 5. plots (package functions) --------------------------------------------
pdf(file.path(dir, "lot_plots.pdf"), width = 11, height = 7)
try(print(lot_plot_ots_distribution(object = lot_f, type = "proportion")))
try(print(lot_plot_trajectory(object = lot_f, features = ctrl[1:min(2, length(ctrl))], assay = A)))
try(print(lot_plot_cluster_trajectory_arms(object = lc6, top_n = 5L, min_proportion = 0.05,
                                           show_counts = TRUE, show_percent = TRUE, scale_width = TRUE, ncol = 3)))
# lot_plot_topology_deviation() needs lot_from_flexmix_clusters(); not used here
dev.off()
cat("\ndone\n")
