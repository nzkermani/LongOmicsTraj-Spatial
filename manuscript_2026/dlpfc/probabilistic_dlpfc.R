# Probabilistic OTS on the DLPFC manual-layer windows with LongOmicsTraj >= 0.99.5 (review, Dec 2026).
# Per-donor OTS probabilities from the moderated model and the bootstrap (lot_ots_probabilities), agreement by the
# product formula (lot_probabilistic_agreement) and by joint resampling with relative centring re-estimated in
# every draw (lot_joint_agreement), each split by whether the donors' hard labels agreed.
# Input: dlpfc_out/lot/lot_expression.csv, lot_metadata.csv (12 sections x 3 windows, 1,929 genes).
# Usage: Rscript probabilistic_dlpfc.R OUT_DIR
suppressPackageStartupMessages(library(LongOmicsTraj))
OUT <- commandArgs(TRUE)[1]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
B <- Sys.getenv("BASE", "/home/claude/longomicstraj-spatial/manuscript_2026")
V <- c("upper", "deep", "WM")
E <- as.matrix(read.csv(file.path(B, "dlpfc_out/lot/lot_expression.csv"), row.names = 1, check.names = FALSE))
M <- read.csv(file.path(B, "dlpfc_out/lot/lot_metadata.csv"), stringsAsFactors = FALSE)
rownames(M) <- M$sample_id; E <- E[, M$sample_id]
lot <- lot_create(expression = E, metadata = M, assay = "x", visit_levels = V)
lot <- lot_from_empirical(lot, assay = "x", visits = V, group_col = "group", verbose = FALSE)
lot <- lot_compute_deltas(lot, assay = "x", visits = V, center = "relative")
lot <- lot_compute_thresholds(lot, assay = "x", visits = V, method = "hybrid", k = 0.25, verbose = FALSE)
lot <- lot_map_to_ots(lot, assay = "x", visits = V, verbose = FALSE)
ots <- as.data.frame(lot@ots)
hard <- tapply(ots$topology_label, ots$object_id, function(x) length(unique(x)) == 1)
cat("LongOmicsTraj", as.character(packageVersion("LongOmicsTraj")), "; hard agreement:", round(mean(hard), 4), "\n")
summ <- list(); per <- list()
for (m in c("model", "bootstrap")) {
    t0 <- proc.time()[["elapsed"]]
    l2 <- lot_ots_probabilities(lot, assay = "x", visits = V, method = m, n_draws = 2000, seed = 1)
    a <- as.data.frame(lot_probabilistic_agreement(l2))
    p <- as.data.frame(l2@results$ots_probabilities)
    topp <- tapply(p$probability, paste(p$object_id, p$group), max)
    h <- hard[a$object_id]
    summ[[m]] <- data.frame(estimate = paste0("product_", m), all = mean(a$p_shared), agreeing = mean(a$p_shared[h]),
                            non_identical = mean(a$p_shared[!h]), donor_top_ge_0.8 = mean(topp >= 0.8),
                            seconds = proc.time()[["elapsed"]] - t0)
    per[[m]] <- setNames(a$p_shared, a$object_id)
    write.csv(a, file.path(OUT, sprintf("dlpfc_probabilistic_agreement_%s.csv", m)), row.names = FALSE)
}
t0 <- proc.time()[["elapsed"]]
j <- as.data.frame(lot_joint_agreement(lot, assay = "x", visits = V, n_draws = 2000, seed = 1)@results$joint_agreement)
h <- hard[j$object_id]
summ$joint <- data.frame(estimate = "joint_bootstrap_recentred", all = mean(j$p_shared), agreeing = mean(j$p_shared[h]),
                         non_identical = mean(j$p_shared[!h]), donor_top_ge_0.8 = NA, seconds = proc.time()[["elapsed"]] - t0)
write.csv(j, file.path(OUT, "dlpfc_joint_agreement_package.csv"), row.names = FALSE)
S <- do.call(rbind, summ)
S$r_with_joint <- c(cor(per$model[j$object_id], j$p_shared), cor(per$bootstrap[j$object_id], j$p_shared), 1)
S$q95_absdiff_joint <- c(quantile(abs(per$model[j$object_id] - j$p_shared), 0.95),
                         quantile(abs(per$bootstrap[j$object_id] - j$p_shared), 0.95), 0)
write.csv(S, file.path(OUT, "dlpfc_probabilistic_summary.csv"), row.names = FALSE)
print(S, digits = 3, row.names = FALSE)
cat("model vs bootstrap product correlation:", round(cor(per$model, per$bootstrap[names(per$model)]), 3), "\n")
