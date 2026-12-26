# Calibration of probabilistic OTS (LongOmicsTraj::lot_ots_probabilities), model versus bootstrap.
# Truth: G genes, 3 visits, 3 groups x n subjects. A fraction PI of genes change with a random non-flat
# topology (step B); subjects add independent noise SD per visit plus a subject offset. Standard workflow
# (lot_from_empirical, lot_compute_deltas without centring, hybrid thresholds k = 0.25). The true OTS of a
# gene and group is the label of its noiseless change under the workflow's (estimated) threshold.
# Metrics per method over all gene x group cells: Brier score (sum over the 9 OTS), log loss (probabilities
# floored at 1e-3), accuracy of the most likely OTS, mean probability of the most likely OTS, and expected
# calibration error (10 bins of that probability). The hard label (probability 1 on the workflow's OTS)
# is scored the same way as a reference.
# Usage: Rscript sim_ots_probabilities.R OUT.csv NREP
suppressPackageStartupMessages(library(LongOmicsTraj))
args <- commandArgs(TRUE); OUT <- args[1]; NREP <- as.integer(args[2])
G <- 600; B <- 0.5; PI <- 0.4; visits <- c("v1", "v2", "v3"); groups <- c("A", "B", "C")
STATES <- as.vector(outer(c("up", "flat", "down"), c("up", "flat", "down"), paste, sep = "_"))

simulate <- function(n, sd) {
    truth <- matrix(0L, G, 2)
    ch <- which(runif(G) < PI)
    for (g in ch) repeat {
        t <- ifelse(runif(2) < 0.7, sample(c(-1L, 1L), 2, TRUE), 0L)
        if (any(t != 0)) { truth[g, ] <- t; break }
    }
    base <- rnorm(G, 2, 1)
    prof <- cbind(base, base + B * truth[, 1], base + B * truth[, 1] + B * truth[, 2])
    meta <- expand.grid(subject = seq_len(n), visit = visits, group = groups, stringsAsFactors = FALSE)
    meta$subject_id <- paste(meta$group, meta$subject, sep = "_")
    meta$sample_id <- paste(meta$subject_id, meta$visit, sep = "_")
    soff <- setNames(rnorm(length(unique(meta$subject_id)), 0, sd / 2), unique(meta$subject_id))
    vi <- match(meta$visit, visits)
    expr <- prof[, vi] + matrix(rnorm(G * nrow(meta), 0, sd), G) +
        matrix(soff[meta$subject_id], G, nrow(meta), byrow = TRUE)
    dimnames(expr) <- list(paste0("g", seq_len(G)), meta$sample_id)
    list(expr = expr, meta = meta, true_delta = B * truth)
}

score <- function(P, truth_lab) {
    onehot <- outer(truth_lab, STATES, "==") * 1
    top <- apply(P, 1, which.max); conf <- P[cbind(seq_len(nrow(P)), top)]
    hit <- STATES[top] == truth_lab
    bins <- cut(conf, seq(0, 1, 0.1), include.lowest = TRUE)
    ece <- sum(tapply(seq_along(conf), bins, function(i) length(i) * abs(mean(hit[i]) - mean(conf[i]))),
               na.rm = TRUE) / length(conf)
    c(brier = mean(rowSums((P - onehot)^2)),
      log_loss = mean(-log(pmax(P[cbind(seq_len(nrow(P)), match(truth_lab, STATES))], 1e-3))),
      accuracy = mean(hit), mean_conf = mean(conf), ece = ece)
}

one <- function(n, sd) {
    s <- simulate(n, sd)
    lot <- lot_create(expression = s$expr, metadata = s$meta, assay = "x", visit_levels = visits)
    lot <- lot_from_empirical(lot, assay = "x", visits = visits, group_col = "group", verbose = FALSE)
    lot <- lot_compute_deltas(lot, assay = "x", visits = visits)
    lot <- lot_compute_thresholds(lot, assay = "x", visits = visits, method = "hybrid", k = 0.25, verbose = FALSE)
    lot <- lot_map_to_ots(lot, assay = "x", visits = visits, verbose = FALSE)
    thr <- as.data.frame(lot@thresholds); dg <- setNames(thr$delta_g, thr$object_id)[rownames(s$expr)]
    st <- ifelse(s$true_delta > dg, "up", ifelse(s$true_delta < -dg, "down", "flat"))
    truth <- setNames(paste(st[, 1], st[, 2], sep = "_"), rownames(s$expr))
    cells <- expand.grid(object_id = rownames(s$expr), group = groups, stringsAsFactors = FALSE)
    tl <- truth[cells$object_id]
    ots <- as.data.frame(lot@ots); hard <- ots$topology_label[match(paste(cells$object_id, cells$group), paste(ots$object_id, ots$group))]
    res <- list(hard = score(outer(hard, STATES, "==") * 1, tl))
    for (m in c("model", "bootstrap")) {
        t0 <- proc.time()[["elapsed"]]
        l2 <- lot_ots_probabilities(lot, assay = "x", visits = visits, method = m, n_draws = 1000,
                                    seed = sample.int(1e6, 1))
        el <- proc.time()[["elapsed"]] - t0
        p <- as.data.frame(l2@results$ots_probabilities)
        P <- matrix(0, nrow(cells), 9, dimnames = list(NULL, STATES))
        P[cbind(match(paste(p$object_id, p$group), paste(cells$object_id, cells$group)), match(p$topology_label, STATES))] <- p$probability
        res[[m]] <- c(score(P, tl), seconds = el)
    }
    res
}

rows <- list(); set.seed(2027)
for (n in c(3L, 4L, 8L)) for (sd in c(0.15, 0.3)) for (r in seq_len(NREP)) {
    res <- one(n, sd)
    for (m in names(res)) rows[[length(rows) + 1]] <- data.frame(subjects = n, noise_sd = sd, rep = r, method = m, t(res[[m]]))
    write.csv(do.call(rbind, lapply(rows, function(x) { x[setdiff(c("brier", "log_loss", "accuracy", "mean_conf", "ece", "seconds"), names(x))] <- NA; x })), OUT, row.names = FALSE)
    cat(sprintf("n=%d sd=%.2f rep=%d done\n", n, sd, r)); flush.console()
}
