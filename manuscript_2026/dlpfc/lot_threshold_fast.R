# Fast re-implementation of the LongOmicsTraj path used in lot_threshold_sensitivity.R
# (empirical group-by-visit means -> consecutive deltas -> median centring per group x visit
#  -> lot_compute_thresholds rules -> up/down/flat states), validated against the package
# on the observed data, then used for many permutations per setting.
# Output: lot/threshold_sensitivity_1000.csv (with null mean/sd, z, excess agreement, 95% CI of p).
suppressPackageStartupMessages(library(matrixStats))
dir <- Sys.getenv("LOT_DIR", "dlpfc_out/lot")
E <- as.matrix(read.csv(file.path(dir, "lot_expression.csv"), row.names = 1, check.names = FALSE))
M <- read.csv(file.path(dir, "lot_metadata.csv"), stringsAsFactors = FALSE)
E <- E[, M$sample_id]
visits <- c("upper", "deep", "WM"); groups <- sort(unique(M$group))
NPERM <- as.integer(Sys.getenv("NPERM", "1000"))

CENTER <- Sys.getenv("CENTER", "median")   # "median" (package option), "relative" or "none"
SETTINGS <- Sys.getenv("SETTINGS", "all")  # "all" or "hybrid" (hybrid k = 0.25 only)
deltas_of <- function(meta) {
  # returns list per group of G x 2 delta matrices
  D <- lapply(setNames(groups, groups), function(g) {
    mu <- sapply(visits, function(v) rowMeans2(E, cols = which(meta$group == g & meta$visit == v)))
    rownames(mu) <- rownames(E)
    if (CENTER == "median") mu <- sweep(mu, 2, colMedians(mu))   # centre each group x visit
    mu[, 2:3, drop = FALSE] - mu[, 1:2, drop = FALSE]
  })
  if (CENTER == "relative") {
    # remove only each group's offset relative to the across-group median offset, so shifts
    # shared by all groups (likely biology) are kept and group-specific shifts are removed
    off <- t(sapply(D, colMedians)); ref <- colMedians(off)
    D <- lapply(names(D), function(g) sweep(D[[g]], 2, off[g, ] - ref)); names(D) <- groups
  }
  D
}
states <- function(D, st) {
  diff_mat <- do.call(cbind, D); a <- abs(diff_mat)
  k <- if (is.null(st$k)) 0.25 else st$k; prob <- if (is.null(st$prob)) 0.75 else st$prob
  tau <- rowMads(diff_mat, constant = 1.4826); q <- rowQuantiles(a, probs = prob)
  dmin <- median(a)
  tb <- median(tau[is.finite(tau) & tau > 0]); qb <- median(q[is.finite(q) & q > 0])
  ta <- pmax(tau, tb); qa <- pmax(q, qb)
  dg <- switch(st$method, fixed = rep(dmin, nrow(a)), global_mad = rep(max(dmin, k * tb), nrow(a)),
               gene_mad = k * ta, hybrid = pmax(dmin, k * ta), quantile = pmax(dmin, qa))
  sapply(D, function(d) {
    s <- ifelse(d > dg, "up", ifelse(d < -dg, "down", "flat"))
    paste(s[, 1], s[, 2], sep = "_")
  })
}
agree <- function(lab) mean(lab[, 1] == lab[, 2] & lab[, 2] == lab[, 3])
fleiss <- function(lab) {
  cats <- sort(unique(as.vector(lab)))
  nij <- t(apply(lab, 1, function(r) table(factor(r, levels = cats)))); n <- ncol(lab)
  Pbar <- mean((rowSums(nij^2) - n) / (n * (n - 1))); pj <- colSums(nij) / (nrow(nij) * n)
  (Pbar - sum(pj^2)) / (1 - sum(pj^2))
}
settings <- list(
  list(method = "fixed"),
  list(method = "global_mad", k = 0.25), list(method = "global_mad", k = 0.5), list(method = "global_mad", k = 1),
  list(method = "gene_mad", k = 0.25), list(method = "gene_mad", k = 0.5), list(method = "gene_mad", k = 1),
  list(method = "hybrid", k = 0.25), list(method = "hybrid", k = 0.5), list(method = "hybrid", k = 1),
  list(method = "quantile", prob = 0.5), list(method = "quantile", prob = 0.75), list(method = "quantile", prob = 0.9))

if (SETTINGS == "hybrid") settings <- list(list(method = "hybrid", k = 0.25))
D0 <- deltas_of(M)
set.seed(1)
perms <- lapply(seq_len(NPERM), function(b) {
  Mb <- M
  for (s in unique(Mb$subject_id)) { i <- which(Mb$subject_id == s); Mb$visit[i] <- sample(Mb$visit[i]) }
  deltas_of(Mb)
})
out <- list()
for (st in settings) {
  lab <- states(D0, st); rownames(lab) <- rownames(E)
  a <- agree(lab)
  nul <- vapply(perms, function(Db) agree(states(Db, st)), numeric(1))
  ex <- sum(nul >= a)
  ci <- binom.test(ex + 1, NPERM + 1)$conf.int
  g <- intersect(c("MBP", "MOBP", "PLP1", "CNP"), rownames(lab))
  out[[length(out) + 1]] <- data.frame(
    method = st$method, k = if (is.null(st$k)) NA else st$k, prob = if (is.null(st$prob)) NA else st$prob,
    same_all3 = round(a, 3), fleiss_kappa = round(fleiss(lab), 3), flat_flat = round(mean(lab == "flat_flat"), 3),
    null_mean = round(mean(nul), 3), null_sd = round(sd(nul), 4), null_max = round(max(nul), 3),
    excess = round(a - mean(nul), 3), z = round((a - mean(nul)) / sd(nul), 1),
    p = signif((ex + 1) / (NPERM + 1), 3), p_ci_hi = signif(ci[2], 3),
    myelin_up_up = sprintf("%d/%d", sum(lab[g, ] == "up_up"), length(lab[g, ])))
  print(out[[length(out)]]); flush.console()
}
R <- do.call(rbind, out)
tag <- if (CENTER == "median" && SETTINGS == "all") "" else paste0("_", CENTER, "_", SETTINGS)
write.csv(R, file.path(dir, sprintf("threshold_sensitivity_%d%s.csv", NPERM, tag)), row.names = FALSE)
if (SETTINGS == "hybrid") {
  lab <- states(D0, settings[[1]]); rownames(lab) <- rownames(E)
  shared <- lab[lab[, 1] == lab[, 2] & lab[, 2] == lab[, 3], 1]
  print(sort(table(shared), decreasing = TRUE))
  write.csv(data.frame(gene = rownames(lab), lab), file.path(dir, sprintf("ots_%s_hybrid.csv", CENTER)), row.names = FALSE)
}
