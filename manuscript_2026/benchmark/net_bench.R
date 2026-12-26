# Differential-network benchmark with known truth (R port of simulation/sim_networks.py).
# Same generative model: 60 genes, 4 modules of 15, donor loadings L + tau*N(0,1), Poisson counts
# (lib ~ logN(log 200, 0.4)), log1p(CP10k); rewiring multiplies module-1 loadings of 7 genes by (1 - 2*delta).
# Methods (all on the same simulated data):
#   net_donor   : our donor-level network test (split-half disattenuated similarity, donor relabelling)
#   edge_donor  : our donor-level edge test (Welch t on per-donor Fisher z, BH)
#   edge_cscore : as edge_donor, but per-donor correlations estimated by CS-CORE from raw counts
#   edge_meta   : random-effects meta-analysis (DerSimonian-Laird) of per-donor Fisher z, group as moderator, BH
#   edge_pooled : pooled-cell Fisher z test (= DGCA ddcorAll), BH
#   dcanr_*     : dcanr methods on pooled cells (if installed)
#   wgcna_pres  : WGCNA module preservation of healthy modules in disease (pooled cells); call if any Zsummary < 2
#   wgcna_signed: as wgcna_pres with signed networks (networkType = "signed")
# Usage: Rscript net_bench.R OUT.csv NREP [methods]
suppressPackageStartupMessages({ library(stats) })
args <- commandArgs(TRUE); OUT <- args[1]; NREP <- as.integer(args[2])
METHODS <- if (length(args) > 2) strsplit(args[3], ",")[[1]] else
  c("net_donor", "edge_donor", "edge_cscore", "edge_meta", "edge_pooled", "dcanr_zscore", "wgcna_pres")
G <- 60; F <- 4; MOD <- 15
N_PERMU_CS <- as.integer(Sys.getenv("N_PERMU_CS", "100"))
set.seed(2026)
L0 <- matrix(0, G, F); for (m in 1:F) L0[((m - 1) * MOD + 1):(m * MOD), m] <- runif(MOD, 0.6, 1.0)
mu <- rnorm(G, 0, 0.7)
rewired <- c(rep(TRUE, 7), rep(FALSE, G - 7))
iu <- which(upper.tri(diag(G)), arr.ind = TRUE); iu <- iu[order(iu[, 1], iu[, 2]), ]
pop_corr <- function(L) { S <- L %*% t(L) + diag(G); R <- cov2cor(S); R[iu] }
true_edges <- function(delta) { LD <- L0; LD[rewired, 1] <- LD[rewired, 1] * (1 - 2 * delta); abs(pop_corr(LD) - pop_corr(L0)) > 0.02 }

sim_unit <- function(L, n) {
  f <- matrix(rnorm(n * F), n); x <- f %*% t(L) + matrix(rnorm(n * G), n)
  lib <- rlnorm(n, log(200), 0.4)
  y <- matrix(rpois(n * G, lib / G * exp(sweep(0.5 * x, 2, mu, "+"))), n)
  s <- rowSums(y); s[s == 0] <- 1
  list(counts = y, logn = log1p(y / s * 1e4))
}
cor_ut <- function(M) { C <- suppressWarnings(cor(M)); C[iu] }
sim <- function(a, b) { k <- is.finite(a) & is.finite(b); cor(a[k], b[k]) }
fz <- function(r) atanh(pmin(pmax(r, -0.999), 0.999))
bh_any <- function(p, truth) {
  q <- p.adjust(ifelse(is.finite(p), p, 1), "BH"); call <- q < 0.05
  c(any = any(call), fp_frac = mean(call[!truth]), recall = if (any(truth)) mean(call[truth]) else NA,
    fdp = if (any(call)) mean(!truth[call]) else 0)
}

one <- function(nH, nD, ncell, tau, delta) {
  LD <- L0; LD[rewired, 1] <- LD[rewired, 1] * (1 - 2 * delta)
  U <- c(lapply(seq_len(nH), function(i) sim_unit(L0 + tau * matrix(rnorm(G * F), G), ncell)),
         lapply(seq_len(nD), function(i) sim_unit(LD + tau * matrix(rnorm(G * F), G), ncell)))
  grp <- c(rep("H", nH), rep("D", nD)); truth <- true_edges(delta); out <- list()
  full <- lapply(U, function(u) cor_ut(u$logn))
  if ("net_donor" %in% METHODS) {
    nu <- ncell %/% 2 * 2
    halves <- lapply(U, function(u) replicate(3, { i <- sample(ncell, nu); list(cor_ut(u$logn[i[1:(nu/2)], ]), cor_ut(u$logn[i[(nu/2 + 1):nu], ])) }, simplify = FALSE))
    rel <- sapply(halves, function(h) mean(sapply(h, function(p) sim(p[[1]], p[[2]]))))
    n <- length(U); S <- matrix(NA, n, n)
    for (a in 1:(n - 1)) for (b in (a + 1):n) {
      v <- mean(sapply(1:3, function(r) mean(c(sim(halves[[a]][[r]][[1]], halves[[b]][[r]][[1]]), sim(halves[[a]][[r]][[1]], halves[[b]][[r]][[2]]),
                                                sim(halves[[a]][[r]][[2]], halves[[b]][[r]][[1]]), sim(halves[[a]][[r]][[2]], halves[[b]][[r]][[2]])))))
      S[a, b] <- S[b, a] <- v / sqrt(max(rel[a], 1e-6) * max(rel[b], 1e-6))
    }
    stat <- function(h) { o <- setdiff(1:n, h); mean(S[t(combn(h, 2))]) - mean(S[as.matrix(expand.grid(h, o))]) }
    obs <- stat(1:nH); cmb <- combn(n, nH); if (ncol(cmb) > 3000) cmb <- cmb[, sample(ncol(cmb), 3000)]
    null <- apply(cmb, 2, stat); out$net_donor_p <- mean(null >= obs - 1e-12)
  }
  if ("edge_donor" %in% METHODS) {
    Z <- do.call(rbind, lapply(full, fz))
    p <- apply(Z, 2, function(z) tryCatch(t.test(z[grp == "D"], z[grp == "H"])$p.value, error = function(e) NA))
    out <- c(out, setNames(as.list(bh_any(p, truth)), paste0("edge_donor_", c("any", "fp", "recall", "fdp"))))
  }
  if ("cscore_diff" %in% METHODS && requireNamespace("CSCORE", quietly = TRUE)) {
    # diff_CSCORE (CS-CORE package) re-implemented on matrices: CS-CORE on pooled cells of each group
    # (seq_depth = cell totals, IRLS conv = "max" as in CSCORE()), difference, and a permutation test
    # that relabels whole donors (n_permu random relabellings), two-sided p = 2 * min(tail).
    est <- function(ids) { Y <- do.call(rbind, lapply(U[ids], `[[`, "counts"))
      CSCORE::CSCORE_IRLS_cpp(Y, rowSums(Y), IRLS_par = list(n_iter = 10, eps = 0.05, verbose = FALSE, conv = "max"))$est[iu] }
    ids <- seq_along(U); g2 <- which(grp == "D")
    est0 <- est; est <- function(ids) { r <- NULL; invisible(utils::capture.output(r <- est0(ids))); r }
    obs <- est(g2) - est(setdiff(ids, g2))
    cmb <- combn(length(ids), length(g2)); np <- min(N_PERMU_CS, ncol(cmb)); pick <- sample(ncol(cmb), np)
    nul <- sapply(pick, function(k) { p2 <- cmb[, k]; est(p2) - est(setdiff(ids, p2)) })
    cen <- nul - obs
    p <- 2 * pmin(rowMeans(cen > 0), rowMeans(cen < 0))
    if (Sys.getenv("CS_PCORRECT") == "1")   # (b + 1) / (n + 1): the observed relabelling counts as one draw
      p <- pmin(1, 2 * pmin((rowSums(cen >= 0) + 1) / (np + 1), (rowSums(cen <= 0) + 1) / (np + 1)))
    out <- c(out, setNames(as.list(bh_any(p, truth)), paste0("cscore_diff_", c("any", "fp", "recall", "fdp"))))
  }
  if ("edge_cscore" %in% METHODS && requireNamespace("CSCORE", quietly = TRUE)) {
    Zc <- do.call(rbind, lapply(U, function(u) { invisible(utils::capture.output(
      r <- CSCORE::CSCORE_IRLS_cpp(u$counts, rowSums(u$counts), IRLS_par = list(n_iter = 10, eps = 0.05, verbose = FALSE, conv = "max"))$est)); fz(r[iu]) }))
    p <- apply(Zc, 2, function(z) tryCatch(t.test(z[grp == "D"], z[grp == "H"])$p.value, error = function(e) NA))
    out <- c(out, setNames(as.list(bh_any(p, truth)), paste0("edge_cscore_", c("any", "fp", "recall", "fdp"))))
  }
  if ("edge_meta" %in% METHODS) {
    Z <- do.call(rbind, lapply(full, fz)); v <- 1 / (ncell - 3); x <- as.numeric(grp == "D")
    p <- apply(Z, 2, function(z) dl_meta_reg(z, rep(v, length(z)), x))
    out <- c(out, setNames(as.list(bh_any(p, truth)), paste0("edge_meta_", c("any", "fp", "recall", "fdp"))))
  }
  if ("edge_meta_kh" %in% METHODS) {
    Z <- do.call(rbind, lapply(full, fz)); v <- 1 / (ncell - 3); x <- as.numeric(grp == "D")
    p <- apply(Z, 2, function(z) dl_meta_reg(z, rep(v, length(z)), x, kh = TRUE))
    out <- c(out, setNames(as.list(bh_any(p, truth)), paste0("edge_meta_kh_", c("any", "fp", "recall", "fdp"))))
  }
  XH <- do.call(rbind, lapply(U[grp == "H"], `[[`, "logn")); XD <- do.call(rbind, lapply(U[grp == "D"], `[[`, "logn"))
  n <- min(nrow(XH), nrow(XD)); XH <- XH[sample(nrow(XH), n), ]; XD <- XD[sample(nrow(XD), n), ]
  if ("edge_pooled" %in% METHODS) {
    zz <- (fz(cor_ut(XD)) - fz(cor_ut(XH))) / sqrt(2 / (n - 3))
    out <- c(out, setNames(as.list(bh_any(2 * pnorm(-abs(zz)), truth)), paste0("edge_pooled_", c("any", "fp", "recall", "fdp"))))
  }
  if ("dcanr_zscore" %in% METHODS && requireNamespace("dcanr", quietly = TRUE)) {
    emat <- t(rbind(XH, XD)); rownames(emat) <- paste0("g", 1:G); cond <- c(rep(1, n), rep(2, n)); names(cond) <- colnames(emat) <- paste0("c", seq_along(cond))
    sc <- dcanr::dcScore(emat, cond, dc.method = "zscore", cor.method = "pearson")
    pv <- dcanr::dcTest(sc, emat, cond)
    p <- pv[iu]
    out <- c(out, setNames(as.list(bh_any(p, truth)), paste0("dcanr_zscore_", c("any", "fp", "recall", "fdp"))))
  }
  if ("wgcna_pres" %in% METHODS && requireNamespace("WGCNA", quietly = TRUE)) {
    colnames(XH) <- colnames(XD) <- paste0("g", 1:G)
    mods <- rep(c(paste0("m", 1:F)), each = MOD)            # reference modules = healthy module structure (known)
    mp <- suppressMessages(suppressWarnings(WGCNA::modulePreservation(
      multiData = list(H = list(data = XH), D = list(data = XD)), multiColor = list(H = mods),
      referenceNetworks = 1, nPermutations = 50, randomSeed = 1, verbose = 0, quickCor = 0)))
    zs <- mp$preservation$Z$ref.H$inColumnsAlsoPresentIn.D[paste0("m", 1:F), "Zsummary.pres"]
    out$wgcna_min_Z <- min(zs); out$wgcna_mod1_Z <- zs[1]
  }
  if ("wgcna_signed" %in% METHODS && requireNamespace("WGCNA", quietly = TRUE)) {
    # as wgcna_pres, but with signed networks, which keep the sign of correlations
    colnames(XH) <- colnames(XD) <- paste0("g", 1:G)
    mods <- rep(c(paste0("m", 1:F)), each = MOD)
    mp <- suppressMessages(suppressWarnings(WGCNA::modulePreservation(
      multiData = list(H = list(data = XH), D = list(data = XD)), multiColor = list(H = mods),
      referenceNetworks = 1, nPermutations = 50, randomSeed = 1, verbose = 0, quickCor = 0,
      networkType = "signed")))
    zs <- mp$preservation$Z$ref.H$inColumnsAlsoPresentIn.D[paste0("m", 1:F), "Zsummary.pres"]
    out$wgcna_signed_min_Z <- min(zs); out$wgcna_signed_mod1_Z <- zs[1]
  }
  out
}
# DerSimonian-Laird random-effects meta-regression with one binary moderator (group); returns p for the moderator
dl_meta_reg <- function(y, v, x, kh = FALSE) {
  X <- cbind(1, x); W <- diag(1 / v)
  b <- solve(t(X) %*% W %*% X, t(X) %*% W %*% y); Q <- sum((y - X %*% b)^2 / v)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  tau2 <- max(0, (Q - (length(y) - 2)) / sum(diag(P)))
  W2 <- diag(1 / (v + tau2)); V <- solve(t(X) %*% W2 %*% X); b2 <- V %*% t(X) %*% W2 %*% y
  if (!kh) return(2 * pnorm(-abs(b2[2] / sqrt(V[2, 2]))))
  k <- length(y); q <- sum((y - X %*% b2)^2 / (v + tau2)) / (k - 2)     # Knapp-Hartung (HKSJ)
  2 * pt(-abs(b2[2] / sqrt(V[2, 2] * q)), df = k - 2)
}

grid <- expand.grid(tau = c(0.1, 0.25), design = c("3v3", "6v8", "10v10"), ncell = c(150, 600),
                    delta = c(0, 0.25, 0.5, 1), stringsAsFactors = FALSE)
if (nzchar(Sys.getenv("GRID_SUBSET"))) grid <- grid[eval(parse(text = Sys.getenv("GRID_SUBSET")), grid), ]
rows <- list()
for (g in seq_len(nrow(grid))) {
  nn <- as.integer(strsplit(sub("v", " ", grid$design[g]), " ")[[1]])
  set.seed(1000 + g)
  for (r in seq_len(NREP)) {
    res <- one(nn[1], nn[2], grid$ncell[g], grid$tau[g], grid$delta[g])
    rows[[length(rows) + 1]] <- data.frame(grid[g, ], rep = r, as.data.frame(res))
    if (Sys.getenv("WRITE_EACH") == "1") write.csv(do.call(rbind, rows), OUT, row.names = FALSE)
  }
  cat(sprintf("%s tau=%.2f %s cells=%d delta=%.2f done\n", format(Sys.time(), "%H:%M"), grid$tau[g], grid$design[g],
              grid$ncell[g], grid$delta[g])); flush.console()
  write.csv(do.call(rbind, rows), OUT, row.names = FALSE)
}
