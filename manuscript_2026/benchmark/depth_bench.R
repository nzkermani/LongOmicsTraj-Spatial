# Depth-pattern benchmark with known truth: genes whose depth pattern differs between conditions.
# Generator = the spatial vignette's tissue simulation (spot-level Poisson counts on curved layers),
# 3 healthy + 3 disease donors x 2 sections; N_DIS planted genes flat in health, rising into WM in disease;
# a share of genes falls into WM in every donor (shared biology); optional donor-specific offset in H2
# (burst of 10 high-count "MT" genes in its upper window).
# Methods:
#   lot_relative / lot_median / lot_none : LongOmicsTraj labels per donor (hybrid k = 0.25); call a gene if its
#       topology is identical in all healthy donors, identical in all disease donors, and differs between them.
#   limma_inter : limma on depth-window pseudobulk, ~ condition x window, section blocked (duplicateCorrelation),
#       F-test of both interaction contrasts, BH 5%.
#   despace     : DESpace (if installed), see below.
# Usage: Rscript depth_bench.R OUT.csv NREP
suppressPackageStartupMessages({ library(LongOmicsTraj); library(limma) })
args <- commandArgs(TRUE); OUT <- args[1]; NREP <- as.integer(args[2])
visits <- c("upper", "deep", "WM")

simulate <- function(n_dis = 20, offset = TRUE, G = 150, step = 0.6, spots_side = 20) {
  donors <- c("H1", "H2", "H3", "D1", "D2", "D3")
  genes <- c(paste0("gene", 1:(G - 10)), paste0("MT-", 1:10))
  up1 <- sample(c(-1, 0, 1), G, TRUE, c(0.15, 0.7, 0.15))
  up2 <- ifelse(runif(G) < 0.5, -1, sample(c(0, 1), G, TRUE, c(0.8, 0.2)))
  up1[(G - 9):G] <- 0; up2[(G - 9):G] <- 0
  dis <- if (n_dis > 0) which(up1 == 0 & up2 == 0)[seq_len(n_dis)] else integer(0)
  base <- rnorm(G, 0, 0.8); base[(G - 9):G] <- 1
  counts <- list(); spots <- list()
  for (d in donors) for (s in 1:2) {
    xy <- expand.grid(x = 1:spots_side, y = 1:spots_side)
    depth <- pmin(pmax((xy$y - 1) / (spots_side - 1) + 0.05 * sin(xy$x / 3), 0), 1)
    w <- cut(depth, c(-Inf, 1/3, 2/3, Inf), labels = FALSE)
    e2 <- up2; if (startsWith(d, "D")) e2[dis] <- 1
    logmu <- base + step * (outer(rep(1, G), w >= 2) * up1 + outer(rep(1, G), w >= 3) * e2)
    if (offset && d == "H2") logmu[(G - 9):G, w == 1] <- logmu[(G - 9):G, w == 1] + 3.5
    id <- paste0(d, "_s", s, "_", seq_len(nrow(xy)))
    counts[[length(counts) + 1]] <- matrix(rpois(G * nrow(xy), 3 * exp(logmu)), G, dimnames = list(genes, id))
    spots[[length(spots) + 1]] <- data.frame(section = paste0(d, "_s", s), donor = d, depth = depth, row.names = id)
  }
  list(counts = do.call(cbind, counts), spots = do.call(rbind, spots), truth = genes[dis],
       test_genes = genes[1:(G - 10)])
}

lot_labels <- function(pb, center, genes) {
  r <- lot_topology_agreement(pb$expression, pb$metadata, visits, center = center)
  r$labels[intersect(genes, rownames(r$labels)), , drop = FALSE]
}
lot_calls <- function(lab, rule = c("strict", "majority")) {
  rule <- match.arg(rule)
  H <- lab[, c("H1", "H2", "H3")]; D <- lab[, c("D1", "D2", "D3")]
  if (rule == "strict") {
    ok <- apply(H, 1, function(x) length(unique(x)) == 1) & apply(D, 1, function(x) length(unique(x)) == 1) & H[, 1] != D[, 1]
  } else {   # modal topology supported by >= 2 of 3 donors in each condition, and the two modes differ
    mode2 <- function(x) { t <- table(x); if (max(t) >= 2) names(t)[which.max(t)] else NA }
    mh <- apply(H, 1, mode2); md <- apply(D, 1, mode2)
    ok <- !is.na(mh) & !is.na(md) & mh != md
  }
  rownames(lab)[ok]
}
voom_calls <- function(counts, spots, genes) {
  # standard pseudobulk DE: summed counts per section x window, TMM, voom, section blocked
  w <- as.character(cut(spots$depth, c(0, 1/3, 2/3, 1), labels = visits, include.lowest = TRUE))
  key <- paste(spots$section, w, sep = "|")
  S <- sapply(split(seq_len(ncol(counts)), key), function(i) rowSums(counts[, i, drop = FALSE]))
  md <- data.frame(id = colnames(S), section = sub("\\|.*", "", colnames(S)), visit = sub(".*\\|", "", colnames(S)))
  md$cond <- ifelse(startsWith(md$section, "H"), "H", "D"); md$cw <- factor(paste(md$cond, md$visit, sep = "_"))
  X <- model.matrix(~ 0 + cw, md); colnames(X) <- levels(md$cw)
  y <- edgeR::calcNormFactors(edgeR::DGEList(S))
  v <- voom(y, X); dc <- duplicateCorrelation(v, X, block = md$section)
  v <- voom(y, X, block = md$section, correlation = dc$consensus.correlation)
  fit <- lmFit(v, X, block = md$section, correlation = dc$consensus.correlation)
  C <- makeContrasts(i1 = (D_deep - D_upper) - (H_deep - H_upper), i2 = (D_WM - D_deep) - (H_WM - H_deep), levels = X)
  tt <- topTable(eBayes(contrasts.fit(fit, C)), number = Inf, sort.by = "none")
  intersect(rownames(tt)[tt$adj.P.Val < 0.05], genes)
}
limma_calls <- function(pb, genes) {
  md <- pb$metadata; md$cond <- ifelse(startsWith(md$group, "H"), "H", "D")
  md$cw <- factor(paste(md$cond, md$visit, sep = "_"))
  X <- model.matrix(~ 0 + cw, md); colnames(X) <- levels(md$cw)
  E <- pb$expression[genes, ]
  dc <- duplicateCorrelation(E, X, block = md$subject_id)
  fit <- lmFit(E, X, block = md$subject_id, correlation = dc$consensus.correlation)
  C <- makeContrasts(i1 = (D_deep - D_upper) - (H_deep - H_upper), i2 = (D_WM - D_deep) - (H_WM - H_deep), levels = X)
  tt <- topTable(eBayes(contrasts.fit(fit, C)), number = Inf, sort.by = "none")
  rownames(tt)[tt$adj.P.Val < 0.05]
}
score <- function(calls, truth, genes) {
  tp <- sum(calls %in% truth)
  c(n_called = length(calls), recall = if (length(truth)) tp / length(truth) else NA,
    fdp = if (length(calls)) 1 - tp / length(calls) else 0, any_fp = as.numeric(length(setdiff(calls, truth)) > 0))
}

scen <- expand.grid(n_dis = c(0, 20), offset = c(FALSE, TRUE))
rows <- list()
for (k in seq_len(nrow(scen))) {
  set.seed(500 + k)
  for (r in seq_len(NREP)) {
    s <- simulate(n_dis = scen$n_dis[k], offset = scen$offset[k])
    pb <- suppressMessages(lot_spatial_pseudobulk(s$counts, s$spots, "section", "donor", depth_col = "depth",
                                                  breaks = c(0, 1/3, 2/3, 1), window_levels = visits))
    L <- lapply(c(relative = "relative", median = "median", none = "none"), function(cc) lot_labels(pb, cc, s$test_genes))
    res <- list(lot_relative_strict = lot_calls(L$relative, "strict"), lot_relative_majority = lot_calls(L$relative, "majority"),
                lot_median_majority = lot_calls(L$median, "majority"), lot_none_majority = lot_calls(L$none, "majority"),
                limma_logcpm = limma_calls(pb, s$test_genes),
                voom_tmm = voom_calls(s$counts, s$spots, s$test_genes))
    for (m in names(res)) rows[[length(rows) + 1]] <- data.frame(n_dis = scen$n_dis[k], offset = scen$offset[k],
                                                                rep = r, method = m, t(score(res[[m]], s$truth, s$test_genes)))
  }
  cat(format(Sys.time(), "%H:%M"), "scenario", k, "done\n"); flush.console()
  write.csv(do.call(rbind, rows), OUT, row.names = FALSE)
}
