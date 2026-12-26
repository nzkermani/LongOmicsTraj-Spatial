# limma-voom with the donor as the unit of replication (review, Dec 2026).
# depth_bench.R blocked voom on section, but each donor has 2 sections, so sections of one donor were
# treated as independent. This script re-simulates the same data (same seeds and order as depth_bench.R)
# and fits three voom variants on summed counts:
#   voom_section     : section x window pseudobulk, section blocked (as in depth_bench.R; reproduction check)
#   voom_donor_block : section x window pseudobulk, donor blocked (sections and windows of a donor correlated)
#   voom_donor_sum   : sections summed to donor x window pseudobulk, donor blocked
# All: TMM, design condition x window, duplicateCorrelation, F-test of the two interaction contrasts, BH 5%.
# Usage: Rscript depth_bench_voom_donor.R OUT.csv NREP
suppressPackageStartupMessages(library(limma))
args <- commandArgs(TRUE); OUT <- args[1]; NREP <- as.integer(args[2])
src <- readLines(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "depth_bench.R"))
src <- src[seq_len(grep("^scen <- ", src) - 1)]
src <- src[!grepl("^args <- |^suppressPackageStartupMessages", src)]
eval(parse(text = src))

fit_voom <- function(S, unit, block, genes) {
  md <- data.frame(id = colnames(S), unit = unit, visit = sub(".*\\|", "", colnames(S)))
  md$cond <- ifelse(startsWith(md$unit, "H"), "H", "D"); md$cw <- factor(paste(md$cond, md$visit, sep = "_"))
  X <- model.matrix(~ 0 + cw, md); colnames(X) <- levels(md$cw)
  y <- edgeR::calcNormFactors(edgeR::DGEList(S))
  v <- voom(y, X); dc <- duplicateCorrelation(v, X, block = block)
  v <- voom(y, X, block = block, correlation = dc$consensus.correlation)
  fit <- lmFit(v, X, block = block, correlation = dc$consensus.correlation)
  C <- makeContrasts(i1 = (D_deep - D_upper) - (H_deep - H_upper), i2 = (D_WM - D_deep) - (H_WM - H_deep), levels = X)
  tt <- topTable(eBayes(contrasts.fit(fit, C)), number = Inf, sort.by = "none")
  list(calls = intersect(rownames(tt)[tt$adj.P.Val < 0.05], genes), rho = dc$consensus.correlation)
}
voom_variants <- function(counts, spots, genes) {
  w <- as.character(cut(spots$depth, c(0, 1/3, 2/3, 1), labels = visits, include.lowest = TRUE))
  agg <- function(key) sapply(split(seq_len(ncol(counts)), key), function(i) rowSums(counts[, i, drop = FALSE]))
  S <- agg(paste(spots$section, w, sep = "|")); sec <- sub("\\|.*", "", colnames(S)); don <- sub("_s[0-9]+$", "", sec)
  Sd <- agg(paste(spots$donor, w, sep = "|")); dd <- sub("\\|.*", "", colnames(Sd))
  list(voom_section = fit_voom(S, sec, sec, genes), voom_donor_block = fit_voom(S, sec, don, genes),
       voom_donor_sum = fit_voom(Sd, dd, dd, genes))
}

scen <- expand.grid(n_dis = c(0, 20), offset = c(FALSE, TRUE))
rows <- list()
for (k in seq_len(nrow(scen))) {
  set.seed(500 + k)
  for (r in seq_len(NREP)) {
    s <- simulate(n_dis = scen$n_dis[k], offset = scen$offset[k])
    res <- voom_variants(s$counts, s$spots, s$test_genes)
    for (m in names(res)) rows[[length(rows) + 1]] <- data.frame(n_dis = scen$n_dis[k], offset = scen$offset[k], rep = r,
                                                                method = m, t(score(res[[m]]$calls, s$truth, s$test_genes)),
                                                                consensus_rho = res[[m]]$rho)
  }
  cat(format(Sys.time(), "%H:%M"), "scenario", k, "done\n"); flush.console()
  write.csv(do.call(rbind, rows), OUT, row.names = FALSE)
}
