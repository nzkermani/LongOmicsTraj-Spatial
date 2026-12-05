# BANKSY spatial domains on the 12 DLPFC sections (LAMBDA env var, default 0.8; BANKSY recommends 0.2 with k_geom 18 for Visium 55 um;
# AGF on, k_geom = 18, PCA 20, mclust with G = number of manual layers in the section, as GASTON's K).
# Each BANKSY cluster is named by its majority manual layer (naming only, exactly as for GASTON domains).
# Output: banksy_labels.csv (barcode, section, cluster, label) and per-section ARI vs manual layers.
suppressPackageStartupMessages({ library(Banksy); library(SingleCellExperiment); library(Matrix) })
D <- "data/dlpfc_mtx"
lam <- as.numeric(Sys.getenv("LAMBDA", "0.8")); SECS <- Sys.getenv("SECTIONS", "")
tag <- if (lam == 0.8) "" else paste0("_lam", lam)
secs <- c("151507","151508","151509","151510","151669","151670","151671","151672","151673","151674","151675","151676")
ari <- function(a, b) { t <- table(a, b); n <- sum(t); s <- function(x) sum(choose(x, 2))
  e <- s(rowSums(t)) * s(colSums(t)) / choose(n, 2); (s(t) - e) / ((s(rowSums(t)) + s(colSums(t))) / 2 - e) }
out <- list(); stats <- list()
if (nzchar(SECS)) secs <- strsplit(SECS, ",")[[1]]
for (s in secs) {
  X <- as(readMM(file.path(D, paste0(s, ".mtx"))), "CsparseMatrix")
  sp <- read.csv(file.path(D, paste0(s, "_spots.csv"))); g <- read.csv(file.path(D, paste0(s, "_genes.csv")))$gene
  rownames(X) <- make.unique(g); colnames(X) <- sp$barcode
  lib <- colSums(X); N <- X %*% Diagonal(x = median(lib) / lib); N@x <- log1p(N@x)   # stays sparse
  m <- rowMeans(N); v <- rowMeans(N^2) - m^2; hv <- order(v, decreasing = TRUE)[1:2000]
  se <- SingleCellExperiment(assays = list(normcounts = as.matrix(N[hv, ])),
                             colData = DataFrame(sdimx = sp$col, sdimy = sp$row))
  se <- computeBanksy(se, assay_name = "normcounts", coord_names = c("sdimx", "sdimy"),
                      compute_agf = TRUE, k_geom = 18, verbose = FALSE)
  se <- runBanksyPCA(se, use_agf = TRUE, lambda = lam, npcs = 20, seed = 1, lazy = FALSE)   # lazy = FALSE: newer Banksy needs it with AGF
  G <- length(unique(sp$layer[sp$layer != "nan"]))
  se <- clusterBanksy(se, use_agf = TRUE, lambda = lam, npcs = 20, algo = "mclust", mclust.G = G, seed = 1)
  cl <- colData(se)[[grep("^clust", colnames(colData(se)), value = TRUE)[1]]]
  maj <- tapply(sp$layer, cl, function(x) names(sort(table(x[x != "nan"]), decreasing = TRUE))[1])
  out[[s]] <- data.frame(barcode = sp$barcode, section = s, cluster = cl, label = maj[as.character(cl)])
  ok <- sp$layer != "nan"
  stats[[s]] <- data.frame(section = s, K = G, ari = ari(cl[ok], sp$layer[ok]))
  cat(s, "K =", G, "ARI =", round(stats[[s]]$ari, 3), "labels:", paste(sort(unique(maj)), collapse = ","), "\n"); flush.console()
}
write.csv(do.call(rbind, out), paste0("benchmark_out/banksy_labels", tag, ".csv"), row.names = FALSE)
write.csv(do.call(rbind, stats), paste0("benchmark_out/banksy_ari", tag, ".csv"), row.names = FALSE)
