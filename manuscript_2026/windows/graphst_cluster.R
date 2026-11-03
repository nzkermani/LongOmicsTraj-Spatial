# mclust on GraphST PCA embeddings, as in GraphST's clustering(): Mclust(G = K, modelNames = "EEE"), seed 2020.
# K = 7 for every section (no annotation used). Writes graphst/<section>_clusters.csv (barcode, cluster).
suppressPackageStartupMessages(library(mclust))
D <- "dlpfc_out/graphst"
for (f in list.files(D, pattern = "_pca.csv$", full.names = TRUE)) {
  x <- read.csv(f); set.seed(2020)
  fit <- Mclust(as.matrix(x[, -1]), G = 7, modelNames = "EEE", verbose = FALSE)
  out <- sub("_pca.csv$", "_clusters.csv", f)
  write.csv(data.frame(barcode = x$barcode, cluster = fit$classification), out, row.names = FALSE)
  cat(basename(out), "\n")
}
