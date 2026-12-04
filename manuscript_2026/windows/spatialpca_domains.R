# Usage (from manuscript_2026): python3 windows/spatialpca_export.py; then Rscript windows/spatialpca_domains.R <section> [sparkx|spark]
# SpatialPCA domains on one DLPFC section, following the BenchmarkST DLPFC settings
# (gaussian kernel, SJ bandwidth, 20 spatial PCs, walktrap K=7 knearest=70, hexagon refinement).
# Spatial genes: SPARK-X by default (second argument "sparkx"); "spark" reproduces the published SPARK selection (slower; output to dlpfc_out/spatialpca_spark).
suppressPackageStartupMessages({library(SpatialPCA); library(Matrix)})
args <- commandArgs(TRUE); s <- args[1]; sv <- ifelse(length(args) > 1, args[2], "sparkx")
inp <- "dlpfc_out/spatialpca/input"; outd <- if (sv == "spark") "dlpfc_out/spatialpca_spark" else "dlpfc_out/spatialpca"
cnt <- readMM(sprintf("%s/%s_counts.mtx", inp, s))
loc <- read.csv(sprintf("%s/%s_location.csv", inp, s), row.names = 1)
rownames(cnt) <- make.unique(readLines(sprintf("%s/%s_genes.csv", inp, s)))
colnames(cnt) <- rownames(loc)
cnt <- as(cnt, "dgCMatrix"); loc <- as.matrix(loc)
t0 <- Sys.time(); set.seed(1)
obj <- CreateSpatialPCAObject(counts = cnt, location = loc, project = "SpatialPCA", gene.type = "spatial",
  sparkversion = sv, numCores_spark = 2, gene.number = 3000, customGenelist = NULL,
  min.loctions = 20, min.features = 20)
cat(format(Sys.time()), "start SpatialPCA_buildKernel\n"); obj <- SpatialPCA_buildKernel(obj, kerneltype = "gaussian", bandwidthtype = "SJ", bandwidth.set.by.user = NULL)
cat(format(Sys.time()), "start SpatialPCA_EstimateLoading\n"); obj <- SpatialPCA_EstimateLoading(obj, fast = FALSE, SpatialPCnum = 20)
cat(format(Sys.time()), "start SpatialPCA_SpatialPCs\n"); obj <- SpatialPCA_SpatialPCs(obj, fast = FALSE)
cl <- walktrap_clustering(clusternum = 7, latent_dat = obj@SpatialPCs, knearest = 70)
clr <- refine_cluster_10x(clusterlabels = cl, location = obj@location, shape = "hexagon")
out <- data.frame(barcode = colnames(obj@SpatialPCs), section = s, cluster_raw = cl, cluster = clr)
write.csv(out, sprintf("%s/%s_clusters.csv", outd, s), row.names = FALSE)
cat(s, "spots", nrow(out), "genes", nrow(obj@normalized_expr), "minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
