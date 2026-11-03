# Export the corrected Vannan et al. (GSE250346) Seurat object to plain files,
# memory-lean: metadata and spatial coordinates first, then counts in chunks.
#   meta.csv, coords.csv, genes.txt, barcodes.txt, counts_<k>.mtx (genes x cells)
suppressMessages({library(SeuratObject); library(Matrix); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
rds <- args[1]; out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
obj <- readRDS(rds); invisible(gc())
cat("class:", class(obj), "| assays:", paste(Assays(obj), collapse = ","),
    "| default:", DefaultAssay(obj), "| cells:", ncol(obj), "| features:", nrow(obj), "\n")
cat("images:", paste(names(obj@images), collapse = ","), "\n")
cat("reductions:", paste(names(obj@reductions), collapse = ","), "\n")
md <- obj@meta.data
fwrite(cbind(barcode = rownames(md), md), file.path(out, "meta.csv"))
cat("metadata columns:\n"); print(sapply(md, function(x) class(x)[1]))
for (cn in names(md)) {
  if (is.character(md[[cn]]) || is.factor(md[[cn]])) {
    u <- unique(as.character(md[[cn]]))
    if (length(u) <= 80) { cat("\n==", cn, "(", length(u), "levels)\n"); print(table(md[[cn]])) }
    else cat("\n==", cn, ":", length(u), "unique values, e.g.", head(u, 3), "\n")
  }
}
# spatial coordinates: from metadata if present, else from the image slots
xy <- NULL
for (nm in names(obj@images)) {
  co <- tryCatch(GetTissueCoordinates(obj[[nm]]), error = function(e) NULL)
  if (!is.null(co)) xy <- rbind(xy, co)
}
if (!is.null(xy)) { fwrite(xy, file.path(out, "coords.csv")); cat("\ncoords rows:", nrow(xy), "cols:", paste(names(xy), collapse = ","), "\n") }
obj@images <- list(); obj@reductions <- list(); invisible(gc())
assay <- DefaultAssay(obj)
cnt <- tryCatch(LayerData(obj, assay = assay, layer = "counts"),
                error = function(e) GetAssayData(obj, assay = assay, slot = "counts"))
rm(obj); invisible(gc())
writeLines(rownames(cnt), file.path(out, "genes.txt"))
writeLines(colnames(cnt), file.path(out, "barcodes.txt"))
n <- ncol(cnt); step <- 200000; k <- 0
for (s in seq(1, n, by = step)) {
  e <- min(n, s + step - 1)
  writeMM(as(cnt[, s:e], "CsparseMatrix"), file.path(out, sprintf("counts_%02d.mtx", k)))
  k <- k + 1; invisible(gc())
}
cat("\nexported", nrow(cnt), "genes x", n, "cells in", k, "chunks to", out, "\n")
