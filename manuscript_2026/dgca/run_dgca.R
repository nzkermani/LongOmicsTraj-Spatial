# DGCA (spot/cell-level differential correlation) on the same data as our donor-level tests.
# Question: how many gene pairs does DGCA call "differential" where no biological difference
# should exist (adjacent cortex sections; two groups of healthy lung donors)?
suppressPackageStartupMessages(library(DGCA))
dir <- "dgca_out"
I <- read.csv(file.path(dir, "inputs", "index.csv"), stringsAsFactors = FALSE)
rd <- function(f) as.matrix(read.csv(f, row.names = 1, check.names = FALSE))

frac_sig <- function(A, B) {
  n <- min(ncol(A), ncol(B))
  A <- A[, sample(ncol(A), n)]; B <- B[, sample(ncol(B), n)]
  keep <- apply(A, 1, sd) > 0 & apply(B, 1, sd) > 0
  X <- cbind(A[keep, ], B[keep, ]); colnames(X) <- paste0("s", seq_len(ncol(X)))
  g <- factor(c(rep("a", n), rep("b", n)))
  design <- model.matrix(~ 0 + g); colnames(design) <- c("a", "b")
  r <- ddcorAll(inputMat = X, design = design, compare = c("a", "b"), adjust = "BH",
                nPerms = 0, corrType = "pearson", getDCorAvg = FALSE, verbose = FALSE)
  qcol <- intersect(c("pValDiff_adj", "pValDiff_adjusted"), names(r))[1]
  c(n_per_group = n, pairs = nrow(r), frac_q05 = mean(r[[qcol]] < 0.05, na.rm = TRUE))
}
set.seed(1)

# ---- DLPFC: section pairs within the same window ----
D <- I[I$dataset == "dlpfc", ]
donor <- c(setNames(rep("D1", 4), c("151507", "151508", "151509", "151510")),
           setNames(rep("D2", 4), c("151669", "151670", "151671", "151672")),
           setNames(rep("D3", 4), c("151673", "151674", "151675", "151676")))
adj <- c("151507|151508", "151509|151510", "151669|151670", "151671|151672",
         "151673|151674", "151675|151676")
rows <- list()
for (w in unique(D$stratum)) {
  Dw <- D[D$stratum == w, ]
  if (nrow(Dw) < 2) next
  for (pr in combn(Dw$unit, 2, simplify = FALSE)) {
    a <- as.character(pr[1]); b <- as.character(pr[2])
    type <- if (donor[a] != donor[b]) "between donors" else
      if (paste(sort(c(a, b)), collapse = "|") %in% adj) "adjacent" else "~300 um apart"
    res <- frac_sig(rd(Dw$file[Dw$unit == a]), rd(Dw$file[Dw$unit == b]))
    rows[[length(rows) + 1]] <- data.frame(window = w, a = a, b = b, type = type, t(res))
  }
  cat("DLPFC window", w, "done\n"); flush.console()
}
R1 <- do.call(rbind, rows)
write.csv(R1, file.path(dir, "dgca_dlpfc_pairs.csv"), row.names = FALSE)
print(aggregate(frac_q05 ~ type, R1, function(x) c(median = median(x), min = min(x), max = max(x), n = length(x))))

# ---- Fibrosis: pooled cells, healthy vs fibrosis, and healthy vs healthy splits ----
Fb <- I[I$dataset == "fibrosis", ]
H <- c("VUHD069", "VUHD095", "VUHD113", "VUHD116", "THD0008", "THD0011")
rows <- list()
for (t in unique(Fb$stratum)) {
  Ft <- Fb[Fb$stratum == t, ]
  hu <- intersect(H, Ft$unit); pu <- Ft$unit[grepl("_MF$", Ft$unit)]
  if (length(hu) < 4 || length(pu) < 4) next
  pool <- function(us) do.call(cbind, lapply(us, function(u) rd(Ft$file[Ft$unit == u])))
  res <- frac_sig(pool(hu), pool(pu))
  rows[[length(rows) + 1]] <- data.frame(cell_type = t, comparison = "healthy vs fibrosis",
                                         split = "", t(res))
  splits <- combn(hu, floor(length(hu) / 2), simplify = FALSE)
  splits <- splits[seq_len(ceiling(length(splits) / 2))]          # each split once
  for (sp_ in splits) {
    res <- frac_sig(pool(sp_), pool(setdiff(hu, sp_)))
    rows[[length(rows) + 1]] <- data.frame(cell_type = t, comparison = "healthy vs healthy",
                                           split = paste(sp_, collapse = "+"), t(res))
  }
  cat("fibrosis", t, "done\n"); flush.console()
}
R2 <- do.call(rbind, rows)
write.csv(R2, file.path(dir, "dgca_fibrosis.csv"), row.names = FALSE)
print(aggregate(frac_q05 ~ cell_type + comparison, R2, median))
