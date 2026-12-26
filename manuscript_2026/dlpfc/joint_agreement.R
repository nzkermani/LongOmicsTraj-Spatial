# Does the product formula for probabilistic agreement hold when centring is re-estimated? (review, Dec 2026)
# lot_probabilistic_agreement() gives P(all donors share an OTS) = sum_s prod_d P_d(s), treating donors as
# independent, with relative-centring offsets and thresholds held at their estimates. Relative centring uses
# all donors, so re-estimating it in each draw makes donors' draws dependent. Here, for each estimator:
#   product : sum_s prod_d P_d(s) from draws with centring fixed (as the package does)
#   joint   : mean over draws of 1{all donors share an OTS}, with relative centring re-estimated in each draw
#             from that draw's changes of all donors (offset = donor median - median over donors), so the
#             dependence it creates is kept. Thresholds stay fixed in both.
# Bootstrap draws resample each donor's sections; model draws are the package's moderated-t draws, shifted
# back to raw changes before re-centring.
# Input: manual-layer pseudobulk (dlpfc_out/lot/lot_expression.csv, lot_metadata.csv).
# Usage: Rscript joint_agreement.R OUT_DIR [N_DRAWS]
suppressPackageStartupMessages(library(LongOmicsTraj))
args <- commandArgs(TRUE); OUT <- args[1]; ND <- if (length(args) > 1) as.integer(args[2]) else 2000L
B <- Sys.getenv("BASE", "/home/claude/longomicstraj-spatial/manuscript_2026")
V <- c("upper", "deep", "WM")
E <- as.matrix(read.csv(file.path(B, "dlpfc_out/lot/lot_expression.csv"), row.names = 1, check.names = FALSE))
M <- read.csv(file.path(B, "dlpfc_out/lot/lot_metadata.csv"), stringsAsFactors = FALSE)
rownames(M) <- M$sample_id; E <- E[, M$sample_id]
lot <- lot_create(expression = E, metadata = M, assay = "x", visit_levels = V)
lot <- lot_from_empirical(lot, assay = "x", visits = V, group_col = "group", verbose = FALSE)
lot <- lot_compute_deltas(lot, assay = "x", visits = V, center = "relative")
lot <- lot_compute_thresholds(lot, assay = "x", visits = V, method = "hybrid", k = 0.25, verbose = FALSE)
lot <- lot_map_to_ots(lot, assay = "x", visits = V, verbose = FALSE)
ots <- as.data.frame(lot@ots)
hard <- tapply(ots$topology_label, ots$object_id, function(x) length(unique(x)) == 1)
cat("hard agreement:", round(mean(hard), 4), "\n")

inp <- LongOmicsTraj:::.lot_prob_inputs(lot, "x", V, "group")
donors <- names(inp$prof); thr <- inp$thr; G <- length(thr)
code <- function(d) { s <- (d > thr) - (d < -thr); 3 * (s[, 1] + 1) + (s[, 2] + 1) }   # 0..8, NA if missing
recentre <- function(raw) {   # raw: list of genes x 2 matrices, one per donor
    off <- t(vapply(raw, function(r) apply(r, 2, stats::median, na.rm = TRUE), numeric(2)))
    shared <- apply(off, 2, stats::median)
    lapply(seq_along(raw), function(i) sweep(raw[[i]], 2, off[i, ] - shared))
}
run <- function(method, seed) {
    set.seed(seed)
    md <- if (method == "model") lapply(donors, function(g)
        LongOmicsTraj:::.lot_model_draws(inp$subj[[g]], inp$est[[g]], ND, 4)) else NULL
    freq <- array(0, c(G, 9, length(donors))); joint <- numeric(G); nj <- numeric(G); jfix <- numeric(G)
    for (b in seq_len(ND)) {
        cen <- lapply(seq_along(donors), function(i) {   # draws with centring fixed at its estimate
            g <- donors[i]
            if (method == "model") md[[i]][, , b] else {
                pick <- sample.int(dim(inp$prof[[g]])[3], replace = TRUE)
                LongOmicsTraj:::.lot_raw_changes(inp$prof[[g]][, , pick, drop = FALSE]) - inp$adj[[g]]
            }
        })
        raw <- lapply(seq_along(donors), function(i) cen[[i]] + inp$adj[[donors[i]]])
        cf <- sapply(cen, code); cj <- sapply(recentre(raw), code)
        for (i in seq_along(donors)) { ok <- !is.na(cf[, i]); freq[cbind(which(ok), cf[ok, i] + 1, i)] <- freq[cbind(which(ok), cf[ok, i] + 1, i)] + 1 }
        okj <- stats::complete.cases(cj); same <- okj & cj[, 1] == cj[, 2] & cj[, 2] == cj[, 3]
        joint <- joint + same; nj <- nj + okj
        okf <- stats::complete.cases(cf); jfix <- jfix + (okf & cf[, 1] == cf[, 2] & cf[, 2] == cf[, 3])
    }
    P <- sweep(freq, c(1, 3), apply(freq, c(1, 3), sum), "/")
    prod_p <- rowSums(apply(P, c(1, 2), prod))
    data.frame(object_id = names(thr), method = method, p_product = prod_p, p_joint_fixed = jfix / ND,
               p_joint_recentred = joint / pmax(nj, 1), hard_agree = as.numeric(hard[names(thr)]))
}
res <- rbind(run("model", 11L), run("bootstrap", 12L))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
write.csv(res, file.path(OUT, "dlpfc_joint_agreement.csv"), row.names = FALSE)
summ <- do.call(rbind, lapply(split(res, res$method), function(d) data.frame(
    method = d$method[1],
    product_all = mean(d$p_product), joint_recentred_all = mean(d$p_joint_recentred),
    joint_fixed_all = mean(d$p_joint_fixed),
    product_agreeing = mean(d$p_product[d$hard_agree == 1]), joint_agreeing = mean(d$p_joint_recentred[d$hard_agree == 1]),
    product_nonidentical = mean(d$p_product[d$hard_agree == 0]), joint_nonidentical = mean(d$p_joint_recentred[d$hard_agree == 0]),
    r_product_joint = stats::cor(d$p_product, d$p_joint_recentred),
    max_abs_diff = max(abs(d$p_product - d$p_joint_recentred)),
    q95_abs_diff = stats::quantile(abs(d$p_product - d$p_joint_recentred), 0.95))))
write.csv(summ, file.path(OUT, "dlpfc_joint_agreement_summary.csv"), row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
