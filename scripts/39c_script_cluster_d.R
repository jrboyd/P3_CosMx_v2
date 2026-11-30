## ============================================================================
## Step 39c -- Is InSituType cluster `d` real, and does it really track the reader?
##
## WHY. In step 39b one of InSituType's 7 clusters among IB1 chemokine sources, `d` (1,546 cells,
## an HRS-compatible BATF3/IRF4/IL13/CCR7/CD40 programme against each source's own bin-matched
## control), was scored higher by the pathologist: adequate IB1 candidates in `d` 3.96 vs ~3.0,
## +0.72-0.92 points with depth, hrs_score, chemo, selection stratum, tier and area in the model.
## But `d` was noticed BECAUSE it scored highest, the Leiden arm did not show it, and random draws
## alone are n = 9. This step asks whether it survives the checks that would let round 2 rely on it.
##
## DESIGN (fixed before running)
##   1. reproducibility  5 fresh insitutype fits on the same 14,429 cells (seeds 2-6, same settings
##                       as 39b). In each, the cluster with the highest Jaccard to `d` is `d'`.
##                       PASS if Jaccard >= 0.5 in >= 4 of 5.
##   2. score effect     in each refit, the reader effect of `d'` membership among adequate IB1
##                       candidates, full covariate model (log depth0, hrs_score, log chemo, sel,
##                       tier, log area). PASS if positive in 5/5 and p < 0.05 in >= 3/5.
##   3. selection-aware  `d` was picked post hoc. Null: permute the reader's scores within
##      permutation      sel x tier strata (2,000x), refit the covariate model for EVERY cluster with
##                       >= 5 reviewed candidates, keep the MAX t. p_maxT = share of nulls >= observed.
##   4. without clusters (a) d-likeness = InSituType loglik of `d` minus the best other cluster, per
##                       cell (fit cells from 39b; reviewed cells outside the fit re-classified
##                       against the 39b profiles). (b) a SIGNATURE: the 25 genes most specific to
##                       `d`'s profile, EXCLUDING IL13, BATF3, TNFRSF8 (the step-29 ranking genes,
##                       so the signature is not the selection score in disguise) and CCL17/CCL22;
##                       per cell mean log2((obs + 0.5) / (exp + 0.5)), exp from the fit set's dim
##                       controls in the same depth decile (step 28's reference). Both tested with
##                       the full covariate model.
##   5. specificity      share classified `d` among IB1 sources at 10-19 counts (classified now
##                       against the 39b profiles) vs RB1 sources at 10-19 (from 39b) -- matched
##                       brightness. The slide offset (fact 5) is a caveat on any IB1-vs-RB1 share.
##
## n = 1 patient, one reader; 93 adequate IB1 candidates. Descriptive.
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   sbatch --mem=64G --cpus-per-task=8 --time=4:00:00 ~/repos/.../scripts/sbatch/run_rscript.sh \
##     ~/repos/.../scripts/39c_script_cluster_d.R [smoke]
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(InSituType); library(ggplot2) })
args  <- commandArgs(trailingOnly = TRUE)
SMOKE <- "smoke" %in% args
NCPU  <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")); options(mc.cores = NCPU)
IN    <- "output/39_source_clusters/insitutype"
OUT   <- if (SMOKE) "output/39_source_clusters/cluster_d_smoke" else "output/39_source_clusters/cluster_d"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FLAT  <- "input/CosMx/export1/flatFiles"
D_LAB <- "d"
SEEDS <- if (SMOKE) 2L else 2:6
IST_ARGS <- if (SMOKE) {
  list(n_starts = 1, max_iters = 5, n_phase1 = 300, n_phase2 = 600, n_phase3 = 2000, n_benchmark_cells = 300, n_chooseclusternumber = 300)
} else list(n_starts = 5, max_iters = 20)
N_CLUSTS <- if (SMOKE) 3:5 else 4:12
N_PERM <- if (SMOKE) 50L else 2000L
N_SIG  <- 25L
EXCL_SIG <- c("IL13", "BATF3", "TNFRSF8", "CCL17", "CCL22")
COV <- "log(depth0) + hrs_score + log(chemo) + sel + tier + log(Area.um2)"
set.seed(3903)
r3 <- function(x) round(x, 3)

## ============================================================ inputs
ifit <- readRDS(file.path(IN, "insitutype_fit.rds"))
G <- rownames(ifit$profiles)
stopifnot(D_LAB %in% colnames(ifit$profiles))
ci <- fread(file.path(IN, "cells_ist.csv.gz"))
fitcells <- ci[fit == TRUE]$cell_id
rv <- fread("output/38_pathology_review/review_cells.csv", colClasses = list(character = c("adequate", "repeat_of")))[repeat_of == ""]
cand <- rv[samp == "IB1" & kind == "candidate" & adequate == "yes"]
cand[, depth0 := as.numeric(depth0)]
src <- fread("output/29_bright_cells/source_cells.csv.gz", select = c("cell_id", "samp", "chemo", "depth0"))
ib_lo <- src[samp == "IB1" & chemo >= 10 & chemo < 20 & !cell_id %in% fitcells]$cell_id
if (SMOKE) { fitcells <- unique(c(sample(fitcells, 1500), intersect(cand$cell_id, fitcells))); ib_lo <- sample(ib_lo, 500) }
need <- unique(c(fitcells, cand$cell_id, ib_lo))
stopifnot(all(startsWith(need, "c_2_")))          # all IB1 (c_2_ = IB1, CLAUDE.md)

kf <- file.path(OUT, "keys_IB1.txt")
k <- tstrsplit(need, "_", keep = 3:4); writeLines(paste(k[[1]], k[[2]], sep = ","), kf)
f <- file.path(FLAT, "IB1", "IB1_exprMat_file.csv.gz")
ex <- fread(cmd = sprintf("zcat %s | awk -F, 'NR==FNR{k[$1\",\"$2]; next} FNR==1 || (($1\",\"$2) in k)' %s -", f, kf)); unlink(kf)
ex[, cell_id := sprintf("c_2_%d_%d", fov, cell_ID)]
stopifnot(setequal(ex$cell_id, need))
NEG <- grep("^Negative", names(ex), value = TRUE)
neg <- setNames(rowMeans(as.matrix(ex[, ..NEG])), ex$cell_id)
X <- as(as.matrix(ex[, ..G]), "CsparseMatrix"); rownames(X) <- ex$cell_id
rm(ex); invisible(gc())
tc <- setNames(Matrix::rowSums(X), rownames(X))
cat(sprintf("cells read: %d (fit %d, reviewed candidates %d, IB1 10-19 sources %d); genes %d\n",
            nrow(X), length(fitcells), nrow(cand), length(ib_lo), length(G)))

## covariate model for the reader's score, returns the indicator's row
cov_fit <- function(d, term) {
  f <- as.formula(sprintf("hrs_confidence ~ %s + %s", term, COV))
  s <- summary(lm(f, d))$coefficients
  r <- grep(paste0("^", term), rownames(s))
  if (!length(r)) return(c(est = NA, se = NA, t = NA, p = NA))
  setNames(s[r[1], ], c("est", "se", "t", "p"))
}
cand_d0 <- merge(cand, ci[, .(cell_id, ist)], by = "cell_id", all.x = TRUE)

## ============================================================ 1+2. refits
ist <- function(x, ng, nc, seed) { set.seed(seed)
  o <- do.call(insitutype, c(list(x = x, neg = ng, assay_type = "rna", n_clusts = nc, reference_profiles = NULL), IST_ARGS))
  if (is.null(names(o$clust))) names(o$clust) <- rownames(x); o }
d0 <- ci[fit == TRUE & ist == D_LAB]$cell_id
d0 <- intersect(d0, fitcells)
Xf <- X[fitcells, ]
refits <- rbindlist(lapply(SEEDS, function(sd) {
  t0 <- Sys.time(); o <- ist(Xf, neg[fitcells], N_CLUSTS, sd)
  cl <- o$clust[fitcells]
  jac <- sapply(sort(unique(cl)), function(kk) { m <- names(cl)[cl == kk]; length(intersect(m, d0)) / length(union(m, d0)) })
  best <- names(jac)[which.max(jac)]
  ## reviewed candidates: fit members take their refit label; the rest are classified against it
  lab <- cl[intersect(cand$cell_id, fitcells)]
  oth <- setdiff(cand$cell_id, fitcells)
  if (length(oth)) { ml <- insitutypeML(x = X[oth, , drop = FALSE], neg = neg[oth], assay_type = "rna", reference_profiles = o$profiles)
    if (is.null(names(ml$clust))) names(ml$clust) <- oth; lab <- c(lab, ml$clust[oth]) }
  dd <- copy(cand)[, inDp := as.integer(lab[cell_id] == best)]
  e <- if (sum(dd$inDp, na.rm = TRUE) >= 5 && sum(1 - dd$inDp, na.rm = TRUE) >= 5) cov_fit(dd, "inDp") else c(est = NA, se = NA, t = NA, p = NA)
  cat(sprintf("refit seed %d: K = %d, best match %s Jaccard %.2f, reader effect %.2f (p %.3g), %.1f min\n", sd, ncol(o$profiles), best,
              max(jac), e["est"], e["p"], as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  data.table(seed = sd, K = ncol(o$profiles), match = best, jaccard = max(jac), n_match = sum(cl == best),
             reviewed_in = sum(dd$inDp, na.rm = TRUE), effect = e["est"], se = e["se"], p = e["p"])
}))
refits[, `:=`(pass_jaccard = jaccard >= 0.5)]
fwrite(refits[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "refits.csv"))
rep_verdict <- data.table(
  test = c("1. d reproduces (Jaccard >= 0.5 in >= 4 of 5)", "2. reader effect reproduces (positive 5/5, p < 0.05 in >= 3/5)"),
  result = c(sprintf("%d of %d", sum(refits$pass_jaccard), nrow(refits)),
             sprintf("positive %d/%d, p < 0.05 %d/%d", sum(refits$effect > 0, na.rm = TRUE), nrow(refits), sum(refits$p < 0.05, na.rm = TRUE), nrow(refits))),
  pass = c(sum(refits$pass_jaccard) >= min(4, nrow(refits)),
           all(refits$effect > 0, na.rm = TRUE) && sum(refits$p < 0.05, na.rm = TRUE) >= min(3, nrow(refits))))
cat("\nrefits:\n"); print(refits)

## ============================================================ 3. selection-aware permutation
cd <- cand_d0[!is.na(ist)]
cls <- cd[, .N, by = ist][N >= 5]$ist
maxT <- function(d) max(sapply(cls, function(kk) { d[, ind := as.integer(ist == kk)]; cov_fit(d, "ind")["t"] }), na.rm = TRUE)
obsT <- cov_fit(copy(cd)[, ind := as.integer(ist == D_LAB)], "ind")
obs_max <- maxT(copy(cd))
nullT <- replicate(N_PERM, { p <- copy(cd); p[, hrs_confidence := sample(hrs_confidence), by = .(sel, tier)]; maxT(p) })
perm <- data.table(clusters_tested = paste(sort(cls), collapse = ","), d_effect = obsT["est"], d_t = obsT["t"], d_p_naive = obsT["p"],
                   max_t_observed = obs_max, d_is_max = abs(obsT["t"] - obs_max) < 1e-9,
                   p_maxT = (1 + sum(nullT >= obs_max)) / (1 + N_PERM), n_perm = N_PERM)
fwrite(perm[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "selection_aware_permutation.csv"))
cat("\nselection-aware permutation:\n"); print(perm)

## ============================================================ 4. without clusters
## (a) d-likeness: raw NB log-likelihood under each 39b profile, computed the SAME way for every
## reviewed candidate (InSituType's lldist, background from the negative probes). Not ifit$logliks:
## insitutypeML adds a cluster-frequency prior estimated from whichever cells it is given, and drops
## profiles few of them use, so its logliks are not comparable across batches.
cid <- cand$cell_id
bg  <- estimateBackground(counts = X[cid, G], neg = neg[cid])
LL  <- as.matrix(lldist(x = ifit$profiles, mat = X[cid, G], bg = bg, size = 10))
if (is.null(rownames(LL))) rownames(LL) <- cid
stopifnot(identical(sort(colnames(LL)), sort(colnames(ifit$profiles))))
dlike <- LL[, D_LAB] - apply(LL[, setdiff(colnames(LL), D_LAB), drop = FALSE], 1, max)
## (b) signature: genes most specific to d's profile, ranking genes excluded
P <- ifit$profiles
spec <- log2((P[, D_LAB] + 0.01) / (apply(P[, setdiff(colnames(P), D_LAB), drop = FALSE], 1, max) + 0.01))
spec <- spec[!names(spec) %in% EXCL_SIG & P[, D_LAB] >= 0.05]
SIG <- names(sort(spec, decreasing = TRUE))[seq_len(min(N_SIG, length(spec)))]
fwrite(data.table(gene = SIG, log2_d_vs_max_other = r3(spec[SIG]), d_mean = r3(P[SIG, D_LAB])), file.path(OUT, "signature_genes.csv"))
cat(sprintf("\nsignature (%d genes, ranking genes excluded): %s\n", length(SIG), paste(SIG, collapse = " ")))
ref <- ci[fit == TRUE & role == "control"]$cell_id; ref <- intersect(ref, rownames(X))
dq <- function(v, brks) findInterval(v, brks, all.inside = TRUE)
brks <- unique(quantile(tc[ref], 0:10 / 10))
rate <- rbindlist(lapply(split(ref, dq(tc[ref], brks)), function(ids) data.table(t(Matrix::colSums(X[ids, SIG, drop = FALSE]) / sum(tc[ids])))), idcol = "q")
rate[, q := as.integer(q)]; RM <- as.matrix(rate[, ..SIG]); rownames(RM) <- rate$q
sig_score <- function(ids) { q <- as.character(dq(tc[ids], brks)); o <- as.matrix(X[ids, SIG, drop = FALSE]); e <- RM[q, , drop = FALSE] * tc[ids]
  setNames(rowMeans(log2((o + 0.5) / (e + 0.5))), ids) }
cand[, `:=`(dlike = dlike[cell_id], sig = sig_score(cell_id))]
cont <- rbind(data.table(measure = "d-likeness (loglik d - best other)", t(cov_fit(copy(cand), "dlike"))),
              data.table(measure = sprintf("signature, %d genes, no IL13/BATF3/TNFRSF8", length(SIG)), t(cov_fit(copy(cand), "sig"))))
cont[, rho_with_score := c(cor(cand$dlike, cand$hrs_confidence, method = "spearman", use = "complete.obs"),
                           cor(cand$sig, cand$hrs_confidence, method = "spearman", use = "complete.obs"))]
cont[, rho_with_hrs_score := c(cor(cand$dlike, cand$hrs_score, method = "spearman", use = "complete.obs"),
                               cor(cand$sig, cand$hrs_score, method = "spearman", use = "complete.obs"))]
## the same on random draws only, where selection cannot have shaped the sample
rd <- cand[sel == "random"]
COV_R <- "log(depth0) + log(chemo) + log(Area.um2)"
cr <- function(term) { s <- summary(lm(as.formula(sprintf("hrs_confidence ~ %s + %s", term, COV_R)), rd))$coefficients; s[term, ] }
cont[, `:=`(random_only_n = nrow(rd), random_only_est = c(cr("dlike")[1], cr("sig")[1]), random_only_p = c(cr("dlike")[4], cr("sig")[4]))]
fwrite(cont[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "continuous_measures.csv"))
cat("\ncontinuous measures (full covariate model; then random draws only):\n"); print(cont[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])

## ============================================================ 5. specificity at matched brightness
ml <- insitutypeML(x = X[ib_lo, , drop = FALSE], neg = neg[ib_lo], assay_type = "rna", reference_profiles = ifit$profiles)
if (is.null(names(ml$clust))) names(ml$clust) <- ib_lo
rb_lo <- merge(ci[samp == "RB1" & role == "source"], src[samp == "RB1", .(cell_id, chemo)], by = "cell_id")[chemo < 20]
spec_t <- rbind(
  data.table(group = "IB1 sources 10-19 (classified now)", n = length(ib_lo), in_d = sum(ml$clust[ib_lo] == D_LAB)),
  data.table(group = "RB1 sources 10-19 (39b)", n = nrow(rb_lo), in_d = sum(rb_lo$ist == D_LAB)),
  data.table(group = "IB1 sources >= 20 (fit set)", n = ci[fit == TRUE & role == "source", .N], in_d = ci[fit == TRUE & role == "source", sum(ist == D_LAB)]),
  data.table(group = "IB1 bin-matched dim controls (fit set)", n = ci[fit == TRUE & role == "control", .N], in_d = ci[fit == TRUE & role == "control", sum(ist == D_LAB)]))
spec_t[, pct_d := r3(100 * in_d / n)]
ft <- fisher.test(matrix(c(spec_t$in_d[1], spec_t$n[1] - spec_t$in_d[1], spec_t$in_d[2], spec_t$n[2] - spec_t$in_d[2]), 2))
spec_t[, fisher_p_IB1_vs_RB1_10_19 := c(signif(ft$p.value, 3), NA, NA, NA)]
fwrite(spec_t, file.path(OUT, "specificity.csv")); cat("\nspecificity at matched brightness:\n"); print(spec_t)

## ============================================================ verdict + figure
verdict <- rbind(rep_verdict,
  data.table(test = "3. d's effect survives choosing the best cluster (p_maxT < 0.05)", result = sprintf("p_maxT = %.3g", perm$p_maxT), pass = perm$p_maxT < 0.05),
  data.table(test = "4a. d-likeness predicts the score (full model p < 0.05)", result = sprintf("est %.3f, p %.3g", cont$est[1], cont$p[1]), pass = cont$p[1] < 0.05),
  data.table(test = "4b. signature without ranking genes predicts the score", result = sprintf("est %.3f, p %.3g", cont$est[2], cont$p[2]), pass = cont$p[2] < 0.05),
  data.table(test = "5. d is IB1-specific at 10-19 counts", result = sprintf("IB1 %.1f%% vs RB1 %.1f%%, p %.3g", spec_t$pct_d[1], spec_t$pct_d[2], ft$p.value),
             pass = spec_t$pct_d[1] > spec_t$pct_d[2] && ft$p.value < 0.05))
fwrite(verdict, file.path(OUT, "verdict.csv")); cat("\nVERDICT:\n"); print(verdict)

p <- ggplot(cand[!is.na(sig)], aes(sig, hrs_confidence, colour = sel)) + geom_jitter(width = 0, height = .15, size = 2, alpha = .8) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = .8) +
  scale_colour_manual(values = c(random = "#8c8c8c", `top score` = "#2a78d6"), name = NULL) + scale_y_continuous(breaks = 1:5) +
  labs(x = sprintf("cluster-d signature (%d genes, IL13/BATF3/TNFRSF8 excluded), log2 obs/exp", length(SIG)), y = "reader's score (jittered)",
       title = "IB1 candidates, adequate tiles") + theme_minimal(base_size = 11) + theme(legend.position = "top", legend.justification = "left")
ggsave(file.path(OUT, "signature_vs_score.png"), p, width = 7, height = 4.5, dpi = 150, bg = "white")
fwrite(cand[, .(cell_id, stratum, sel, tier, hrs_confidence, depth0, chemo, hrs_score, dlike = r3(dlike), sig = r3(sig))], file.path(OUT, "reviewed_candidates_d.csv"))
cat("wrote", OUT, "\n")
