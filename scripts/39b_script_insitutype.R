## ============================================================================
## Step 39b -- the step-39 question with a third method: InSituType (unsupervised).
##
## WHY A THIRD ARM. Steps 39 arm A (Pearson-residual PCA + Leiden) and arm B (fastTopics)
## both summarise the counts before clustering. InSituType clusters the RAW counts under a
## negative-binomial likelihood with per-cell background from the negative probes, which is
## what it was built for on CosMx; it is the vendor's own caller, so agreement with arm A
## is a check from a different model family, and disagreement is informative.
##
## DESIGN (fixed before running; same cells, genes and readouts as step 39)
##   cells     step 39's fit set: IB1 sources >= 20 + their bin-matched dim controls
##             (output/39_source_clusters/cells.csv.gz, fit == TRUE). Everything else in
##             that table (RB1 pairs, review-only cells) is classified afterwards with
##             insitutypeML against the fitted profiles.
##   genes     panel minus CCL17, CCL22, Negative*, SystemControl* (step 39's G_USE rule);
##             neg = per-cell mean of the Negative probes.
##   fit       insitutype(n_clusts = 4:12) -- it chooses the number itself (BIC on a
##             subsample); n_starts = 5, max_iters = 20, used identically in every run below
##             so the gate compares like with like.
##   gate C    (a) the mean per-cell log-likelihood gain of the K-cluster fit over one pooled
##             profile exceeds that of all 5 nulls -- each null permutes every gene
##             independently within depth deciles (step 39's null) and is refitted at the
##             SAME K with the same settings. (Posterior confidence was the first choice and
##             was dropped before the real run: it saturates, 0.997 real vs 0.999 null.)
##             (b) median ARI >= 0.7 across 5 refits at the chosen K on 80% subsamples.
##   readouts  as step 39: source share per cluster (FOV bootstrap), pair concordance,
##             distinctive genes (from the profiles), programme genes vs each source's OWN
##             control, AV's step-38 scores with depth in the model, RB1 classification --
##             plus the cross-tabulation against arm A's clusters and their ARI.
##
##   Run after step 39 (reads its cells.csv.gz):
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   sbatch --mem=64G --cpus-per-task=8 --time=8:00:00 [--dependency=afterok:<step39 job>] \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/39b_script_insitutype.R [smoke]
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(InSituType); library(ggplot2) })

args  <- commandArgs(trailingOnly = TRUE)
SMOKE <- "smoke" %in% args
NCPU  <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
options(mc.cores = NCPU)
IN    <- if (SMOKE) "output/39_source_clusters_smoke" else "output/39_source_clusters"
OUT   <- file.path(IN, "insitutype"); FIG <- file.path(OUT, "figures")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
FLAT  <- "input/CosMx/export1/flatFiles"
SLIDE <- c(IB1 = 2L, RB1 = 1L)       # c_2_ = IB1, c_1_ = RB1 (CLAUDE.md); checked when reading
N_CLUSTS <- if (SMOKE) 3:5 else 4:12
IST_ARGS <- if (SMOKE) {
  list(n_starts = 1, max_iters = 5, n_phase1 = 300, n_phase2 = 600, n_phase3 = 2000,
       n_benchmark_cells = 300, n_chooseclusternumber = 300)
} else list(n_starts = 5, max_iters = 20)
N_NULL <- if (SMOKE) 1L else 5L
N_STAB <- if (SMOKE) 1L else 5L
ARI_MIN <- 0.7
N_BOOT  <- if (SMOKE) 20L else 1000L
PROG <- c("IL13", "BATF3", "TNFRSF8", "IRF4", "LTA", "CCR7", "LAMP3", "CD40", "CD83",
          "CD3E", "CD3D", "CD79A", "MS4A1", "LYZ", "CD68")
set.seed(3902)
r3 <- function(x) round(x, 3)
pboot <- function(x) { x <- x[is.finite(x)]; n <- length(x)
  min(1, 2 * min((1 + sum(x <= 0)) / (1 + n), (1 + sum(x >= 0)) / (1 + n))) }
cat(sprintf("step 39b InSituType %s%s, %d cpus\n", as.character(packageVersion("InSituType")), if (SMOKE) " SMOKE" else "", NCPU))

## ============================================================ 1. cells + counts
cells <- fread(file.path(IN, "cells.csv.gz"), colClasses = list(character = "adequate"))
cells <- cells[role %in% c("source", "control", "review_only")]
if (SMOKE) { keep_pairs <- sample(unique(cells[fit == TRUE]$pair_id), 500)
  cells <- cells[fit == FALSE | pair_id %in% keep_pairs] }

read_counts <- function(sm, ids) {
  k <- data.table(cell_id = ids)[, c("sl", "fov", "cid") := tstrsplit(cell_id, "_", keep = 2:4)]
  stopifnot(all(as.integer(k$sl) == SLIDE[[sm]]))
  kf <- file.path(OUT, sprintf("keys_%s.txt", sm)); writeLines(paste(k$fov, k$cid, sep = ","), kf)
  f <- file.path(FLAT, sm, paste0(sm, "_exprMat_file.csv.gz"))
  ex <- fread(cmd = sprintf("zcat %s | awk -F, 'NR==FNR{k[$1\",\"$2]; next} FNR==1 || (($1\",\"$2) in k)' %s -", f, kf))
  unlink(kf)
  ex[, cell_id := sprintf("c_%d_%d_%d", SLIDE[[sm]], fov, cell_ID)]
  stopifnot(setequal(ex$cell_id, ids))
  g <- setdiff(names(ex), c("fov", "cell_ID", "cell_id"))
  M <- as(as.matrix(ex[, ..g]), "CsparseMatrix"); rownames(M) <- ex$cell_id
  M
}
X <- do.call(rbind, lapply(names(SLIDE), function(sm) read_counts(sm, cells[samp == sm]$cell_id)))
X <- X[cells$cell_id, ]
GA <- colnames(X)
NEG <- grep("^Negative", GA, value = TRUE)
neg <- Matrix::rowMeans(X[, NEG]); names(neg) <- rownames(X)
drop <- grepl("^Negative|^SystemControl", GA) | GA %in% c("CCL17", "CCL22")
fitc <- cells$fit
det  <- diff(X[fitc, !drop]@p) / sum(fitc)
G_USE <- GA[!drop][det >= 0.01]
stopifnot(all(PROG %in% G_USE))
cat(sprintf("cells: %d fit, %d classified afterwards; %d genes; mean negprobe per cell %.3f (fit)\n",
            sum(fitc), sum(!fitc), length(G_USE), mean(neg[fitc])))

Xf <- X[fitc, G_USE]; cf <- cells[fit == TRUE]; nf <- neg[fitc]

named <- function(v, ids) { if (is.null(names(v))) names(v) <- ids; v }   # clust/prob are named by cell in 2.0
ist <- function(x, ng, nc, seed) {
  set.seed(seed)
  o <- do.call(insitutype, c(list(x = x, neg = ng, assay_type = "rna", n_clusts = nc, reference_profiles = NULL), IST_ARGS))
  o$clust <- named(o$clust, rownames(x)); o$prob <- named(o$prob, rownames(x)); o
}
permute_within <- function(Xc, strata) {
  Xc <- as(Xc, "CsparseMatrix"); n <- nrow(Xc); grp <- split(seq_len(n), strata); newi <- Xc@i
  for (j in seq_len(ncol(Xc))) {
    a <- Xc@p[j] + 1L; b <- Xc@p[j + 1L]; if (b < a) next
    perm <- integer(n); for (gg in grp) perm[gg] <- gg[sample.int(length(gg))]
    newi[a:b] <- perm[Xc@i[a:b] + 1L] - 1L
  }
  sparseMatrix(i = newi + 1L, j = rep(seq_len(ncol(Xc)), diff(Xc@p)), x = Xc@x, dims = dim(Xc), dimnames = dimnames(Xc))
}

## ============================================================ 2. fit + gate
t0 <- Sys.time()
ifit <- ist(Xf, nf, N_CLUSTS, 1)
K <- ncol(ifit$profiles)
cat(sprintf("\nfit: %d clusters chosen from %s in %.1f min; mean confidence %.3f\n", K,
            paste(range(N_CLUSTS), collapse = "-"), as.numeric(difftime(Sys.time(), t0, units = "mins")), mean(ifit$prob)))
saveRDS(ifit, file.path(OUT, "insitutype_fit.rds"))

tcf <- Matrix::rowSums(Xf)
strata <- cut(tcf, unique(quantile(tcf, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)
## Gate statistic: mean per-cell log-likelihood gain of the K-cluster fit over ONE pooled
## profile (the size-weighted mean of the cluster profiles), on the same cells. Posterior
## confidence was the first choice and is useless here -- it saturates (0.997 real vs 0.999
## null in the smoke run). Nulls are fitted at the real data's K so the gain is comparable.
ll_gain <- function(o, x, ng) {
  w <- tabulate(match(o$clust, colnames(o$profiles)), ncol(o$profiles))
  ## two identical columns: insitutypeML drops a one-column profile matrix to a vector ("Not a matrix")
  pv <- as.vector(o$profiles %*% (w / sum(w)))
  pooled <- matrix(c(pv, pv), ncol = 2, dimnames = list(rownames(o$profiles), c("pooled", "pooled_copy")))
  one <- insitutypeML(x = x, neg = ng, assay_type = "rna", reference_profiles = pooled, align_genes = TRUE)
  L <- o$logliks[rownames(x), , drop = FALSE]
  mean(apply(L, 1, max) - one$logliks[rownames(x), 1])
}
gain_obs <- ll_gain(ifit, Xf, nf)
nul <- rbindlist(lapply(seq_len(N_NULL), function(b) {
  set.seed(5000 + b); xn <- permute_within(Xf, strata); fn <- ist(xn, nf, K, 5000 + b)
  data.table(null = b, K = ncol(fn$profiles), mean_prob = mean(fn$prob), ll_gain = ll_gain(fn, xn, nf))
}))
fwrite(nul, file.path(OUT, "gate_nulls.csv"))
stab <- rbindlist(lapply(seq_len(N_STAB), function(b) {
  set.seed(6000 + b); sub <- sort(sample(nrow(Xf), floor(0.8 * nrow(Xf))))
  fs <- ist(Xf[sub, ], nf[sub], K, 6000 + b)
  data.table(rep = b, ari = mclust::adjustedRandIndex(fs$clust, ifit$clust[rownames(Xf)[sub]]))
}))
fwrite(stab, file.path(OUT, "gate_stability.csv"))
gate <- data.table(K = K, ll_gain_per_cell = r3(gain_obs), null_ll_gain_max = r3(max(nul$ll_gain)),
                   null_ll_gain_median = r3(median(nul$ll_gain)), mean_prob = r3(mean(ifit$prob)),
                   null_mean_prob_max = r3(max(nul$mean_prob)), ari_median = r3(median(stab$ari)), ari_min = r3(min(stab$ari)))
gate[, pass := ll_gain_per_cell > null_ll_gain_max & ari_median >= ARI_MIN]
fwrite(gate, file.path(OUT, "gate.csv")); cat("\ngate C:\n"); print(gate)

cf[, ist := ifit$clust[cf$cell_id]]; cf[, ist_prob := ifit$prob[cf$cell_id]]
stopifnot(!anyNA(cf$ist))

## ---- classify everything else against the fitted profiles
xo <- cells[fit == FALSE]
if (nrow(xo)) {
  ml <- insitutypeML(x = X[xo$cell_id, G_USE], neg = neg[xo$cell_id], assay_type = "rna",
                     reference_profiles = ifit$profiles, align_genes = TRUE)
  ml$clust <- named(ml$clust, xo$cell_id); ml$prob <- named(ml$prob, xo$cell_id)
  xo[, `:=`(ist = ml$clust[cell_id], ist_prob = ml$prob[cell_id])]
}
lab <- rbind(cf[, .(cell_id, ist, ist_prob)], if (nrow(xo)) xo[, .(cell_id, ist, ist_prob)])
cells <- merge(cells, lab, by = "cell_id", all.x = TRUE)
cfit <- cells[fit == TRUE]

## ============================================================ 3. readouts
cmp <- data.table(ari_vs_armA = r3(mclust::adjustedRandIndex(cfit$ist, cfit$cl)))
fwrite(cmp, file.path(OUT, "ari_vs_armA.csv"))
xt <- cfit[, .N, by = .(ist, cl)][, pct_of_ist := r3(100 * N / sum(N)), by = ist]
fwrite(xt[order(ist, -N)], file.path(OUT, "crosstab_vs_armA.csv"))
cat(sprintf("\nARI vs step-39 arm A clusters: %.3f\n", cmp$ari_vs_armA))

fovs <- sort(unique(cfit$fov_id))
boot_w <- function() tabulate(match(sample(fovs, replace = TRUE), fovs), length(fovs))
agg <- cfit[, .(n = .N, n_src = sum(role == "source")), by = .(ist, fov_id)]
share <- function(ww) { a <- copy(agg)[, w := ww[match(fov_id, fovs)]]
  tot <- a[, sum(w * n_src) / sum(w * n)]; a[, .(enr = (sum(w * n_src) / sum(w * n)) / tot), keyby = ist]$enr }
enr_obs <- share(rep(1, length(fovs))); enr_bt <- replicate(N_BOOT, share(boot_w()))

pp <- merge(cfit[role == "source", .(pair_id, src_id = cell_id, k_s = ist, fov_id)],
            cfit[role == "control", .(pair_id, ctl_id = cell_id, k_c = ist)], by = "pair_id")
ps <- pp[, .N, by = k_s][, p := N / sum(N)]; pc <- pp[, .N, by = k_c][, p := N / sum(N)]
conc <- data.table(pairs = nrow(pp), observed = r3(mean(pp$k_s == pp$k_c)),
                   expected_independent = r3(sum(ps$p * pc$p[match(ps$k_s, pc$k_c)], na.rm = TRUE)))
conc[, ratio := r3(observed / expected_independent)]
fwrite(conc, file.path(OUT, "pair_concordance.csv"))

## distinctive genes from the fitted (background-subtracted) profiles
P <- ifit$profiles
top <- rbindlist(lapply(colnames(P), function(k) {
  oth <- apply(P[, setdiff(colnames(P), k), drop = FALSE], 1, max)
  data.table(ist = k, gene = rownames(P), mean = P[, k], log2_vs_max_other = log2((P[, k] + 0.01) / (oth + 0.01)))[mean >= 0.05][order(-log2_vs_max_other)][1:30]
}))
fwrite(top[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "cluster_genes.csv"))

ctx <- cfit[, .(n = .N, n_source = sum(role == "source"), prob_med = r3(median(ist_prob)),
                src_depth0_med = as.numeric(median(depth0[role == "source"])),
                ctl_depth0_med = as.numeric(median(depth0[role == "control"])),
                src_ge50 = sum(role == "source" & chemo_ct >= 50),
                pct_hotspot = r3(100 * mean(region == "cHL_hotspot")),
                armA_modal = { t <- table(cl); paste0(names(t)[which.max(t)], " (", round(100 * max(t) / sum(t)), "%)") }),
            keyby = ist]
ctx[, `:=`(enrichment = r3(enr_obs), enr_lo = r3(apply(enr_bt, 1, quantile, 0.025, na.rm = TRUE)),
           enr_hi = r3(apply(enr_bt, 1, quantile, 0.975, na.rm = TRUE)), p_boot = signif(apply(log(enr_bt), 1, pboot), 2))]
ctx[, q_boot := signif(p.adjust(p_boot, "BH"), 2)]
ctx <- merge(ctx, pp[, .(pct_ctl_same_cluster = r3(100 * mean(k_s == k_c))), keyby = .(ist = k_s)], by = "ist", all.x = TRUE)
ctx <- merge(ctx, top[, .(top_genes = paste(head(gene, 10), collapse = " ")), by = ist], by = "ist")
fwrite(ctx, file.path(OUT, "clusters.csv"))
cat(sprintf("\npair concordance %.3f vs %.3f independent (ratio %.2f)\nclusters:\n", conc$observed, conc$expected_independent, conc$ratio))
print(ctx[, .(ist, n, n_source, enrichment, enr_lo, enr_hi, q_boot, prob_med, src_depth0_med, src_ge50, pct_ctl_same_cluster, armA_modal, top_genes)])

## programme genes, sources vs their own controls
Ps <- as.matrix(X[pp$src_id, PROG]); Pc <- as.matrix(X[pp$ctl_id, PROG])
pp[, `:=`(tc_s = cells$tc[match(src_id, cells$cell_id)], tc_c = cells$tc[match(ctl_id, cells$cell_id)])]
prog_ratio <- function(idx, w) { ws <- w[idx]
  os <- colSums(Ps[idx, , drop = FALSE] * ws); rc <- colSums(Pc[idx, , drop = FALSE] * ws) / sum(pp$tc_c[idx] * ws)
  log2((os + 0.5) / (rc * sum(pp$tc_s[idx] * ws) + 0.5)) }
prog <- rbindlist(lapply(sort(unique(pp$k_s)), function(k) {
  idx <- which(pp$k_s == k); o <- prog_ratio(idx, rep(1, nrow(pp)))
  bt <- replicate(N_BOOT, prog_ratio(idx, boot_w()[match(pp$fov_id, fovs)]))
  data.table(ist = k, gene = PROG, pairs = length(idx), log2_src_vs_ctl = o,
             lo = apply(bt, 1, quantile, 0.025, na.rm = TRUE), hi = apply(bt, 1, quantile, 0.975, na.rm = TRUE), p_boot = apply(bt, 1, pboot))
}))[, q_boot := p.adjust(p_boot, "BH")]
fwrite(prog[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "cluster_programme.csv"))

## AV's scores
rv_test <- function(d, what) {
  tab <- d[, .(n = .N, mean_score = r3(mean(hrs_confidence)), ge4 = r3(mean(hrs_confidence >= 4)),
               depth0_med = as.numeric(median(depth0))), keyby = ist][, what := what]
  dd <- d[ist %in% tab[n >= 5]$ist][, grp := factor(ist)]
  ok <- uniqueN(dd$grp) >= 2
  list(tab = tab, test = data.table(what = what, n = nrow(dd), groups = uniqueN(dd$grp),
    kruskal_p = if (ok) kruskal.test(hrs_confidence ~ grp, dd)$p.value else NA_real_,
    depth_adjusted_F_p = if (ok) anova(lm(hrs_confidence ~ log(depth0), dd), lm(hrs_confidence ~ log(depth0) + grp, dd))$`Pr(>F)`[2] else NA_real_))
}
rvc <- cells[!is.na(hrs_confidence) & adequate == "yes" & samp == "IB1" & !is.na(ist)]
r1 <- rv_test(rvc[rv_kind == "candidate"], "IB1 candidates"); r2 <- rv_test(rvc[rv_kind == "control"], "IB1 controls")
fwrite(rbind(r1$tab, r2$tab), file.path(OUT, "review_by_cluster.csv")); fwrite(rbind(r1$test, r2$test), file.path(OUT, "review_cluster_tests.csv"))
cat("\nAV's adequate scores by InSituType cluster:\n"); print(rbind(r1$tab, r2$tab)); print(rbind(r1$test, r2$test))

rb <- cells[samp == "RB1" & role %in% c("source", "control"), .(n = .N, prob_med = r3(median(ist_prob))), keyby = .(role, ist)]
rb[, pct := r3(100 * n / sum(n)), by = role]; fwrite(rb, file.path(OUT, "rb1_classified.csv"))
cat("\nRB1 classified:\n"); print(rb)

fwrite(cells[, .(cell_id, samp, role, pair_id, fit, cl, ist, ist_prob)], file.path(OUT, "cells_ist.csv.gz"))

## ============================================================ 4. figures
SURF <- "#fcfcfb"; INK2 <- "#52514e"; MUTED <- "#898781"; GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"
theme_viz <- function(base = 11) theme_minimal(base_size = base) +
  theme(plot.background = element_rect(fill = SURF, colour = NA), panel.background = element_rect(fill = SURF, colour = NA),
        panel.grid.major = element_line(colour = GRID, linewidth = .25), panel.grid.minor = element_blank(),
        axis.text = element_text(colour = MUTED, size = base - 2), axis.title = element_text(colour = INK2, size = base - 1),
        plot.title = element_text(face = "bold", size = base + 1), plot.subtitle = element_text(colour = INK2, size = base - 2),
        legend.position = "top", legend.justification = "left")
sf <- function(n, p, w, h) { ggsave(file.path(FIG, n), p, width = w, height = h, dpi = 150, bg = SURF); cat("wrote", file.path(FIG, n), "\n") }
p_x <- ggplot(xt, aes(factor(cl), ist, fill = pct_of_ist)) + geom_tile(colour = SURF, linewidth = .6) +
  geom_text(aes(label = N), size = 2.6, colour = ifelse(xt$pct_of_ist > 50, "white", INK2)) +
  scale_fill_gradient(low = "#eef3fa", high = "#0b3d7a", name = "% of InSituType cluster") +
  labs(x = "step-39 arm A cluster (Leiden)", y = "InSituType cluster", title = "Do the two methods find the same groups?",
       subtitle = sprintf("IB1 fit cells; ARI %.2f", cmp$ari_vs_armA)) + theme_viz() + theme(panel.grid = element_blank())
sf("crosstab_vs_armA.png", p_x, 7.5, 1.8 + 0.35 * K)
p_e <- ggplot(ctx, aes(ist, enrichment)) + geom_hline(yintercept = 1, colour = AXIS) +
  geom_pointrange(aes(ymin = enr_lo, ymax = enr_hi), colour = "#0b3d7a", size = .3) +
  scale_y_continuous(trans = "log2", breaks = c(0.125, 0.25, 0.5, 1, 2, 4)) +
  labs(x = "InSituType cluster", y = "source share / overall (log2 axis)", title = "Which InSituType clusters are made of sources?",
       subtitle = "95% FOV-bootstrap interval") + theme_viz()
sf("enrichment.png", p_e, 7, 4)
cat("wrote", OUT, "\n")
