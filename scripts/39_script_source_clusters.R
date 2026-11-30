## ============================================================================
## Step 39 -- Unsupervised structure among the chemokine-source cells, chemokines left out.
##
## QUESTION. Steps 28-38 characterised the CCL17/CCL22 sources only through chosen genes
## (IL13, BATF3, TNFRSF8, ...) against depth-matched dim cells. Is there a transcriptome-
## wide programme that separates a subset of the sources -- one an HRS cell would carry --
## when the defining genes are removed and the method models sparse counts?
##
## DESIGN (fixed before running)
##   units     IB1 sources >= 20 CCL17+CCL22 counts (matched tier, defect-free), each paired
##             with ONE dim cell (<= 9 counts) from the SAME 100 um bin, nearest in depth0 and
##             within 1.25x (fallback: same FOV; brightest sources pick first, no reuse).
##             The pair shares a neighbourhood, so whatever separates sources from their own
##             controls is not neighbourhood composition -- the leakage guard (fact 6).
##             Fitted on IB1 only: a joint fit with RB1 separates SAMPLE (step 19).
##             RB1 sources (>= 10; it has few >= 20) + their controls, and every reviewed
##             cell (step 38) outside the fit set, are PROJECTED and labelled by kNN vote.
##   genes     all panel genes minus CCL17, CCL22, Negative*, SystemControl*; detected in
##             >= 1% of fit cells. Sensitivity: also minus immunoglobulin genes (^IG[HKL]),
##             the strongest leaking transcripts (fact 6).
##   arm A     analytic Pearson residuals under a quasi-Poisson model (scPearsonPCA), top
##             1,000 genes by residual SD, 30 PCs -> 20-NN Jaccard SNN graph -> Leiden
##             (modularity) at resolutions 0.2-1.6.
##   gate A    a resolution PASSES if (a) its modularity beats all 20 nulls -- each null
##             permutes every gene independently across cells WITHIN depth deciles (same
##             sparsity, same depth relation, no co-expression) and reruns the whole pipeline
##             including gene selection -- and (b) median ARI >= 0.7 over 10 Leiden runs on
##             80% subsamples. The reported resolution is the HIGHEST passing one whose
##             next-lower neighbour also passes (step 31: one k scraping a null is not
##             structure).
##   arm B     fastTopics Poisson NMF / grade-of-membership, k = 6 and 10. Mixtures, so a
##             source's neighbour-derived transcripts land in a lineage topic instead of
##             forcing a cluster.
##   readouts  per cluster / topic: source vs control share (FOV bootstrap); pair concordance
##             (does a source land with its own bin-matched control? if clusters are
##             neighbourhoods it will); the step-28 programme genes, sources vs THEIR controls;
##             depth, area, region, step-35 composite membership; and -- the external check
##             nothing here saw -- AV's step-38 scores across clusters / topics, with depth
##             in the model (step 38: depth carries the score).
##
## Region is still the unit of inference (FOV bootstrap); n = 1 patient.
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   sbatch --mem=64G --cpus-per-task=8 --time=4:00:00 \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/39_script_source_clusters.R [smoke]
## ============================================================================
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(igraph)
  library(scPearsonPCA); library(ggplot2); library(patchwork)
})

args  <- commandArgs(trailingOnly = TRUE)
SMOKE <- "smoke" %in% args
NCPU  <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
OUT   <- if (SMOKE) "output/39_source_clusters_smoke" else "output/39_source_clusters"
FIG   <- file.path(OUT, "figures"); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
FLAT  <- "input/CosMx/export1/flatFiles"
SLIDE <- c(IB1 = 2L, RB1 = 1L)     # c_2_ = IB1, c_1_ = RB1 (CLAUDE.md); checked against samp
SRC_MIN   <- c(IB1 = 20L, RB1 = 10L)
CTRL_MAX  <- 9L
MATCH_TOL <- log(1.25)
MIN_DET <- 0.01; N_HVG <- 1000L; NPC <- 30L; KNN <- 20L
RES     <- if (SMOKE) c(0.4, 1.0) else c(0.2, 0.3, 0.5, 0.8, 1.2, 1.6)
N_NULL  <- if (SMOKE) 2L else 20L
N_STAB  <- if (SMOKE) 2L else 10L
ARI_MIN <- 0.7
K_TOPICS   <- if (SMOKE) 4L else c(6L, 10L)
TOPIC_ITER <- if (SMOKE) 5L else 100L
N_BOOT  <- if (SMOKE) 20L else 1000L
PROG <- c("IL13", "BATF3", "TNFRSF8", "IRF4", "LTA", "CCR7", "LAMP3", "CD40", "CD83",
          "CD3E", "CD3D", "CD79A", "MS4A1", "LYZ", "CD68")
set.seed(39)
r3 <- function(x) round(x, 3)
pboot <- function(x) { x <- x[is.finite(x)]; n <- length(x)
  min(1, 2 * min((1 + sum(x <= 0)) / (1 + n), (1 + sum(x >= 0)) / (1 + n))) }
cat(sprintf("step 39%s, %d cpus\n", if (SMOKE) " SMOKE" else "", NCPU))

## ============================================================ 1. cells and pairs
src <- fread("output/29_bright_cells/source_cells.csv.gz", select = c("cell_id", "samp", "chemo", "hrs_score"))
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "fov_id", "region", "bx", "by_", "is_defect", "tier_matched",
                        "nCount_RNA", "Area.um2", "chemo_ct", "f_B", "f_T", "f_myeloid",
                        "d_hot_um", "d_fl_um", "lineage"))
reg <- reg[tier_matched == TRUE & is_defect == FALSE]
reg[, depth0 := nCount_RNA - chemo_ct]
s <- merge(src[chemo >= SRC_MIN[samp]], reg, by = "cell_id", suffixes = c("_src", ""))
stopifnot(all(s$samp == s$samp_src), all(s$chemo == s$chemo_ct))
if (SMOKE) s <- rbind(s[samp == "IB1"][sample(.N, 800)], s[samp == "RB1"][sample(.N, 150)])
cat(sprintf("sources: %s\n", paste(s[, .N, by = samp][, sprintf("%s %d", samp, N)], collapse = ", ")))
pool <- reg[chemo_ct <= CTRL_MAX & depth0 > 0 & !cell_id %in% src$cell_id]

match_controls <- function(S, P) {
  S <- S[order(-chemo)]
  ld <- log(P$depth0); used <- logical(nrow(P))
  by_bin <- split(seq_len(nrow(P)), paste(P$bx, P$by_))
  by_fov <- split(seq_len(nrow(P)), P$fov_id)
  pick <- function(cand, l) {
    if (is.null(cand)) return(NA_integer_)
    cand <- cand[!used[cand]]; if (!length(cand)) return(NA_integer_)
    d <- abs(ld[cand] - l); j <- which.min(d)
    if (d[j] <= MATCH_TOL) cand[j] else NA_integer_
  }
  ctl <- rep(NA_integer_, nrow(S)); how <- rep("none", nrow(S))
  for (i in seq_len(nrow(S))) {
    l <- log(S$depth0[i])
    j <- pick(by_bin[[paste(S$bx[i], S$by_[i])]], l)
    if (!is.na(j)) how[i] <- "bin" else {
      j <- pick(by_fov[[as.character(S$fov_id[i])]], l); if (!is.na(j)) how[i] <- "fov" }
    if (!is.na(j)) { used[j] <- TRUE; ctl[i] <- j }
  }
  data.table(src_id = S$cell_id, ctl_id = P$cell_id[ctl], how = how)
}
pairs <- rbindlist(lapply(names(SLIDE), function(sm) match_controls(s[samp == sm], pool[samp == sm])[, samp := sm]))
pairs[, pair_id := .I]
msum <- pairs[, .(sources = .N, bin = sum(how == "bin"), fov = sum(how == "fov"), unmatched = sum(how == "none")), by = samp]
fwrite(msum, file.path(OUT, "matching.csv")); cat("\ncontrol matching:\n"); print(msum)

rv <- fread("output/38_pathology_review/review_cells.csv",
            select = c("cell_id", "samp", "kind", "stratum", "adequate", "hrs_confidence", "repeat_of"),
            colClasses = list(character = c("adequate", "repeat_of")))
rv <- rv[repeat_of == ""][, repeat_of := NULL]     # originals only; the planned repeats feed agreement, not scores
stopifnot(!anyDuplicated(rv$cell_id))
cells <- rbind(
  reg[pairs[, .(cell_id = src_id, pair_id)], on = "cell_id"][, role := "source"],
  reg[pairs[!is.na(ctl_id), .(cell_id = ctl_id, pair_id)], on = "cell_id"][, role := "control"])
extra <- reg[cell_id %in% setdiff(rv$cell_id, cells$cell_id)][, `:=`(pair_id = NA_integer_, role = "review_only")]
cat(sprintf("reviewed cells: %d, already in the pair set %d, added %d, not in the matched defect-free tier %d\n",
            nrow(rv), sum(rv$cell_id %in% cells$cell_id), nrow(extra),
            sum(!rv$cell_id %in% c(cells$cell_id, extra$cell_id))))
cells <- rbind(cells, extra)
cells[, fit := samp == "IB1" & role %in% c("source", "control")]
cells <- merge(cells, rv[, .(cell_id, rv_kind = kind, rv_stratum = stratum, adequate, hrs_confidence)],
               by = "cell_id", all.x = TRUE)

## ============================================================ 2. counts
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
GENES_ALL <- colnames(X)
drop <- grepl("^Negative|^SystemControl", GENES_ALL) | GENES_ALL %in% c("CCL17", "CCL22")
IG   <- grep("^IG[HKL]", GENES_ALL, value = TRUE)
stopifnot(all(PROG %in% GENES_ALL))
fitc <- cells$fit
det  <- diff(X[fitc, !drop]@p) / sum(fitc)
G_USE <- colnames(X)[!drop][det >= MIN_DET]
cells[, tc := Matrix::rowSums(X[, G_USE])]
cat(sprintf("\ngenes: %d on panel, %d after dropping chemokines/controls, %d detected in >= %.0f%% of fit cells (%d Ig genes among them)\n",
            length(GENES_ALL), sum(!drop), length(G_USE), 100 * MIN_DET, sum(G_USE %in% IG)))
cat(sprintf("tc vs depth0 (fit cells): Spearman %.3f\n", cor(cells[fit == TRUE]$tc, cells[fit == TRUE]$depth0, method = "spearman")))

## ============================================================ 3. arm A: residual PCA + Leiden
emb_of <- function(o) {
  if (is.matrix(o)) return(o)
  if (!is.null(o$cell.embeddings)) return(as.matrix(o$cell.embeddings))
  r <- if (!is.null(o$reduction.data)) o$reduction.data else o
  if (isS4(r)) return(as.matrix(r@cell.embeddings))
  stop("unrecognised PCA return")
}
pca_pipeline <- function(Xc) {                      # cells x genes
  x  <- as(t(Xc), "CsparseMatrix"); tc <- Matrix::colSums(x)
  keep <- tc > 0; x <- x[, keep]; tc <- tc[keep]
  gr <- gene_frequency(x)
  sds <- sparse_quasipoisson_pca_seurat(x, totalcounts = tc, grate = gr, only_return_sds = TRUE,
                                        verbose = FALSE, ncores = NCPU)$sd.pearson_residual
  hv <- names(sort(sds, decreasing = TRUE))[seq_len(min(N_HVG, length(sds)))]
  p  <- sparse_quasipoisson_pca_seurat(x[hv, ], totalcounts = tc, grate = gr[hv], npcs = NPC,
                                       verbose = FALSE, ncores = NCPU, scale.max = 10)
  e <- emb_of(p); rownames(e) <- colnames(x)
  list(pca = p, emb = e, hv = hv, sds = sds)
}
snn_graph <- function(E, k = KNN) {
  n  <- nrow(E); nn <- RANN::nn2(E, k = k + 1)$nn.idx
  A  <- sparseMatrix(i = rep(seq_len(n), k + 1), j = as.vector(nn), x = 1, dims = c(n, n))
  S  <- as(as(tcrossprod(A), "generalMatrix"), "CsparseMatrix")
  S@x <- S@x / (2 * (k + 1) - S@x); S@x[S@x < 1 / 15] <- 0
  diag(S) <- 0; S <- drop0(S)
  graph_from_adjacency_matrix(S, mode = "undirected", weighted = TRUE, diag = FALSE)
}
leiden <- function(g, r, seed = 1) {
  set.seed(seed)
  cl <- cluster_leiden(g, objective_function = "modularity", resolution = r, n_iterations = -1)
  m <- as.integer(membership(cl))
  list(m = m, Q = modularity(g, m, weights = E(g)$weight, resolution = r))
}
relabel <- function(m) { o <- order(-tabulate(m)); match(m, o) }   # 1 = largest
permute_within <- function(Xc, strata) {            # each gene permuted independently within strata
  Xc <- as(Xc, "CsparseMatrix"); n <- nrow(Xc); grp <- split(seq_len(n), strata)
  newi <- Xc@i
  for (j in seq_len(ncol(Xc))) {
    a <- Xc@p[j] + 1L; b <- Xc@p[j + 1L]
    if (b < a) next
    perm <- integer(n); for (gg in grp) perm[gg] <- gg[sample.int(length(gg))]
    newi[a:b] <- perm[Xc@i[a:b] + 1L] - 1L
  }
  sparseMatrix(i = newi + 1L, j = rep(seq_len(ncol(Xc)), diff(Xc@p)), x = Xc@x, dims = dim(Xc), dimnames = dimnames(Xc))
}

Xf  <- X[fitc, G_USE]
cf  <- cells[fit == TRUE]
t0 <- Sys.time()
pa  <- pca_pipeline(Xf)
stopifnot(identical(rownames(pa$emb), cf$cell_id))
g   <- snn_graph(pa$emb)
obs <- lapply(RES, function(r) leiden(g, r))
cat(sprintf("\narm A fit: %d cells, %d HVGs, PCA+graph+Leiden in %.1f min\n", nrow(cf), length(pa$hv),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
fwrite(data.table(gene = names(pa$sds), sd_resid = pa$sds, hvg = names(pa$sds) %in% pa$hv)[order(-sd_resid)],
       file.path(OUT, "gene_residual_sd.csv"))

## nulls
strata <- cut(cf$tc, unique(quantile(cf$tc, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)
nullQ <- rbindlist(lapply(seq_len(N_NULL), function(b) {
  set.seed(1000 + b)
  pn <- pca_pipeline(permute_within(Xf, strata)); gn <- snn_graph(pn$emb)
  rbindlist(lapply(RES, function(r) { o <- leiden(gn, r, b); data.table(null = b, res = r, Q = o$Q, n_clust = max(o$m)) }))
}))
fwrite(nullQ, file.path(OUT, "gate_nulls.csv"))
## stability
stab <- rbindlist(lapply(seq_along(RES), function(i) rbindlist(lapply(seq_len(N_STAB), function(b) {
  set.seed(2000 + b); sub <- sort(sample(nrow(cf), floor(0.8 * nrow(cf))))
  m <- leiden(snn_graph(pa$emb[sub, ]), RES[i], b)$m
  data.table(res = RES[i], rep = b, ari = mclust::adjustedRandIndex(m, obs[[i]]$m[sub]))
}))))
fwrite(stab, file.path(OUT, "gate_stability.csv"))
gate <- data.table(res = RES, n_clust = sapply(obs, function(o) max(o$m)), Q = sapply(obs, `[[`, "Q"))
gate <- merge(gate, nullQ[, .(null_Q_median = median(Q), null_Q_max = max(Q), null_n_clust = median(n_clust)), by = res], by = "res")
gate <- merge(gate, stab[, .(ari_median = median(ari), ari_min = min(ari)), by = res], by = "res")
gate[, p_null := sapply(seq_len(.N), function(i) (1 + sum(nullQ[res == gate$res[i]]$Q >= Q[i])) / (1 + N_NULL))]
gate[, pass := Q > null_Q_max & ari_median >= ARI_MIN]
gate[, pass_with_lower := pass & shift(pass, fill = FALSE)]
R_STAR <- if (any(gate$pass_with_lower)) max(gate[pass_with_lower == TRUE]$res) else NA_real_
GATE_OK <- !is.na(R_STAR)
if (!GATE_OK) R_STAR <- if (any(gate$pass)) max(gate[pass == TRUE]$res) else min(RES)
gate[, chosen := res == R_STAR]
fwrite(gate, file.path(OUT, "gate.csv"))
cat("\ngate (modularity vs within-depth-decile permutation null; subsample ARI):\n"); print(gate[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)])
cat(sprintf("chosen resolution %.2f -- gate %s\n", R_STAR, if (GATE_OK) "PASSED (with its lower neighbour)" else "NOT PASSED: clusters below are descriptive only"))

cf[, cl := relabel(obs[[match(R_STAR, RES)]]$m)]
for (i in seq_along(RES)) set(cf, j = sprintf("cl_r%s", RES[i]), value = obs[[i]]$m)

## ---- projection of RB1 and review-only cells
xo_cells <- cells[fit == FALSE]
if (nrow(xo_cells)) {
  xo <- as(t(X[xo_cells$cell_id, G_USE]), "CsparseMatrix")
  pr <- project_sparse_quasipoisson_pca_seurat(xo, pa$pca, totalcounts = xo_cells$tc, ncores = NCPU, verbose = FALSE)
  eo <- emb_of(pr); rownames(eo) <- xo_cells$cell_id
  nn <- RANN::nn2(pa$emb, eo, k = KNN)$nn.idx
  lab <- matrix(cf$cl[nn], nrow = nrow(nn))
  vote <- apply(lab, 1, function(v) { t <- tabulate(v, nbins = max(cf$cl)); c(which.max(t), max(t) / length(v)) })
  xo_cells[, `:=`(cl = vote[1, ], vote_share = vote[2, ])]
} else eo <- NULL
cf[, vote_share := NA_real_]
lab_all <- rbind(cf[, .(cell_id, cl, vote_share, projected = FALSE)],
                 if (nrow(xo_cells)) xo_cells[, .(cell_id, cl, vote_share, projected = TRUE)])
cells <- merge(cells, lab_all, by = "cell_id", all.x = TRUE)

## ---- UMAP (fit) + transform (projected)
um <- uwot::umap(pa$emb, n_neighbors = 30, min_dist = 0.1, metric = "cosine", n_threads = NCPU, ret_model = TRUE, seed = 39)
U <- data.table(cell_id = cf$cell_id, umap1 = um$embedding[, 1], umap2 = um$embedding[, 2])
if (!is.null(eo)) { uo <- uwot::umap_transform(eo, um, n_threads = NCPU)
  U <- rbind(U, data.table(cell_id = rownames(eo), umap1 = uo[, 1], umap2 = uo[, 2])) }
cells <- merge(cells, U, by = "cell_id", all.x = TRUE)

## ============================================================ 4. arm A readouts
cfit <- cells[fit == TRUE]
fovs <- sort(unique(cfit$fov_id))
boot_w <- function() tabulate(match(sample(fovs, replace = TRUE), fovs), length(fovs))

## composition: source share per cluster, FOV bootstrap
agg <- cfit[, .(n = .N, n_src = sum(role == "source")), by = .(cl, fov_id)]
share <- function(ww) { a <- copy(agg)[, w := ww[match(fov_id, fovs)]]
  tot <- a[, sum(w * n_src) / sum(w * n)]
  a[, .(enr = (sum(w * n_src) / sum(w * n)) / tot), keyby = cl]$enr }
enr_obs <- share(rep(1, length(fovs)))
enr_bt  <- replicate(N_BOOT, share(boot_w()))
## a cluster absent from a resample gives NaN; those draws are dropped
ctx <- cfit[, .(n = .N, n_source = sum(role == "source"), n_control = sum(role == "control"),
                src_depth0_med = as.numeric(median(depth0[role == "source"])),
                ctl_depth0_med = as.numeric(median(depth0[role == "control"])),
                src_area_med = r3(median(Area.um2[role == "source"])),
                src_chemo_med = as.numeric(median(chemo_ct[role == "source"])),
                src_ge50 = sum(role == "source" & chemo_ct >= 50),
                pct_hotspot = r3(100 * mean(region == "cHL_hotspot")),
                pct_FL = r3(100 * mean(region %like% "FL")),
                f_B = r3(mean(f_B, na.rm = TRUE)), f_T = r3(mean(f_T, na.rm = TRUE)),
                f_myeloid = r3(mean(f_myeloid, na.rm = TRUE)),
                d_hot_med = r3(median(d_hot_um, na.rm = TRUE)),
                lineage_top = names(sort(table(lineage), decreasing = TRUE))[1]), keyby = cl]
ctx[, `:=`(enrichment = r3(enr_obs), enr_lo = r3(apply(enr_bt, 1, quantile, 0.025, na.rm = TRUE)),
           enr_hi = r3(apply(enr_bt, 1, quantile, 0.975, na.rm = TRUE)),
           p_boot = signif(apply(log(enr_bt), 1, pboot), 2))]
ctx[, q_boot := signif(p.adjust(p_boot, "BH"), 2)]

## composite membership (step 35, threshold 20; only step 35's FOVs are covered)
pa35 <- fread("output/35_giant_cells/polygon_assignments.csv.gz")[samp == "IB1" & thr == 20]
pa35[, comp_n := .N, by = .(fov, comp)]
cm <- merge(cfit[role == "source", .(cell_id, cl)], pa35[, .(cell_id, comp_n, has_nuc)], by = "cell_id")
ctx <- merge(ctx, cm[, .(src_in_step35 = .N, pct_multi_member = r3(100 * mean(comp_n >= 2)),
                         pct_dense_nucleus = r3(100 * mean(has_nuc))), keyby = cl], by = "cl", all.x = TRUE)

## pair concordance: does a source sit in the same cluster as its own bin-matched control?
pp <- merge(cfit[role == "source", .(pair_id, cl_s = cl, fov_id)], cfit[role == "control", .(pair_id, cl_c = cl)], by = "pair_id")
ps <- pp[, .N, by = cl_s][, p := N / sum(N)]; pc <- pp[, .N, by = cl_c][, p := N / sum(N)]
conc_exp <- sum(ps$p * pc$p[match(ps$cl_s, pc$cl_c)], na.rm = TRUE)
conc <- data.table(pairs = nrow(pp), observed = r3(mean(pp$cl_s == pp$cl_c)), expected_independent = r3(conc_exp))
conc[, ratio := r3(observed / expected_independent)]
fwrite(conc, file.path(OUT, "pair_concordance.csv"))
ctx <- merge(ctx, pp[, .(pct_ctl_same_cluster = r3(100 * mean(cl_s == cl_c))), keyby = .(cl = cl_s)], by = "cl", all.x = TRUE)
fwrite(ctx, file.path(OUT, "clusters.csv"))
cat(sprintf("\npair concordance: %.3f observed vs %.3f if source and control clustered independently (ratio %.2f)\n",
            conc$observed, conc$expected_independent, conc$ratio))
cat("\nclusters (enrichment = source share / overall source share):\n")
print(ctx[, .(cl, n, n_source, enrichment, enr_lo, enr_hi, q_boot, src_depth0_med, ctl_depth0_med, src_ge50,
              pct_hotspot, f_T, f_B, f_myeloid, pct_multi_member, pct_ctl_same_cluster)])

## markers: cp10k in cluster vs rest, all fit cells
Xg <- X[cfit$cell_id, G_USE]
mk <- rbindlist(lapply(sort(unique(cfit$cl)), function(k) {
  a <- cfit$cl == k
  ra <- Matrix::colSums(Xg[a, ]) / sum(cfit$tc[a]); rb <- Matrix::colSums(Xg[!a, ]) / sum(cfit$tc[!a])
  da <- diff(as(Xg[a, ], "CsparseMatrix")@p) / sum(a)
  data.table(cl = k, gene = G_USE, cp10k = 1e4 * ra, cp10k_rest = 1e4 * rb, det = da,
             log2fc = log2((1e4 * ra + 0.1) / (1e4 * rb + 0.1)))
}))
fwrite(mk[det >= 0.05][order(cl, -log2fc)][, .SD[1:min(.N, 40)], by = cl][, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)],
       file.path(OUT, "cluster_markers.csv"))
cat("\ntop markers per cluster (det >= 10%):\n")
print(mk[det >= 0.10][order(cl, -log2fc)][, .(top = paste(head(gene, 10), collapse = " ")), by = cl])

## programme: sources in cluster k vs THEIR OWN bin-matched controls (wherever those clustered)
pg <- merge(pp, cfit[role == "control", .(pair_id, ctl_id = cell_id)], by = "pair_id")
pg <- merge(pg, cfit[role == "source", .(pair_id, src_id = cell_id)], by = "pair_id")
Ps <- as.matrix(X[pg$src_id, PROG]); Pc <- as.matrix(X[pg$ctl_id, PROG])
pg[, `:=`(tc_s = cells$tc[match(src_id, cells$cell_id)], tc_c = cells$tc[match(ctl_id, cells$cell_id)])]
prog_ratio <- function(idx, w) {
  ws <- w[idx]; os <- colSums(Ps[idx, , drop = FALSE] * ws); rc <- colSums(Pc[idx, , drop = FALSE] * ws) / sum(pg$tc_c[idx] * ws)
  e <- rc * sum(pg$tc_s[idx] * ws); log2((os + 0.5) / (e + 0.5))
}
prog <- rbindlist(lapply(c(sort(unique(pg$cl_s)), 0L), function(k) {
  idx <- if (k == 0L) seq_len(nrow(pg)) else which(pg$cl_s == k)
  fw <- function(w) w[match(pg$fov_id, fovs)]
  o <- prog_ratio(idx, rep(1, nrow(pg)))
  bt <- replicate(N_BOOT, prog_ratio(idx, fw(boot_w())))
  data.table(cl = if (k == 0L) "all" else as.character(k), gene = PROG, pairs = length(idx), log2_src_vs_ctl = o,
             lo = apply(bt, 1, quantile, 0.025, na.rm = TRUE), hi = apply(bt, 1, quantile, 0.975, na.rm = TRUE),
             p_boot = apply(bt, 1, pboot))
}))
prog[cl != "all", q_boot := p.adjust(p_boot, "BH")]
## heterogeneity across clusters, per gene: does the source excess differ between clusters?
het <- rbindlist(lapply(PROG, function(gn) {
  d <- prog[cl != "all" & gene == gn]; sdo <- sd(d$log2_src_vs_ctl)
  perm <- replicate(if (SMOKE) 20L else 200L, { cls <- sample(pg$cl_s)
    sd(sapply(sort(unique(cls)), function(k) prog_ratio(which(cls == k), rep(1, nrow(pg)))[gn])) })
  data.table(gene = gn, sd_between = sdo, p_perm = (1 + sum(perm >= sdo)) / (1 + length(perm)))
}))[, q := p.adjust(p_perm, "BH")]
fwrite(prog[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "cluster_programme.csv"))
fwrite(het[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "cluster_programme_heterogeneity.csv"))
cat("\nprogramme heterogeneity across clusters (label-permutation of the source's cluster):\n"); print(het)

## ============================================================ 5. AV's scores by cluster
rev_tests <- function(d, label_col, what) {
  d <- d[!is.na(get(label_col))]
  out <- list(); if (nrow(d) < 10) return(NULL)
  tab <- d[, .(n = .N, mean_score = mean(hrs_confidence), ge4 = mean(hrs_confidence >= 4),
               depth0_med = as.numeric(median(depth0))), keyby = c(label_col)]
  keep <- tab[n >= 5][[label_col]]; dd <- d[get(label_col) %in% keep]
  dd[, grp := factor(get(label_col))]
  kw <- if (length(keep) >= 2) kruskal.test(hrs_confidence ~ grp, dd)$p.value else NA_real_
  f0 <- lm(hrs_confidence ~ log(depth0), dd); f1 <- lm(hrs_confidence ~ log(depth0) + grp, dd)
  pf <- if (length(keep) >= 2) anova(f0, f1)$`Pr(>F)`[2] else NA_real_
  list(table = tab[, what := what], test = data.table(what = what, n = nrow(dd), groups = length(keep),
                                                     kruskal_p = kw, depth_adjusted_F_p = pf))
}
rvc <- cells[!is.na(hrs_confidence) & adequate == "yes"]
r_ib1_c <- rev_tests(rvc[samp == "IB1" & rv_kind == "candidate"], "cl", "IB1 candidates")
r_ib1_k <- rev_tests(rvc[samp == "IB1" & rv_kind == "control"], "cl", "IB1 controls")
rev_tab  <- rbindlist(list(r_ib1_c$table, r_ib1_k$table), fill = TRUE)
rev_test <- rbindlist(list(r_ib1_c$test, r_ib1_k$test), fill = TRUE)
fwrite(rev_tab, file.path(OUT, "review_by_cluster.csv")); fwrite(rev_test, file.path(OUT, "review_cluster_tests.csv"))
cat("\nAV's adequate scores by cluster:\n"); print(rev_tab); print(rev_test)
cat("\nRB1 sources / controls by projected cluster (vote share median):\n")
rb <- cells[samp == "RB1" & role %in% c("source", "control"), .(n = .N, vote_med = r3(median(vote_share))), keyby = .(role, cl)]
rb[, pct := r3(100 * n / sum(n)), by = role]; print(rb); fwrite(rb, file.path(OUT, "rb1_projected.csv"))

## ============================================================ 6. sensitivity: no Ig genes
pn <- pca_pipeline(Xf[, setdiff(G_USE, IG)])
mn <- relabel(leiden(snn_graph(pn$emb), R_STAR)$m)
sens <- data.table(res = R_STAR, n_clust_primary = max(cf$cl), n_clust_noIg = max(mn),
                   ari_vs_primary = r3(mclust::adjustedRandIndex(mn, cf$cl)))
sens_enr <- data.table(cl_noIg = mn, src = cf$role == "source")[, .(n = .N, enrichment = r3(mean(src) / mean(cf$role == "source"))), keyby = cl_noIg]
fwrite(sens, file.path(OUT, "sensitivity_noIg.csv")); fwrite(sens_enr, file.path(OUT, "sensitivity_noIg_clusters.csv"))
cat("\nsensitivity without Ig genes:\n"); print(sens); print(sens_enr)
cells <- merge(cells, data.table(cell_id = cf$cell_id, cl_noIg = mn), by = "cell_id", all.x = TRUE)

## ============================================================ 7. arm B: topic model
topic_out <- list()
if (requireNamespace("fastTopics", quietly = TRUE)) {
  suppressPackageStartupMessages(library(fastTopics))
  if (requireNamespace("RcppParallel", quietly = TRUE)) RcppParallel::setThreadOptions(numThreads = NCPU)
  Xt <- X[cfit$cell_id, G_USE]
  for (K in K_TOPICS) {
    t0 <- Sys.time(); set.seed(39 + K)
    ft <- fit_topic_model(Xt, k = K, numiter.main = TOPIC_ITER, numiter.refine = TOPIC_ITER, verbose = "none")
    cat(sprintf("\ntopics k = %d fitted in %.1f min\n", K, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    saveRDS(ft, file.path(OUT, sprintf("topics_k%d.rds", K)))
    L <- ft$L; F <- ft$F; tn <- paste0("k", K, "_t", seq_len(K)); colnames(L) <- tn
    ## distinctive genes: log2 of F in this topic over the largest other topic
    dg <- rbindlist(lapply(seq_len(K), function(t) {
      oth <- if (K > 1) apply(F[, -t, drop = FALSE], 1, max) else 0
      data.table(topic = tn[t], gene = rownames(F), F = F[, t], log2_vs_max_other = log2((F[, t] + 1e-6) / (oth + 1e-6)))[F > 1e-4][order(-log2_vs_max_other)][1:30]
    }))
    fwrite(dg[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, sprintf("topics_k%d_genes.csv", K)))
    ## projection of everything else with F fixed
    Lo <- NULL
    if (nrow(xo_cells)) {
      Xn <- X[xo_cells$cell_id, G_USE]
      Lo <- tryCatch({
        fp <- multinom2poisson(ft)   # the fit carries s; passing X too is an error
        ## dimnames must agree across X, F and L or fastTopics refuses the fit
        L0 <- matrix(pmax(Matrix::rowSums(Xn), 1) / K, nrow(Xn), K, dimnames = list(rownames(Xn), colnames(fp$F)))
        i0 <- init_poisson_nmf(Xn, F = fp$F, L = L0, verbose = "none")
        fn <- fit_poisson_nmf(Xn, fit0 = i0, numiter = TOPIC_ITER, update.factors = integer(0), method = "scd", verbose = "none")
        poisson2multinom(fn)$L
      }, error = function(e) { cat("topic projection failed:", conditionMessage(e), "\n"); NULL })
      if (!is.null(Lo)) colnames(Lo) <- tn
    }
    LL <- data.table(cell_id = c(cfit$cell_id, if (!is.null(Lo)) xo_cells$cell_id), rbind(L, Lo))
    cells <- merge(cells, LL, by = "cell_id", all.x = TRUE)
    ## source vs own control, per topic, FOV bootstrap
    Ls <- L[match(pg$src_id, cfit$cell_id), , drop = FALSE]; Lc <- L[match(pg$ctl_id, cfit$cell_id), , drop = FALSE]
    dmean <- function(w) colSums((Ls - Lc) * w) / sum(w)
    fw <- function(w) w[match(pg$fov_id, fovs)]
    o <- dmean(rep(1, nrow(pg))); bt <- replicate(N_BOOT, dmean(fw(boot_w())))
    cs <- cfit[role == "source"]; Lsrc <- L[cfit$role == "source", , drop = FALSE]
    tc_tab <- data.table(topic = tn, mean_source = colMeans(Ls), mean_control = colMeans(Lc), diff = o,
                         lo = apply(bt, 1, quantile, 0.025), hi = apply(bt, 1, quantile, 0.975), p_boot = apply(bt, 1, pboot),
                         rho_depth_src = apply(Lsrc, 2, function(v) cor(v, log(cs$depth0), method = "spearman")),
                         rho_chemo_src = apply(Lsrc, 2, function(v) cor(v, log(cs$chemo_ct), method = "spearman")),
                         top_genes = sapply(tn, function(t) paste(head(dg[topic == t]$gene, 8), collapse = " ")))
    tc_tab[, q_boot := p.adjust(p_boot, "BH")]
    ## AV's scores: adequate IB1 candidates, loading with and without depth
    rr <- cells[samp == "IB1" & rv_kind == "candidate" & adequate == "yes" & !is.na(get(tn[1]))]
    tc_tab[, `:=`(review_n = nrow(rr),
                  rho_score = sapply(tn, function(t) if (nrow(rr) >= 10) cor(rr[[t]], rr$hrs_confidence, method = "spearman") else NA_real_),
                  p_score_given_depth = sapply(tn, function(t) if (nrow(rr) >= 10)
                    summary(lm(rr$hrs_confidence ~ log(rr$depth0) + rr[[t]]))$coefficients[3, 4] else NA_real_))]
    tc_tab[, q_score_given_depth := p.adjust(p_score_given_depth, "BH")]
    fwrite(tc_tab[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, sprintf("topics_k%d_contrast.csv", K)))
    cat(sprintf("topics k = %d: source minus own control, and AV's score:\n", K))
    print(tc_tab[, .(topic, diff = r3(diff), lo = r3(lo), hi = r3(hi), q_boot = signif(q_boot, 2),
                     rho_depth_src = r3(rho_depth_src), rho_score = r3(rho_score),
                     q_score_given_depth = signif(q_score_given_depth, 2), top_genes)])
    topic_out[[as.character(K)]] <- tc_tab
  }
} else cat("\nfastTopics not installed -- arm B skipped\n")

## ============================================================ 8. save + figures
fwrite(cells[, !c("tier_matched", "is_defect"), with = FALSE], file.path(OUT, "cells.csv.gz"))
saveRDS(list(emb = pa$emb, hv = pa$hv, R_STAR = R_STAR, GATE_OK = GATE_OK), file.path(OUT, "pca_fit.rds"))

SURF <- "#fcfcfb"; INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"; GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"
theme_viz <- function(base = 11) theme_minimal(base_size = base) +
  theme(plot.background = element_rect(fill = SURF, colour = NA), panel.background = element_rect(fill = SURF, colour = NA),
        panel.grid.major = element_line(colour = GRID, linewidth = .25), panel.grid.minor = element_blank(),
        axis.text = element_text(colour = MUTED, size = base - 2), axis.title = element_text(colour = INK2, size = base - 1),
        plot.title = element_text(colour = INK, face = "bold", size = base + 1), plot.subtitle = element_text(colour = INK2, size = base - 2),
        plot.caption = element_text(colour = MUTED, size = base - 3, hjust = 0), legend.position = "top", legend.justification = "left",
        legend.text = element_text(colour = INK2, size = base - 2), legend.title = element_text(colour = INK2, size = base - 2))
sf <- function(n, p, w, h) { ggsave(file.path(FIG, n), p, width = w, height = h, dpi = 150, bg = SURF); cat("wrote", file.path(FIG, n), "\n") }
CL_PAL <- c("#2a78d6", "#eb6834", "#1f9e89", "#c8507a", "#8a6bd1", "#b8a03a", "#4a4a4a", "#6fb3e0",
            "#f0a37c", "#7fc9b8", "#e39ab4", "#bba8ea")
cl_cols <- function(n) if (n <= length(CL_PAL)) CL_PAL[seq_len(n)] else grDevices::hcl.colors(n, "Dark 3")

## gate
gq <- rbind(gate[, .(res, Q, what = "observed")], nullQ[, .(res, Q, what = "null")])
p_g1 <- ggplot(gq, aes(factor(res), Q)) + geom_point(data = gq[what == "null"], colour = MUTED, size = 1.2, position = position_jitter(width = .12, seed = 1)) +
  geom_point(data = gq[what == "observed"], colour = "#2a78d6", size = 3) +
  labs(x = "Leiden resolution", y = "modularity", title = "Observed vs permutation null",
       subtitle = "grey: genes permuted independently within depth deciles, whole pipeline rerun") + theme_viz()
p_g2 <- ggplot(stab, aes(factor(res), ari)) + geom_hline(yintercept = ARI_MIN, colour = AXIS, linetype = 2) +
  geom_point(colour = "#2a78d6", size = 1.5, position = position_jitter(width = .12, seed = 1)) +
  labs(x = "Leiden resolution", y = "ARI vs full fit (80% subsample)", title = "Stability", subtitle = sprintf("dashed: pass line %.1f", ARI_MIN)) + theme_viz()
sf("gate.png", p_g1 + p_g2, 10, 4)

## UMAP
uf <- cells[fit == TRUE]; ncl <- max(uf$cl)
p_u1 <- ggplot(uf, aes(umap1, umap2, colour = factor(cl))) + geom_point(size = .3, alpha = .5) +
  scale_colour_manual(values = cl_cols(ncl), name = "cluster") + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  coord_equal() + labs(title = sprintf("Clusters (resolution %.2f)", R_STAR)) + theme_viz() + theme(axis.text = element_blank(), axis.title = element_blank())
p_u2 <- ggplot(uf[sample(.N)], aes(umap1, umap2, colour = role)) + geom_point(size = .3, alpha = .5) +
  scale_colour_manual(values = c(source = "#0b3d7a", control = "#c3c2b7"), name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  coord_equal() + labs(title = "Source vs bin-matched control") + theme_viz() + theme(axis.text = element_blank(), axis.title = element_blank())
p_u3 <- ggplot(uf[order(depth0)], aes(umap1, umap2, colour = log10(depth0))) + geom_point(size = .3) +
  scale_colour_gradient(low = "#dbe8f7", high = "#0b3d7a", name = "log10 depth0") + coord_equal() + labs(title = "Depth (chemokines excluded)") +
  theme_viz() + theme(axis.text = element_blank(), axis.title = element_blank())
ufs <- uf[role == "source"][order(chemo_ct)]
p_u4 <- ggplot(ufs, aes(umap1, umap2, colour = pmin(chemo_ct, 200))) + geom_point(size = .3) +
  scale_colour_gradient(low = "#dbe8f7", high = "#0b3d7a", name = "CCL17+CCL22 (capped 200)") + coord_equal() +
  labs(title = "Sources: chemokine count (not used in the fit)") + theme_viz() + theme(axis.text = element_blank(), axis.title = element_blank())
sf("umap.png", (p_u1 + p_u2) / (p_u3 + p_u4), 11, 10.5)

## enrichment
p_e <- ggplot(ctx, aes(factor(cl), enrichment)) + geom_hline(yintercept = 1, colour = AXIS) +
  geom_pointrange(aes(ymin = enr_lo, ymax = enr_hi), colour = "#0b3d7a", size = .3) +
  scale_y_continuous(trans = "log2", breaks = c(0.25, 0.5, 1, 2, 4)) +
  labs(x = "cluster", y = "source share / overall (log2 axis)", title = "Which clusters are made of sources?",
       subtitle = "95% FOV-bootstrap interval; 1 = same mix as the matched controls") + theme_viz()
sf("enrichment.png", p_e, 7, 4)

## programme heatmap (sources vs their own controls), diverging blue -> red
ph <- prog[cl != "all"]
lim <- max(abs(ph$log2_src_vs_ctl), na.rm = TRUE)
p_h <- ggplot(ph, aes(factor(gene, levels = PROG), factor(cl), fill = log2_src_vs_ctl)) + geom_tile(colour = SURF, linewidth = .6) +
  geom_text(aes(label = sprintf("%.1f", log2_src_vs_ctl)), size = 2.6, colour = INK) +
  scale_fill_gradient2(low = "#2a78d6", mid = "#f2f1ec", high = "#d6402a", midpoint = 0, limits = c(-lim, lim), name = "log2 source / own control") +
  labs(x = NULL, y = "cluster", title = "Programme genes: sources vs their bin-matched controls") +
  theme_viz() + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
sf("programme.png", p_h, 10, 1.6 + 0.35 * ncl)

## topics
for (K in names(topic_out)) {
  tt <- topic_out[[K]]
  p_t <- ggplot(tt, aes(diff, factor(topic, levels = rev(topic)))) + geom_vline(xintercept = 0, colour = AXIS) +
    geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#0b3d7a", size = .3) +
    geom_text(aes(x = max(hi) + 0.02, label = top_genes), hjust = 0, size = 2.6, colour = INK2) +
    scale_x_continuous(expand = expansion(mult = c(.05, 1.6))) +
    labs(x = "mean loading, source minus own control", y = NULL, title = sprintf("Topics (k = %s)", K),
         subtitle = "95% FOV-bootstrap interval; text = most distinctive genes") + theme_viz()
  sf(sprintf("topics_k%s.png", K), p_t, 11, 1.4 + 0.4 * as.integer(K))
}

## verdict
best <- ctx[order(-enrichment)][1]
verdict <- data.table(
  item = c("gate", "chosen_resolution", "clusters", "most_source_enriched_cluster", "its_enrichment", "its_interval",
           "pair_concordance_ratio", "programme_genes_heterogeneous_q<0.05", "AV_score_by_cluster_depth_adjusted_p"),
  value = c(if (GATE_OK) "PASSED" else "NOT PASSED", R_STAR, max(cf$cl), best$cl, best$enrichment,
            sprintf("[%s, %s]", best$enr_lo, best$enr_hi), conc$ratio,
            paste(het[q < 0.05]$gene, collapse = " "),
            { v <- if (nrow(rev_test)) rev_test[what == "IB1 candidates"]$depth_adjusted_F_p else numeric(0)
              if (length(v)) signif(v, 2) else NA }))
fwrite(verdict, file.path(OUT, "verdict.csv")); cat("\nverdict:\n"); print(verdict)
cat("wrote", OUT, "\n")
