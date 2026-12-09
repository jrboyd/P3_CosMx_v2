## ============================================================================
## Step 49 -- Where are IB1's T cells? A label-free T accounting and a DNA-only lymphocyte census.
##
## WHY. No per-cell T call is reliable (docs/claude/facts.md, fact 10): IB1 reads ~5% T under step 19
## (37,332 of 767,395 clean tier cells), implausibly low for cHL; argmax sees 35% of step-19 T cells and
## only 44.7% of argmax-T cells are step-19 T. Where the missing T cells went has never been measured.
## Candidates: QC-dropped cells, the over-fixation cluster `i` (59% of IB1's tier), untyped low-count
## cells, B-labelled cells. The H&E of the same sections (40x) is out for imaging; this step builds the
## RNA-independent half now from the DNA channel, so the H&E can test it later.
##
## MODES
##   cells   (CPU, ~64G) per-cell table for EVERY cell of both slides (step-01 BPCells matrices, 2.54M +
##           1.87M): category, labels, depth, T / B marker molecules; the label-free T ACCOUNTING.
##   fovs    FOV list (all FOVs of both slides, canvas origins) for the Cellpose census.
##   census  joins 49_nuclei_census.py's nuclei to cells; calibrates a lymphocyte-nucleus rule on
##           RNA-confident cells; counts lymphocyte-like nuclei by category, slide and FOV.
##   add `smoke` to any mode: 2 FOVs per slide, separate output directory.
##
## CATEGORIES (one per cell, in this order)
##   dropped_fov    qc_spatial_fovpx != "ok" (FOV edge cut, partial tissue, over-correlation)
##   dropped_qc     vendor qcCellsPassed FALSE
##   defect         symmetric tier, InSituType cluster `i` (over-fixation; is_defect in step 16)
##   T19 / B19 / niche19 / other19 / unlabelled19   clean tier cells by step-19 label
##                  (niche = "Hodgkin chemokine niche", never a cell type: fact in closed_avenues)
## MARKERS  T = CD3D+CD3E+CD3G+TRAC (39h's label-free set; lib/lineage.R). T_ext adds TRBC1+TRBC2 (TCR
##   only; CD2/CD5/CD7/CD247 left out, shared with NK or B). B = MS4A1+CD79A+CD79B+BANK1.
## LABEL-FREE T SHARE of a group of cells (pooled molecules over pooled depth, so no per-cell call):
##   f_T = (r - r_bg) / (r_T - r_bg),  r = T molecules per 1000 depth in the group,
##   r_T  = the same in CONFIDENT T (step-19 T AND argmax T, clean tier) of that slide,
##   r_bg = the same in CONFIDENT B (step-19 B AND argmax B): leakage + noise floor.
##   T-equivalents = f_T x cells. Same for B (r_B in confident B, background in confident T).
##   ASSUMPTION, stated in the output: a T cell in the group yields T molecules per depth like a
##   confident T cell. In defect cells capture is degraded unevenly, so read their f_T as an estimate
##   with that caveat, and cross-check it with the census (nuclei do not depend on RNA).
##   Intervals: FOV cluster bootstrap (B_BOOT), (1 + count)/(1 + n) p.
## ============================================================================
suppressPackageStartupMessages({ library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
MODE <- args[1]; SMOKE <- "smoke" %in% args
REPO <- "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2"
OUT <- if (SMOKE) "output/49_t_census_smoke" else "output/49_t_census"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
SLIDE <- c(IB1 = 2L, RB1 = 1L)                     # c_2_ is IB1, c_1_ is RB1 (CLAUDE.md conventions)
TG <- c("CD3D", "CD3E", "CD3G", "TRAC"); TX <- c("TRBC1", "TRBC2"); BG <- c("MS4A1", "CD79A", "CD79B", "BANK1")
UM <- 0.120280945
B_BOOT <- if (SMOKE) 50L else 1000L
set.seed(49)
sg <- function(d) { d <- copy(d); for (j in names(d)) if (is.double(d[[j]])) set(d, j = j, value = signif(d[[j]], 4)); d }
pboot <- function(b, h0 = 0) { b <- b[is.finite(b)]; n <- length(b); 2 * min((1 + sum(b <= h0)) / (1 + n), (1 + sum(b >= h0)) / (1 + n), 0.5) }
smoke_fovs <- function() fread(file.path(OUT, "fov_list.csv"))[, .(samp, fov)]

## ============================================================ fovs
if (MODE == "fovs") {
  source(file.path(REPO, "scripts/lib/cosmx_tiff.R"))
  fl <- rbindlist(lapply(names(SLIDE), function(s) data.table(samp = s, as.data.table(cosmx_fov_placement(s))[, .(fov, x0, y0)])))
  if (SMOKE) {   # two FOVs per slide with the most clean-tier cells (dense tissue, both labels present)
    reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz", select = c("samp", "fov_id", "is_defect"))
    top <- reg[is_defect == FALSE, .N, by = .(samp, fov = fov_id)][order(-N)][, head(.SD, 2), by = samp]
    fl <- fl[top[, .(samp, fov)], on = .(samp, fov), nomatch = 0]
  }
  setorder(fl, samp, fov); fl[, task := .I - 1L]
  fwrite(fl, file.path(OUT, "fov_list.csv"))
  for (s in names(SLIDE)) writeLines(as.character(fl[samp == s]$fov), file.path(OUT, sprintf("fovs_%s.txt", s)))
  cat(sprintf("FOVs: %s\n", paste(fl[, .N, by = samp][, sprintf("%s %d", samp, N)], collapse = ", "))); quit(save = "no")
}

## ============================================================ cells
if (MODE == "cells") {
  suppressPackageStartupMessages(library(BPCells))
  qc <- fread(cmd = "zcat output/02_spatial_QC/qc_spatial_cells.csv.gz", select = c("cell", "sample_id", "fov", "qc_spatial_fovpx", "qcCellsPassed"))
  setnames(qc, c("cell", "sample_id"), c("cell_id", "samp"))
  reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz", select = c("cell_id", "lineage", "is_defect"))
  l19 <- fread("output/19_celltypes/all_cells_celltypes.csv.gz", select = c("cell_id", "celltype_cluster", "lineage_argmax"))
  if (SMOKE) { sf <- smoke_fovs(); qc <- qc[sf, on = .(samp, fov), nomatch = 0] }
  C <- rbindlist(lapply(names(SLIDE), function(s) {
    M <- open_matrix_dir(sprintf("output/01_import_v1/seuratObject_%s_BPCells_count_matrix", s))
    ids <- qc[samp == s]$cell_id
    stopifnot(all(ids %in% colnames(M)))
    M <- M[, ids]
    depth <- as.numeric(colSums(M))
    X <- as(M[c(TG, TX, BG), ], "dgCMatrix")
    cat(sprintf("%s: %d cells read\n", s, length(ids)))
    data.table(cell_id = ids, depth = depth, t4 = as.numeric(colSums(X[TG, , drop = FALSE])),
               tx = as.numeric(colSums(X[TX, , drop = FALSE])), b4 = as.numeric(colSums(X[BG, , drop = FALSE])))
  }))
  C <- merge(qc, C, by = "cell_id")
  C <- merge(C, reg, by = "cell_id", all.x = TRUE)
  C <- merge(C, l19, by = "cell_id", all.x = TRUE)
  C[, cat := fcase(qc_spatial_fovpx != "ok", "dropped_fov",
                   qcCellsPassed == FALSE, "dropped_qc",
                   is.na(is_defect), "dropped_other",              # should not occur: tier = fovpx ok & qcCellsPassed
                   is_defect == TRUE, "defect",
                   celltype_cluster == "T cell", "T19",
                   celltype_cluster == "B cell", "B19",
                   celltype_cluster == "Hodgkin chemokine niche", "niche19",
                   is.na(celltype_cluster) | celltype_cluster == "", "unlabelled19",
                   default = "other19")]
  C[, conf := fcase(cat == "T19" & lineage == "T", "T", cat == "B19" & lineage == "B", "B", default = "")]
  stopifnot(C[cat == "dropped_other", .N] == 0)
  fwrite(C[, .(cell_id, samp, fov, cat, conf, lineage, celltype_cluster, depth, t4, tx, b4)], file.path(OUT, "cells.csv.gz"))

  ## calibration rates per slide (molecules per 1000 depth)
  rate <- function(d, col) 1000 * sum(d[[col]]) / sum(d$depth)
  CAL <- C[conf != "", .(n = .N, r_t4 = rate(.SD, "t4"), r_t6 = 1000 * sum(t4 + tx) / sum(depth), r_b4 = rate(.SD, "b4")), by = .(samp, conf)]
  fwrite(sg(CAL), file.path(OUT, "calibration_rates.csv")); cat("\ncalibration (per 1000 depth):\n"); print(sg(CAL))
  cal <- function(s, cf, col) CAL[samp == s & conf == cf][[col]]
  ## everything below works on per-FOV SUMS, so the FOV bootstrap resamples rows of a small table
  share <- function(d, s) {   # d: rows with depth, t4, tx, b4 (sums); s: slide
    rT <- cal(s, "T", "r_t4"); bT <- cal(s, "B", "r_t4"); rT6 <- cal(s, "T", "r_t6"); bT6 <- cal(s, "B", "r_t6")
    rB <- cal(s, "B", "r_b4"); bB <- cal(s, "T", "r_b4")
    D <- sum(d$depth)
    list(fT = (1000 * sum(d$t4) / D - bT) / (rT - bT), fT6 = (1000 * sum(d$t4 + d$tx) / D - bT6) / (rT6 - bT6),
         fB = (1000 * sum(d$b4) / D - bB) / (rB - bB))
  }
  agg <- function(d) d[, .(n = .N, depth = sum(depth), t4 = sum(t4), tx = sum(tx), b4 = sum(b4), cells_t4 = sum(t4 > 0)), by = .(samp, fov, cat)]
  G <- rbind(agg(C), agg(C[!cat %like% "^dropped"][, cat := "TIER (all)"]),
             agg(C[!cat %like% "^dropped" & cat != "defect"][, cat := "TIER clean"]), agg(copy(C)[, cat := "SLIDE (all)"]))
  dmed <- rbind(C[, .(depth_med = as.numeric(median(depth))), by = .(samp, cat)])
  A <- G[, {
    s <- samp[1]; sh <- share(.SD, s); nf <- .N
    bt <- replicate(B_BOOT, { k <- sample.int(nf, nf, replace = TRUE); sh2 <- share(.SD[k], s); c(sh2$fT, sh2$fB) })
    N <- sum(n)
    .(fovs = nf, n_cells = N, t4_per_1k = 1000 * sum(t4) / sum(depth), cells_with_t4 = sum(cells_t4) / N,
      fT = sh$fT, fT_lo = quantile(bt[1, ], .025), fT_hi = quantile(bt[1, ], .975), fT_ext = sh$fT6, T_equiv = sh$fT * N,
      fB = sh$fB, fB_lo = quantile(bt[2, ], .025), fB_hi = quantile(bt[2, ], .975), B_equiv = sh$fB * N, t4_sum = sum(t4))
  }, by = .(samp, cat)]
  A <- merge(A, dmed, by = c("samp", "cat"), all.x = TRUE)
  tot <- C[, .(t4_slide = sum(t4)), by = samp]
  A <- merge(A, tot, by = "samp"); A[, share_of_slide_t4 := t4_sum / t4_slide][, c("t4_sum", "t4_slide") := NULL]
  A[, T_equiv_share := T_equiv / sum(T_equiv[!cat %like% "^(TIER|SLIDE)"]), by = samp]
  setorder(A, samp, cat)
  fwrite(sg(A), file.path(OUT, "t_accounting.csv")); cat("\nT ACCOUNTING (label-free T share fT; T-equivalents; share of the slide's T molecules):\n"); print(sg(A))

  ## step-16 argmax lineage inside each category (where would a per-cell call have put them?)
  X16 <- C[!cat %like% "^dropped", .N, by = .(samp, cat, lineage)][, share := N / sum(N), by = .(samp, cat)]
  fwrite(sg(X16), file.path(OUT, "argmax_within_category.csv"))
  ## per FOV (for maps and the census join)
  FV <- agg(C)[, c(.(n = n, depth = depth, t4 = t4, b4 = b4), share(.SD, samp[1])), by = .(samp, fov, cat)]
  fwrite(sg(FV), file.path(OUT, "fov_category.csv.gz"))
  quit(save = "no")
}

## ============================================================ census
stopifnot(MODE == "census")
C <- fread(file.path(OUT, "cells.csv.gz"))
nuc <- rbindlist(lapply(list.files(OUT, "^nuclei_[0-9]+\\.csv$", full.names = TRUE), fread))
ov <- rbindlist(lapply(list.files(OUT, "^overlap_[0-9]+\\.csv$", full.names = TRUE), fread))
stopifnot(nrow(nuc) > 0, nrow(ov) > 0)
cat(sprintf("nuclei: %s\n", paste(nuc[, .(N = .N, F = uniqueN(fov)), by = samp][, sprintf("%s %d in %d FOVs", samp, N, F)], collapse = ", ")))
## each nucleus -> the polygon holding most of it; each polygon -> its largest nucleus (main)
ov[, cell_id := sprintf("c_%d_%d_%d", SLIDE[samp], fov, cell_ID)]
setorder(ov, samp, fov, nuc, -px)
nm <- ov[, .SD[1], by = .(samp, fov, nuc)][, .(samp, fov, nuc, cell_id, px_in = px)]
nuc <- merge(nuc, nm, by = c("samp", "fov", "nuc"), all.x = TRUE)
nuc[, cover := px_in / px]
nuc <- merge(nuc, C[, .(cell_id, cat, conf, lineage, celltype_cluster, depth, t4, b4)], by = "cell_id", all.x = TRUE)
nuc[is.na(cell_id), cat := "no_polygon"]
nuc[!is.na(cell_id) & is.na(cat), cat := "polygon_not_in_matrix"]
nuc[, main := FALSE]; nuc[!is.na(cell_id), main := area_um2 == max(area_um2), by = cell_id]

## calibration of the lymphocyte rule on RNA-confident cells (both slides pooled): main nucleus, held >= 80%
FEAT <- c("area_um2", "solidity", "elong", "dna_rel")
nuc[, ref := fcase(conf %in% c("T", "B") & main & cover >= 0.8, "lymphocyte",
                   main & cover >= 0.8 & celltype_cluster %in% c("Stromal/FDC", "Endothelial", "Myeloid") &
                     lineage %in% c("fibro", "endo", "myeloid"), "non_lymphoid", default = "")]
L <- nuc[ref == "lymphocyte"]
q <- function(x, p) as.numeric(quantile(x, p, na.rm = TRUE))
RULE <- data.table(feature = FEAT, lo = c(q(L$area_um2, .05), q(L$solidity, .05), -Inf, q(L$dna_rel, .05)),
                   hi = c(q(L$area_um2, .95), Inf, q(L$elong, .95), Inf))
fwrite(sg(RULE), file.path(OUT, "lymph_rule.csv")); cat("\nlymphocyte rule (5-95% of confident T+B nuclei):\n"); print(sg(RULE))
inr <- function(d) Reduce(`&`, lapply(seq_len(nrow(RULE)), function(i) d[[RULE$feature[i]]] >= RULE$lo[i] & d[[RULE$feature[i]]] <= RULE$hi[i]))
set(nuc, j = "lymph", value = inr(nuc))
PERF <- nuc[ref != "", .(n = .N, pass = mean(lymph), area_med = as.numeric(median(area_um2))), by = .(samp, ref, conf = fifelse(ref == "lymphocyte", conf, celltype_cluster))]
fwrite(sg(PERF), file.path(OUT, "lymph_rule_performance.csv")); cat("\nrule pass rates (sensitivity on lymphocytes; false-pass on non-lymphoid):\n"); print(sg(PERF[order(samp, ref)]))

## census: lymphocyte-like nuclei by category (nuclei not in any polygon are their own category)
fl <- fread(file.path(OUT, "fov_list.csv"))
done <- unique(nuc[, .(samp, fov)])
CEN <- nuc[, .(nuclei = .N, lymph_like = sum(lymph), lymph_frac = mean(lymph), area_med = as.numeric(median(area_um2))), by = .(samp, cat)]
CEN[, lymph_share_of_slide := lymph_like / sum(lymph_like), by = samp]
## polygons per category in the measured FOVs, and the share that own a lymphocyte-like MAIN nucleus
Cf <- C[done, on = .(samp, fov), nomatch = 0]
own <- nuc[main == TRUE, .(cell_id, lymph)]
Cf <- merge(Cf, own, by = "cell_id", all.x = TRUE)
PC <- Cf[, .(polygons = .N, with_nucleus = mean(!is.na(lymph)), main_lymph = mean(lymph %in% TRUE),
             t4_per_1k = 1000 * sum(t4) / sum(depth)), by = .(samp, cat)]
CEN <- merge(CEN, PC, by = c("samp", "cat"), all = TRUE)
setorder(CEN, samp, cat)
fwrite(sg(CEN), file.path(OUT, "census_by_category.csv")); cat("\nCENSUS by category:\n"); print(sg(CEN))

## per FOV: lymphocyte-like nuclei vs label-free T and B equivalents (all cells in the FOV)
FV <- fread(file.path(OUT, "fov_category.csv.gz"))
eq <- FV[, .(cells = sum(n), T_equiv = sum(fT * n, na.rm = TRUE), B_equiv = sum(fB * n, na.rm = TRUE)), by = .(samp, fov)]
nf <- nuc[, .(nuclei = .N, lymph_like = sum(lymph)), by = .(samp, fov)]
F <- merge(nf, eq, by = c("samp", "fov"), all.x = TRUE)
F[, `:=`(lymph_minus_B = lymph_like - B_equiv, T_equiv_over_lymph = T_equiv / pmax(lymph_like, 1))]
fwrite(sg(F), file.path(OUT, "census_by_fov.csv"))
S <- F[, .(fovs = .N, nuclei = sum(nuclei), cells = sum(cells), lymph_like = sum(lymph_like), lymph_frac = sum(lymph_like) / sum(nuclei),
           B_equiv = sum(B_equiv), T_equiv = sum(T_equiv), implied_T_from_nuclei = sum(lymph_like) - sum(B_equiv),
           rho_lymph_T = cor(lymph_like / nuclei, T_equiv / cells, method = "spearman")), by = samp]
fwrite(sg(S), file.path(OUT, "census_summary.csv")); cat("\nSUMMARY per slide:\n"); print(sg(S))
