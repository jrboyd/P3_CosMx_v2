## Step 61: two checks for the round-2 review design (pathology_review.md, open item 8).
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2 && sbatch --mem=32G --time=1:00:00 \
##     --output=logs/61_%j.out --error=logs/61_%j.err \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/61_review_context.R
##
## A. CONTEXT IN THE ROUND-1 TILE WINDOW. Step 59 found that the H&E around candidates differs from the H&E around
##    their controls (flat from 0 to 150 um), but the reader saw CosMx IF tiles (DNA, CD45, Membrane, PanCK), 150 um
##    square. Per reviewed cell (first reads), every OTHER CosMx cell in its tile window (|dx|, |dy| <= 75 um), QC
##    ignored (the reader sees them all): cell density, median area, share of large cells (>= 100 um^2), share of
##    over-fixation defect cells (dim membrane, visible), coarse lineage shares (step 16 `lineage`; population
##    descriptors only, fact 6/10), chemokine-bright neighbours. Contrasts (IB1): candidates vs controls (unit = cell,
##    and paired on matched_to), pass (>= 4) vs rejected (<= 2) among adequate candidates, and whether context
##    predicts the score given log depth0 and how much of the candidate-control gap it absorbs.
## B. SUPPLY OF LOCAL DEPTH-MATCHED CONTROLS (open items 6 + 8). Per IB1 candidate (round-1 candidates and every
##    IB1 cell with chemo >= 50): dim cells (chemo < 10, defect-free, matched tier, depth0 > 0) with depth0 within
##    +-15% (and, separately, area within +-10% too), counted (i) inside the candidate's own window (overlapping; the
##    reader would see the same tissue twice), (ii) with a NON-overlapping window (Chebyshev > 150 um) within 300 um,
##    (iii) the same within 500 um; windows overlapping any cell with chemo >= 50 are excluded. Greedy unique
##    assignment gives the number of candidates that can each get their own control. By candidate depth bin.
## C. DOES LOCAL MATCHING EQUALISE CONTEXT? For each round-1 IB1 candidate, one random local control from (ii)
##    (seeded); its window context vs the candidate's, beside the round-1 control's.
## Writes output/61_review_context/: context_cells.csv, context_contrasts.csv, context_score_models.csv,
## supply_per_candidate.csv.gz, supply_summary.csv, local_vs_round1.csv, verdict.txt. INTERNAL (reader scores).
suppressMessages(library(data.table))
setDTthreads(1)
OUT <- "output/61_review_context"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LOG <- character()
say <- function(...) { s <- sprintf(...); cat(s, "\n"); LOG <<- c(LOG, s) }
HALF <- 0.075                                    # mm; the tile is 150 um square (WIN_UM in 02_render_tiles.py)
set.seed(61)

## ---- inputs -------------------------------------------------------------------------------------------------
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "x_slide_mm", "y_slide_mm", "lineage", "is_defect", "tier_matched",
                        "Area.um2", "nCount_RNA", "chemo_ct", "d_hot_um"))
reg <- reg[!is.na(x_slide_mm) & !is.na(y_slide_mm)]
reg[, depth0 := nCount_RNA - chemo_ct]
reg[, lin := fcase(lineage %in% c("B", "T", "NK", "PC"), "lymphoid", lineage == "myeloid", "myeloid",
                   lineage %in% c("fibro", "endo"), "stromal", default = "unassigned")]
say("cells with slide coordinates: %s", paste(reg[, .N, by = samp][, sprintf("%s %d", samp, N)], collapse = ", "))
rv <- fread("output/38_pathology_review/review_cells.csv")
rv <- rv[is.na(repeat_of) | repeat_of == ""]
rv[, grp := fifelse(kind == "control", "ctl",
               fifelse(adequate == "yes" & hrs_confidence >= 4, "pass",
               fifelse(adequate == "yes" & hrs_confidence <= 2, "low", "other")))]
rv[is.na(grp), grp := "other"]
stopifnot(all(rv$cell_id %in% reg$cell_id))
say("reviewed cells (first reads): %s", paste(rv[, .N, by = .(samp, kind)][, sprintf("%s %s %d", samp, kind, N)], collapse = ", "))

## per-sample x-sorted index for window queries
IDX <- lapply(split(reg, by = "samp"), function(d) { setorder(d, x_slide_mm); d })
win <- function(s, x, y, h = HALF) {
  d <- IDX[[s]]; lo <- findInterval(x - h, d$x_slide_mm) + 1L; hi <- findInterval(x + h, d$x_slide_mm)
  if (hi < lo) return(d[0])
  w <- d[lo:hi]; w[abs(y_slide_mm - y) <= h]
}
context <- function(s, id, x, y) {
  w <- win(s, x, y)[cell_id != id]
  list(n_cells = nrow(w), density_mm2 = nrow(w) / (2 * HALF)^2, med_area = median(w$Area.um2),
       large_share = mean(w$Area.um2 >= 100), defect_share = mean(w$is_defect),
       lymphoid = mean(w$lin == "lymphoid"), myeloid = mean(w$lin == "myeloid"), stromal = mean(w$lin == "stromal"),
       unassigned = mean(w$lin == "unassigned"), bright10 = sum(w$chemo_ct >= 10), bright50 = sum(w$chemo_ct >= 50),
       med_depth = median(w$nCount_RNA))
}
VARS <- c("density_mm2", "med_area", "large_share", "defect_share", "lymphoid", "myeloid", "stromal", "unassigned",
          "bright10", "bright50", "med_depth")

## ---- A. context in the round-1 tile window ----------------------------------------------------------------
pos <- reg[cell_id %in% rv$cell_id, .(cell_id, x_slide_mm, y_slide_mm, d_hot_um)]
A <- merge(rv[, .(cell_id, samp, kind, grp, adequate, hrs_confidence, depth0, Area.um2, matched_to)], pos, by = "cell_id")
A <- cbind(A, rbindlist(lapply(seq_len(nrow(A)), function(i) context(A$samp[i], A$cell_id[i], A$x_slide_mm[i], A$y_slide_mm[i]))))
fwrite(A, file.path(OUT, "context_cells.csv"))

wil <- function(a, b) if (length(a) >= 3 && length(b) >= 3) suppressWarnings(wilcox.test(a, b)$p.value) else NA_real_
cr <- list()
for (s in c("IB1", "RB1")) {
  B <- A[samp == s]
  for (cmp in list(c("candidate", "control"), c("pass", "low"), c("pass", "ctl"), c("low", "ctl"))) {
    if (cmp[1] == "candidate") { a <- B[kind == "candidate"]; b <- B[kind == "control"] } else { a <- B[grp == cmp[1]]; b <- B[grp == cmp[2]] }
    if (nrow(a) < 3 || nrow(b) < 3) next
    for (v in VARS) {
      ## depth-adjusted difference (OLS on log depth0), beside the raw medians and a rank test
      D <- rbind(a[, .(y = get(v), g = 1, ld = log(pmax(depth0, 1)))], b[, .(y = get(v), g = 0, ld = log(pmax(depth0, 1)))])
      f <- summary(lm(y ~ g + ld, D))$coefficients
      cr[[length(cr) + 1]] <- data.table(samp = s, contrast = paste(cmp, collapse = " vs "), var = v, n_a = nrow(a), n_b = nrow(b),
                                         med_a = median(a[[v]]), med_b = median(b[[v]]), diff_adj = f["g", 1], se = f["g", 2],
                                         p_ols = f["g", 4], p_wilcox = wil(a[[v]], b[[v]]))
    }
  }
}
CR <- rbindlist(cr)
CR[, q_ols := p.adjust(p_ols, "BH"), by = .(samp, contrast)]
CR[, q_wilcox := p.adjust(p_wilcox, "BH"), by = .(samp, contrast)]
## paired: candidate vs its own round-1 control (matched_to), IB1
P <- merge(A[kind == "control" & samp == "IB1", c("matched_to", VARS), with = FALSE],
           A[kind == "candidate" & samp == "IB1", c("cell_id", VARS), with = FALSE], by.x = "matched_to", by.y = "cell_id",
           suffixes = c("_ctl", "_cand"))
pr <- rbindlist(lapply(VARS, function(v) {
  d <- P[[paste0(v, "_cand")]] - P[[paste0(v, "_ctl")]]
  data.table(samp = "IB1", contrast = "candidate - own control (paired)", var = v, n_a = length(d), n_b = length(d),
             med_a = median(P[[paste0(v, "_cand")]]), med_b = median(P[[paste0(v, "_ctl")]]), diff_adj = median(d), se = NA_real_,
             p_ols = NA_real_, p_wilcox = if (length(d) >= 5) suppressWarnings(wilcox.test(d)$p.value) else NA_real_)
}))
pr[, `:=`(q_ols = NA_real_, q_wilcox = p.adjust(p_wilcox, "BH"))]
CR <- rbind(CR, pr)
fwrite(CR, file.path(OUT, "context_contrasts.csv"))
say("IB1 paired candidate/control (both reviewed): %d pairs", nrow(P))
for (r in seq_len(nrow(CR))) with(CR[r], if (samp == "IB1" && ((!is.na(q_ols) && q_ols < 0.05) || (!is.na(q_wilcox) && q_wilcox < 0.05)))
  say("  IB1 %-32s %-13s median %.3g vs %.3g, adj diff %+.3g, q_ols %s q_wilcox %.3g", contrast, var, med_a, med_b, diff_adj,
      ifelse(is.na(q_ols), "-", sprintf("%.3g", q_ols)), q_wilcox))

## score models, IB1 adequate (candidates + controls): does context carry the score or the candidate-control gap?
S <- A[samp == "IB1" & adequate == "yes"]
S[, `:=`(ld = log(pmax(depth0, 1)), cand = as.integer(kind == "candidate"))]
Z <- scale(as.matrix(S[, ..VARS])); Z[is.na(Z)] <- 0
pc <- prcomp(Z); S[, `:=`(ctxPC1 = pc$x[, 1], ctxPC2 = pc$x[, 2], ctxPC3 = pc$x[, 3])]
say("context PCs (IB1 adequate): PC1-3 carry %s of variance; PC1 loadings: %s", paste(round(100 * summary(pc)$importance[2, 1:3]), collapse = "/"),
    paste(sprintf("%s %+.2f", VARS, pc$rotation[, 1]), collapse = ", "))
sm <- list()
m0 <- lm(hrs_confidence ~ cand + ld, S); m1 <- lm(hrs_confidence ~ cand + ld + ctxPC1 + ctxPC2 + ctxPC3, S)
sm[[1]] <- data.table(model = c("score ~ candidate + log depth0", "... + context PC1-3"),
                      n = nrow(S), cand_coef = c(coef(m0)["cand"], coef(m1)["cand"]),
                      cand_se = c(summary(m0)$coefficients["cand", 2], summary(m1)$coefficients["cand", 2]),
                      cand_p = c(summary(m0)$coefficients["cand", 4], summary(m1)$coefficients["cand", 4]),
                      r2 = c(summary(m0)$r.squared, summary(m1)$r.squared),
                      p_context_block = c(NA, anova(m0, m1)[2, "Pr(>F)"]))
## the same with VISIBLE context only: bright-neighbour counts and depth are not in the image, and bright cells
## cluster, so adjusting for them partly adjusts for being a candidate
VIS <- c("density_mm2", "med_area", "large_share", "defect_share", "lymphoid", "myeloid", "stromal", "unassigned")
Zv <- scale(as.matrix(S[, ..VIS])); Zv[is.na(Zv)] <- 0
pv <- prcomp(Zv); S[, `:=`(visPC1 = pv$x[, 1], visPC2 = pv$x[, 2], visPC3 = pv$x[, 3])]
m2 <- lm(hrs_confidence ~ cand + ld + visPC1 + visPC2 + visPC3, S)
m3 <- lm(hrs_confidence ~ cand + ld + density_mm2 + med_area + large_share + defect_share + lymphoid + myeloid + stromal, S)
sm[[1]] <- rbind(sm[[1]], data.table(model = c("... + visible context PC1-3", "... + visible context, 7 variables"), n = nrow(S),
  cand_coef = c(coef(m2)["cand"], coef(m3)["cand"]),
  cand_se = c(summary(m2)$coefficients["cand", 2], summary(m3)$coefficients["cand", 2]),
  cand_p = c(summary(m2)$coefficients["cand", 4], summary(m3)$coefficients["cand", 4]),
  r2 = c(summary(m2)$r.squared, summary(m3)$r.squared), p_context_block = c(anova(m0, m2)[2, "Pr(>F)"], anova(m0, m3)[2, "Pr(>F)"])))
## and within controls alone: does visible context move a CONTROL's score? (a context-driven reader would show it here)
Cc <- S[kind == "control"]
mc0 <- lm(hrs_confidence ~ ld, Cc); mc1 <- lm(hrs_confidence ~ ld + visPC1 + visPC2 + visPC3, Cc)
sm[[1]] <- rbind(sm[[1]], data.table(model = "controls only: score ~ log depth0 + visible context PC1-3", n = nrow(Cc), cand_coef = NA,
  cand_se = NA, cand_p = NA, r2 = summary(mc1)$r.squared, p_context_block = anova(mc0, mc1)[2, "Pr(>F)"]))
fwrite(sm[[1]], file.path(OUT, "context_score_models.csv"))
for (r in seq_len(nrow(sm[[1]]))) with(sm[[1]][r], say("model %-58s n %3d: candidate coef %s, R2 %.3f, context block p %s", model, n,
  ifelse(is.na(cand_coef), "-", sprintf("%.2f [se %.2f, p %.3g]", cand_coef, cand_se, cand_p)), r2, ifelse(is.na(p_context_block), "-", sprintf("%.3g", p_context_block))))
say("candidate coefficient on the score: %.2f (p %.3g) without context, %.2f (p %.3g) with context PC1-3; context block p %.3g",
    sm[[1]]$cand_coef[1], sm[[1]]$cand_p[1], sm[[1]]$cand_coef[2], sm[[1]]$cand_p[2], sm[[1]]$p_context_block[2])
C1 <- S[kind == "candidate"]
cs <- rbindlist(lapply(VARS, function(v) {
  f <- summary(lm(hrs_confidence ~ ld + scale(get(v)), C1))$coefficients
  data.table(var = v, n = nrow(C1), coef_per_sd = f[3, 1], se = f[3, 2], p = f[3, 4])
}))
cs[, q := p.adjust(p, "BH")]
fwrite(cs, file.path(OUT, "context_score_within_candidates.csv"))
say("within adequate IB1 candidates (n %d), context vs score given log depth0: min q %.3g (%s)", nrow(C1), min(cs$q), cs[which.min(q)]$var)

## ---- B. supply of local depth-matched dim controls -------------------------------------------------------------
I1 <- IDX[["IB1"]]
pool <- I1[tier_matched == TRUE & is_defect == FALSE & chemo_ct < 10 & depth0 > 0]
bright <- I1[chemo_ct >= 50]
cand <- rbind(A[samp == "IB1" & kind == "candidate", .(cell_id, x_slide_mm, y_slide_mm, depth0, Area.um2, set = "round1")],
              bright[!cell_id %in% A$cell_id, .(cell_id, x_slide_mm, y_slide_mm, depth0, Area.um2, set = "bright50")])
say("supply: %d IB1 candidates (%d round-1, %d other chemo >= 50); pool of dim cells %d", nrow(cand), sum(cand$set == "round1"),
    sum(cand$set == "bright50"), nrow(pool))
## pool cells whose 150 um window would contain a chemo >= 50 cell are unusable as controls (the tile would show it)
bx <- bright$x_slide_mm; by <- bright$y_slide_mm; ob <- order(bx); bx <- bx[ob]; by <- by[ob]
pool[, near_bright := vapply(seq_len(.N), function(i) {
  lo <- findInterval(x_slide_mm[i] - HALF, bx) + 1L; hi <- findInterval(x_slide_mm[i] + HALF, bx)
  hi >= lo && any(abs(by[lo:hi] - y_slide_mm[i]) <= HALF)
}, logical(1))]
say("dim pool cells whose window holds a chemo >= 50 cell: %d of %d (excluded)", sum(pool$near_bright), nrow(pool))
pool <- pool[near_bright == FALSE]
setorder(pool, x_slide_mm)
sup <- rbindlist(lapply(seq_len(nrow(cand)), function(i) {
  c0 <- cand[i]
  w <- win_pool <- {
    lo <- findInterval(c0$x_slide_mm - 0.5, pool$x_slide_mm) + 1L; hi <- findInterval(c0$x_slide_mm + 0.5, pool$x_slide_mm)
    if (hi < lo) pool[0] else pool[lo:hi][abs(y_slide_mm - c0$y_slide_mm) <= 0.5]
  }
  dx <- abs(w$x_slide_mm - c0$x_slide_mm); dy <- abs(w$y_slide_mm - c0$y_slide_mm)
  eu <- sqrt(dx^2 + dy^2); cheb <- pmax(dx, dy)
  md <- abs(log(w$depth0 / c0$depth0)) < log(1.15)
  ma <- md & abs(log(w$Area.um2 / c0$Area.um2)) < log(1.10)
  data.table(cell_id = c0$cell_id, set = c0$set, depth0 = c0$depth0,
             d_in_window = sum(md & cheb <= HALF), d_300 = sum(md & cheb > 2 * HALF & eu <= 0.3), d_500 = sum(md & cheb > 2 * HALF & eu <= 0.5),
             da_in_window = sum(ma & cheb <= HALF), da_300 = sum(ma & cheb > 2 * HALF & eu <= 0.3), da_500 = sum(ma & cheb > 2 * HALF & eu <= 0.5),
             ids_300 = paste(w$cell_id[md & cheb > 2 * HALF & eu <= 0.3], collapse = ";"))
}))
sup[, depth_bin := cut(depth0, c(0, 1000, 1500, 2500, Inf), c("< 1000", "1000-1499", "1500-2499", ">= 2500"), right = FALSE)]
## greedy unique assignment within 300 um (fewest options first), so no control serves two candidates
greedy <- function(S) {
  used <- character(); got <- 0L
  for (i in order(lengths(strsplit(S$ids_300, ";")))) {
    o <- setdiff(strsplit(S$ids_300[i], ";")[[1]], used); o <- o[o != ""]
    if (length(o)) { used <- c(used, sample(o, 1)); got <- got + 1L }
  }
  got
}
ss <- sup[, .(candidates = .N, median_depth0 = as.numeric(median(depth0)),
              any_in_window = mean(d_in_window >= 1), any_300 = mean(d_300 >= 1), ge3_300 = mean(d_300 >= 3), any_500 = mean(d_500 >= 1),
              any_300_area = mean(da_300 >= 1), any_500_area = mean(da_500 >= 1), median_300 = as.numeric(median(d_300))), by = .(set, depth_bin)]
ss[, depth_bin := as.character(depth_bin)]
ss <- rbind(ss, sup[, .(set = "all", depth_bin = "all", candidates = .N, median_depth0 = as.numeric(median(depth0)),
                        any_in_window = mean(d_in_window >= 1), any_300 = mean(d_300 >= 1), ge3_300 = mean(d_300 >= 3), any_500 = mean(d_500 >= 1),
                        any_300_area = mean(da_300 >= 1), any_500_area = mean(da_500 >= 1), median_300 = as.numeric(median(d_300)))], fill = TRUE)
r1 <- sup[set == "round1"]
say("round-1 candidates with a unique non-overlapping depth-matched control within 300 um (greedy): %d of %d", greedy(r1), nrow(r1))
setorder(ss, set, depth_bin)
fwrite(ss, file.path(OUT, "supply_summary.csv"))
fwrite(sup[, !"ids_300"], file.path(OUT, "supply_per_candidate.csv.gz"))
for (r in seq_len(nrow(ss))) with(ss[r], say("supply %-8s depth %-9s n %4d: >= 1 in own window %.0f%%, >= 1 within 300 um %.0f%% (>= 3: %.0f%%; + area %.0f%%), within 500 um %.0f%% (+ area %.0f%%)",
  set, depth_bin, candidates, 100 * any_in_window, 100 * any_300, 100 * ge3_300, 100 * any_300_area, 100 * any_500, 100 * any_500_area))

## ---- C. does a local control share the candidate's context? -------------------------------------------------------
L <- r1[d_300 >= 1]
loc <- rbindlist(lapply(seq_len(nrow(L)), function(i) {
  id <- sample(strsplit(L$ids_300[i], ";")[[1]], 1); p <- pool[cell_id == id]
  c(list(cell_id = L$cell_id[i], local_id = id), context("IB1", id, p$x_slide_mm, p$y_slide_mm))
}))
cmp <- merge(A[samp == "IB1" & kind == "candidate", c("cell_id", VARS), with = FALSE], loc, by = "cell_id", suffixes = c("_cand", "_loc"))
cmp <- merge(cmp, P[, c("matched_to", paste0(VARS, "_ctl")), with = FALSE], by.x = "cell_id", by.y = "matched_to", all.x = TRUE)
lr <- rbindlist(lapply(VARS, function(v) {
  dl <- cmp[[paste0(v, "_cand")]] - cmp[[paste0(v, "_loc")]]; dr <- cmp[[paste0(v, "_cand")]] - cmp[[paste0(v, "_ctl")]]
  sdv <- sd(A[samp == "IB1"][[v]])
  data.table(var = v, n_local = sum(!is.na(dl)), n_round1 = sum(!is.na(dr)),
             median_abs_diff_local_sd = median(abs(dl), na.rm = TRUE) / sdv, median_abs_diff_round1_sd = median(abs(dr), na.rm = TRUE) / sdv,
             median_diff_local = median(dl, na.rm = TRUE), median_diff_round1 = median(dr, na.rm = TRUE),
             p_local = suppressWarnings(wilcox.test(dl)$p.value), p_round1 = if (sum(!is.na(dr)) >= 5) suppressWarnings(wilcox.test(dr)$p.value) else NA_real_)
}))
fwrite(lr, file.path(OUT, "local_vs_round1.csv"))
for (r in seq_len(nrow(lr))) with(lr[r], say("context %-13s |cand - control| in SD: local %.2f (n %d, p %.3g) vs round-1 %.2f (n %d, p %.3g)",
  var, median_abs_diff_local_sd, n_local, p_local, median_abs_diff_round1_sd, n_round1, p_round1))
say("INTERNAL: uses the reader's scores. Never to the reviewer.")
writeLines(LOG, file.path(OUT, "verdict.txt"))
