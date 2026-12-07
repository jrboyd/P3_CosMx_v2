## ============================================================================
## Step 43 -- Is "depth" how well the IMAGE was in focus? A focus test for step 38.
##
## QUESTION. Step 38: the pathologist's score among bright IB1 candidates follows depth0. Step 40
## ruled out section geometry (z planes) as the explanation of that link. Here: (1) do cells in
## better-focused tissue yield more transcripts (depth0), and (2) does a better-focused cell score
## higher with the reader, and does that account for depth's effect? Step 41's Laplacian / variance
## could not answer this -- on dim tiles it measured pixel noise (highest in the unscoreable tiles).
##
## MEASURE (43_focus_measure.py): full-resolution DNA (and CD45, Membrane), band-pass energies
## around each cell (20 um box) and on a 25 um tile grid. Focus R = fine-band (~0.1-0.5 um) energy
## over coarse-band (~0.5-1.5 um) energy: blur removes fine structure first; brightness cancels.
## Primary: log R of DNA. Sensitivity: the white-noise-corrected version (Rc).
##
## GATES (fixed before running)
##   G1 calibration: on 400 real DNA windows, median log R must fall at every added-blur step, in
##      >= 90% of windows at the first step, and doubling the noise must move it by less than half
##      the first blur step. Otherwise R is noise-dominated and Rc becomes primary.
##   G2 optics, not content: focus is set per FOV at acquisition, tissue is continuous across FOV
##      seams. Tiles ACROSS a seam must differ more in log R than tiles WITHIN a FOV at the same
##      lag (75 and 100 um: matched-tier cells leave a ~55 um gap at every seam, so 25 um tiles are
##      never adjacent across one; revised after the smoke run, before the full run). Mean squared
##      difference ratio, FOV-pair cluster bootstrap, 95% CI above 1 at both lags. Reported
##      beside it: the same ratio for a content measure (log tile depth: transcripts / um^2), and
##      the between-FOV share of tile log R variance. If G2 fails, every result below is labelled
##      "focus measure not shown to be optical" -- it may then be tissue texture.
## TESTS
##   (A) population, non-defect matched-tier cells: FOV level (median log depth0 vs median log R,
##       Spearman, n = FOVs); within FOV (log depth0 ~ log R + log area + lineage + FOV fixed
##       effects: depth ratio per IQR of focus). (A3) focus vs step-40 z offset / spread.
##   (B) reviewed cells (step 38): IB1 adequate candidates, score ~ log depth0 (+ cell log R)
##       (+ FOV log R): does depth's coefficient (1.46 in step 38) shrink? Controls the same.
##       Adequacy (all IB1 reviewed) ~ log R.
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/43_submit_focus.sh [smoke]
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args  <- commandArgs(trailingOnly = TRUE)
MODE  <- args[1]; SMOKE <- "smoke" %in% args
OUT   <- if (SMOKE) "output/43_focus_smoke" else "output/43_focus"
FIG   <- file.path(OUT, "figures"); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
MM_PER_PX <- 120.280945e-6                       # COSMX_MM_PER_PX, scripts/lib/cosmx_tiff.R
CANVAS <- list(IB1 = c(W = 124852, H = 170561), RB1 = c(W = 116538, H = 161773))
MARGIN <- round(15e-3 / MM_PER_PX)               # 15 um block margin around each FOV's cells
TILE   <- round(25e-3 / MM_PER_PX)
set.seed(43)
sg <- function(DT) DT[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 4) else x)]

## ============================================================ select
if (MODE == "select") {
  reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
               select = c("cell_id", "samp", "fov_id", "x_slide_mm", "y_slide_mm", "tier_matched"))[tier_matched == TRUE]
  src <- fread("output/29_bright_cells/source_cells.csv.gz", select = c("cell_id", "X_px", "Y_px"))
  ## mm -> canvas px: a FITTED affine (CLAUDE.md, images): the flat files that give FOV-local
  ## centroids sit on netfiles, so fit on the step-29 sources, which carry analytic canvas px.
  AFF <- rbindlist(lapply(names(CANVAS), function(s) {
    d <- merge(reg[samp == s], src, by = "cell_id")
    fx <- lm(X_px ~ x_slide_mm, d); fy <- lm(Y_px ~ y_slide_mm, d)
    a <- data.table(samp = s, n = nrow(d), ax = coef(fx)[[2]], bx = coef(fx)[[1]], ay = coef(fy)[[2]], by = coef(fy)[[1]],
                    sd_x = sd(resid(fx)), sd_y = sd(resid(fy)))
    if (a$ax > 0 || a$ay > 0) stop(s, ": mm->px slopes must both be negative")
    if (max(abs(abs(c(a$ax, a$ay)) * MM_PER_PX - 1)) > 0.01) stop(s, ": mm->px slope > 1% from 1/MM_PER_PX")
    if (max(a$sd_x, a$sd_y) > 1) stop(s, ": mm->px residual SD > 1 px -- the affine is wrong")
    a }))
  print(AFF); fwrite(AFF, file.path(OUT, "affine.csv"))
  reg <- merge(reg, AFF[, .(samp, ax, bx, ay, by)], by = "samp")
  reg[, `:=`(X_px = ax * x_slide_mm + bx, Y_px = ay * y_slide_mm + by)]
  cells <- reg[, .(cell_id, samp, fov = fov_id, X_px = round(X_px, 1), Y_px = round(Y_px, 1))]
  fovs <- cells[, .(x0 = floor(min(X_px)) - MARGIN, x1 = ceiling(max(X_px)) + MARGIN + 1,
                    y0 = floor(min(Y_px)) - MARGIN, y1 = ceiling(max(Y_px)) + MARGIN + 1, n = .N), by = .(samp, fov)]
  fovs[, `:=`(x0 = pmax(x0, 0), y0 = pmax(y0, 0), x1 = pmin(x1, CANVAS[[samp]][["W"]]), y1 = pmin(y1, CANVAS[[samp]][["H"]]),
              margin = MARGIN), by = samp]
  cat(sprintf("FOV blocks: median %d x %d px; largest %d x %d\n", as.integer(median(fovs$x1 - fovs$x0)), as.integer(median(fovs$y1 - fovs$y0)),
              max(fovs$x1 - fovs$x0), max(fovs$y1 - fovs$y0)))
  if (SMOKE) {                               # the FOVs with the most reviewed cells, both samples
    rv <- fread("output/38_pathology_review/review_cells.csv", select = c("cell_id", "samp"))
    top <- merge(rv, cells[, .(cell_id, fov)], by = "cell_id")[, .N, by = .(samp, fov)][order(-N)][, head(.SD, 1), by = samp]
    top <- rbind(top, top[, .(samp, fov = fov + 1L, N = 0L)])   # its acquisition neighbour, so seams exist
    fovs <- merge(fovs, top[, .(samp, fov)], by = c("samp", "fov"))
    cells <- merge(cells, top[, .(samp, fov)], by = c("samp", "fov"))
  }
  setorder(fovs, samp, fov)
  fwrite(cells, file.path(OUT, "cells.csv.gz")); fwrite(fovs, file.path(OUT, "fovs.csv"))
  cat(sprintf("selected %d cells in %d FOVs\n", nrow(cells), nrow(fovs)))
  quit(save = "no")
}

## ============================================================ analyze
stopifnot(MODE == "analyze")
rd <- function(pat) rbindlist(lapply(list.files(OUT, pat, full.names = TRUE), fread))
CE <- rd("^cells_[0-9]+\\.csv\\.gz$"); TI <- rd("^tiles_[0-9]+\\.csv\\.gz$")
cat(sprintf("measured: %d cells, %d tile rows\n", nrow(CE), nrow(TI)))
## focus measures per channel: log R (primary) and the white-noise-corrected log Rc
add_focus <- function(D) {
  for (ch in c("DNA", "CD45", "Membrane")) {
    n2 <- D[[paste0(ch, "_n2")]]; f2 <- D[[paste0(ch, "_f2")]]; c2 <- D[[paste0(ch, "_c2")]]
    s2 <- 9 / 8 * n2
    fc <- f2 - 8 * s2 / 81; cc <- c2 - s2 * (1 / 81 - 1 / 625)
    set(D, j = paste0(ch, "_logR"), value = log(f2 / c2))
    set(D, j = paste0(ch, "_logRc"), value = ifelse(fc > 0 & cc > 0, log(fc / cc), NA_real_))
    set(D, j = paste0(ch, "_lognoise"), value = log(n2 / c2))          # noise relative to structure
  }
  D }
CE <- add_focus(CE); TI <- add_focus(TI)

## ---- G1 calibration
CAL <- fread(file.path(OUT, "calib.csv"))
CAL[, `:=`(d1 = log(R_blur1 / R_blur0), d2 = log(R_blur2 / R_blur1), d3 = log(R_blur3 / R_blur2), dn = log(R_noise2x / R_blur0))]
G1 <- CAL[, .(n = .N, med_d1 = median(d1), med_d2 = median(d2), med_d3 = median(d3), frac_d1_neg = mean(d1 < 0),
              med_noise = median(dn), noise_over_blur1 = median(abs(dn)) / abs(median(d1))), by = samp]
G1all <- CAL[, .(samp = "both", n = .N, med_d1 = median(d1), med_d2 = median(d2), med_d3 = median(d3), frac_d1_neg = mean(d1 < 0),
                 med_noise = median(dn), noise_over_blur1 = median(abs(dn)) / abs(median(d1)))]
G1 <- rbind(G1, G1all)
G1[, pass := med_d1 < 0 & med_d2 < 0 & med_d3 < 0 & frac_d1_neg >= 0.9 & noise_over_blur1 < 0.5]
fwrite(sg(G1), file.path(OUT, "gate1_calibration.csv")); cat("\nG1 calibration:\n"); print(sg(G1))
FOC <- if (G1[samp == "both", pass]) "DNA_logR" else "DNA_logRc"
cat(sprintf("primary focus measure: %s\n", FOC))

## ---- per-cell table with covariates
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "fov_id", "is_defect", "nCount_RNA", "chemo_ct", "Area.um2", "lineage", "region"))
CE <- merge(CE, reg, by = "cell_id")
CE[, depth0 := nCount_RNA - chemo_ct]
CE[, focus := get(FOC)]
cat(sprintf("cells with focus: %d; blank-excluded: %d\n", nrow(CE), CE[blank > 0.05, .N]))
fwrite(sg(CE[, .(cell_id, samp, fov_id, blank, DNA_mean, DNA_logR, DNA_logRc, DNA_lognoise, CD45_logR, Membrane_logR)]),
       file.path(OUT, "cell_focus.csv.gz"))

## ---- G2 seams: tile ownership from the cells whose centroids fall in each tile
cells <- fread(file.path(OUT, "cells.csv.gz"))
cells[, `:=`(tx = (X_px %/% TILE) * TILE, ty = (Y_px %/% TILE) * TILE)]
own <- cells[, .N, by = .(samp, tx, ty, fov)][order(-N)][, .(fov = fov[1], n_cells = sum(N), share = N[1] / sum(N)), by = .(samp, tx, ty)]
dep <- merge(cells[, .(cell_id, samp, tx, ty)], reg[, .(cell_id, depth0 = nCount_RNA - chemo_ct)], by = "cell_id")[
  , .(tile_depth = sum(depth0)), by = .(samp, tx, ty)]
TI <- unique(TI[blank <= 0.05], by = c("samp", "tx", "ty"))
TI <- merge(merge(TI, own, by = c("samp", "tx", "ty")), dep, by = c("samp", "tx", "ty"))
TI <- TI[share >= 0.8 & n_cells >= 5]
TI[, `:=`(focus = get(FOC), content = log(tile_depth / (TILE * MM_PER_PX * 1e3)^2))]
## Matched-tier cells stop ~28 um short of every FOV edge (smoke: a ~55 um cell-free gap at each
## seam), so 25 um tiles are never adjacent across a seam. Compare pairs at the SAME lag, 3 and 4
## tiles (75 / 100 um), within a FOV vs across a seam: content drifts with distance equally in both.
mk_nb <- function(L) {
  sh <- function(dx, dy) merge(TI, TI[, .(samp, tx = tx - dx, ty = ty - dy, fov2 = fov, focus2 = focus, content2 = content)],
                               by = c("samp", "tx", "ty"))
  d <- rbind(sh(L * TILE, 0), sh(0, L * TILE))
  d[, `:=`(lag = L, across = fov != fov2, dF = (focus - focus2)^2, dC = (content - content2)^2,
           pair = ifelse(fov != fov2, paste(samp, pmin(fov, fov2), pmax(fov, fov2)), paste(samp, fov)))] }
nb <- rbind(mk_nb(3L), mk_nb(4L))
seam_ratio <- function(d, v) d[across == TRUE, mean(get(v))] / d[across == FALSE, mean(get(v))]
NB <- if (SMOKE) 50L else 1000L
G2 <- rbindlist(lapply(names(CANVAS), function(s) rbindlist(lapply(c(3L, 4L), function(L) {
  d <- nb[samp == s & lag == L]; if (d[across == TRUE, .N] < 10) return(NULL)
  pa <- unique(d[across == TRUE, pair]); pw <- unique(d[across == FALSE, pair])   # seams and FOVs resampled as strata
  rs <- function(x) x[sample.int(length(x), replace = TRUE)]
  bt <- replicate(NB, { pk <- c(rs(pa), rs(pw)); b <- d[data.table(pair = pk), on = "pair", allow.cartesian = TRUE]
    c(seam_ratio(b, "dF"), seam_ratio(b, "dC")) })
  ## between-FOV share of tile focus variance (one-way ANOVA ICC)
  a <- anova(lm(focus ~ factor(fov), TI[samp == s])); k <- TI[samp == s, .N / uniqueN(fov)]
  icc <- (a$`Mean Sq`[1] - a$`Mean Sq`[2]) / (a$`Mean Sq`[1] + (k - 1) * a$`Mean Sq`[2])
  ## cross-channel coherence of within-FOV focus: DNA vs Membrane / CD45, FOV-demeaned tiles
  t <- TI[samp == s][, `:=`(fd = DNA_logR - mean(DNA_logR), fm = Membrane_logR - mean(Membrane_logR), fc = CD45_logR - mean(CD45_logR)), by = fov]
  data.table(samp = s, lag_um = L * 25, n_within = d[across == FALSE, .N], n_across = d[across == TRUE, .N], n_seams = uniqueN(d[across == TRUE, pair]),
             focus_ratio = seam_ratio(d, "dF"), focus_lo = quantile(bt[1, ], .025), focus_hi = quantile(bt[1, ], .975),
             content_ratio = seam_ratio(d, "dC"), content_lo = quantile(bt[2, ], .025), content_hi = quantile(bt[2, ], .975),
             icc_fov = icc, rho_dna_membrane = cor(t$fd, t$fm, method = "spearman"), rho_dna_cd45 = cor(t$fd, t$fc, method = "spearman"))
}))))
if (!nrow(G2)) G2 <- data.table(samp = NA_character_, focus_lo = NA_real_)
G2[, pass := !is.na(focus_lo) & focus_lo > 1]
fwrite(sg(G2), file.path(OUT, "gate2_seams.csv")); cat("\nG2 seams (MSD across / within adjacent tiles):\n"); print(sg(G2))
OPTICAL <- all(G2$pass)
LABEL <- if (OPTICAL) "focus measure passed both gates" else "FOCUS MEASURE NOT SHOWN TO BE OPTICAL (gate failed): read as image texture"
cat(LABEL, "\n")

## ---- (A) population
P <- CE[is_defect == FALSE & blank <= 0.05 & depth0 > 0 & is.finite(focus) & DNA_mean > 0]
A1 <- P[, .(n = .N, depth = median(log(depth0)), focus = median(focus), area = median(log(Area.um2))), by = .(samp, fov_id)][n >= 30]
A1s <- A1[, { ct <- cor.test(depth, focus, method = "spearman", exact = FALSE)
  m <- summary(lm(depth ~ focus + area))$coefficients
  .(n_fov = .N, rho = unname(ct$estimate), p = ct$p.value, coef_focus_adj_area = m["focus", 1], p_adj = m["focus", 4]) }, by = samp]
## within-FOV fits by demeaning (Frisch-Waugh): a FOV dummy matrix over ~700k cells would be ~4 GB
within_fit <- function(d, y, xs) {
  X <- as.data.table(lapply(xs, function(v) d[[v]])); setnames(X, xs); X[, `..y` := d[[y]]][, `..g` := d$fov_id]
  vv <- c(xs, "..y"); X[, (vv) := lapply(.SD, function(v) v - mean(v)), by = `..g`, .SDcols = vv]
  m <- lm(reformulate(xs, "..y", intercept = FALSE), X); list(m = m, r2 = summary(m)$r.squared) }
A2 <- rbindlist(lapply(names(CANVAS), function(s) {
  d <- P[samp == s & !is.na(lineage) & lineage != ""]; iqr <- IQR(d$focus)
  L <- model.matrix(~ lineage, d)[, -1, drop = FALSE]; colnames(L) <- make.names(colnames(L))
  d <- cbind(d, L); d[, `:=`(ly = log(depth0), la = log(Area.um2), lbright = log(DNA_mean))]
  base <- c("la", colnames(L))
  f0 <- within_fit(d, "ly", base); f1 <- within_fit(d, "ly", c("focus", base))
  f2 <- within_fit(d, "ly", c("focus", "lbright", base)); f3 <- within_fit(d, "ly", "focus")
  cf <- function(f) summary(f$m)$coefficients["focus", ]
  rbind(data.table(samp = s, model = "focus | FOV", n = nobs(f3$m), est = cf(f3)[1], se = cf(f3)[2]),
        data.table(samp = s, model = "focus + area + lineage | FOV", n = nobs(f1$m), est = cf(f1)[1], se = cf(f1)[2]),
        data.table(samp = s, model = "... + DNA brightness | FOV", n = nobs(f2$m), est = cf(f2)[1], se = cf(f2)[2]))[
    , `:=`(focus_iqr = iqr, depth_ratio_per_iqr = exp(est * iqr), within_r2_gain = f1$r2 - f0$r2, within_r2_focus_only = f3$r2)]
}))
fwrite(sg(A1s), file.path(OUT, "A1_fov_level.csv")); fwrite(sg(A2), file.path(OUT, "A2_within_fov.csv"))
cat("\n(A1) FOV level, median log depth0 vs median focus:\n"); print(sg(A1s))
cat("\n(A2) within FOV, log depth0 on focus:\n"); print(sg(A2))
cz <- fread("output/40_zplane/cell_z.csv.gz", select = c("cell_id", "set", "offset", "spread"))
A3 <- merge(P, cz, by = "cell_id")[set == "reference", {
  d <- copy(.SD)[, `:=`(f = focus - mean(focus), o = offset - mean(offset), sp = spread - mean(spread, na.rm = TRUE)), by = fov_id]
  .(n = .N, rho_offset = cor(d$f, d$o, method = "spearman", use = "complete.obs"),
    rho_spread = cor(d$f, d$sp, method = "spearman", use = "complete.obs")) }, by = samp]
fwrite(sg(A3), file.path(OUT, "A3_focus_vs_z.csv")); cat("\n(A3) within-FOV focus vs step-40 z metrics (dim reference):\n"); print(sg(A3))

## ---- (B) reviewed cells
rv <- fread("output/40_zplane/reviewed_cells_z.csv")
fovf <- A1[, .(fov_id, samp, fov_focus = focus)]
rv <- merge(rv, CE[, .(cell_id, fov_id, focus, cell_blank = blank, DNA_lognoise)], by = "cell_id", all.x = TRUE)
rv <- merge(rv, fovf, by = c("samp", "fov_id"), all.x = TRUE)
cat(sprintf("\nreviewed cells with focus: %d of %d\n", rv[!is.na(focus), .N], nrow(rv)))
fwrite(sg(rv), file.path(OUT, "reviewed_focus.csv"))
ib <- rv[samp == "IB1" & adequate == "yes" & !is.na(focus) & !is.na(fov_focus)]
fitB <- function(f, d, lab) { m <- lm(f, d); s <- summary(m)$coefficients
  data.table(model = lab, n = nobs(m), r2 = summary(m)$r.squared, term = rownames(s), est = s[, 1], se = s[, 2], p = s[, 4]) }
MINB <- if (SMOKE) 3L else 10L
B <- rbindlist(lapply(c("candidate", "control"), function(k) { d <- ib[kind == k]; if (nrow(d) < MINB) return(NULL)
  rbind(fitB(hrs_confidence ~ log(depth0_rv), d, "depth"), fitB(hrs_confidence ~ focus, d, "focus"),
        fitB(hrs_confidence ~ log(depth0_rv) + focus, d, "depth + focus"),
        fitB(hrs_confidence ~ log(depth0_rv) + focus + fov_focus, d, "depth + focus + FOV focus"))[, kind := k] }))
if (nrow(B)) B <- B[term != "(Intercept)"]
Bc <- ib[, .(n = .N, rho_focus_score = cor(focus, hrs_confidence, method = "spearman"),
             rho_focus_depth = cor(focus, log(depth0_rv), method = "spearman"),
             rho_fovfocus_score = cor(fov_focus, hrs_confidence, method = "spearman")), by = kind]
iba <- rv[samp == "IB1" & !is.na(focus) & adequate %in% c("yes", "no")][, inad := adequate == "no"]
Bad <- if (iba[inad == TRUE, .N] >= (if (SMOKE) 1L else 5L) && iba[inad == FALSE, .N] >= 1L) { m <- summary(glm(inad ~ focus, binomial, iba))$coefficients
  data.table(n = nrow(iba), n_inad = iba[inad == TRUE, .N], or_per_unit = exp(m["focus", 1]), p = m["focus", 4],
             med_focus_inad = iba[inad == TRUE, median(focus)], med_focus_ok = iba[inad == FALSE, median(focus)]) } else NULL
fwrite(sg(B), file.path(OUT, "B_score_models.csv")); fwrite(sg(Bc), file.path(OUT, "B_correlates.csv"))
if (!is.null(Bad)) fwrite(sg(Bad), file.path(OUT, "B_adequacy.csv"))
cat("\n(B) IB1 adequate reviewed cells, score models:\n"); print(sg(B)); print(sg(Bc)); if (!is.null(Bad)) print(sg(Bad))
writeLines(c(LABEL, sprintf("primary focus measure: %s", FOC)), file.path(OUT, "verdict.txt"))

## ---- figures
SURF <- "#fcfcfb"; INK2 <- "#52514e"; MUTED <- "#898781"; GRID <- "#e1e0d9"
SAMP_COLS <- c(IB1 = "#2a78d6", RB1 = "#eb6834")
theme_viz <- function(base = 11) theme_minimal(base_size = base) +
  theme(plot.background = element_rect(fill = SURF, colour = NA), panel.background = element_rect(fill = SURF, colour = NA),
        panel.grid.major = element_line(colour = GRID, linewidth = .25), panel.grid.minor = element_blank(),
        axis.text = element_text(colour = MUTED, size = base - 2), axis.title = element_text(colour = INK2, size = base - 1),
        plot.title = element_text(face = "bold", size = base + 1), plot.subtitle = element_text(colour = INK2, size = base - 2),
        strip.text = element_text(face = "bold", hjust = 0), legend.position = "top", legend.justification = "left")
sf <- function(n, p, w, h) { ggsave(file.path(FIG, n), p, width = w, height = h, dpi = 150, bg = SURF); cat("wrote", file.path(FIG, n), "\n") }
cl <- melt(CAL[, .(cell_id, samp, `0` = log(R_blur0), `1` = log(R_blur1), `2` = log(R_blur2), `3` = log(R_blur3))], id.vars = c("cell_id", "samp"))
sf("gate1_calibration.png", ggplot(cl, aes(variable, value, group = cell_id, colour = samp)) + geom_line(alpha = .12) +
     stat_summary(aes(group = samp), fun = median, geom = "line", linewidth = 1.2) + scale_colour_manual(values = SAMP_COLS, name = NULL) +
     labs(x = "added blur (passes of a 3x3 box)", y = "log focus R (DNA)", title = "Gate 1: the focus measure falls with added blur") + theme_viz(), 6, 4)
sf("A1_fov_depth_vs_focus.png", ggplot(A1, aes(focus, depth, colour = samp)) + geom_point(size = 1.4, alpha = .7) +
     geom_smooth(method = "lm", formula = y ~ x, se = FALSE) + scale_colour_manual(values = SAMP_COLS, name = NULL) +
     labs(x = "FOV median log focus (DNA)", y = "FOV median log depth0", title = "Transcript depth against image focus, per FOV", subtitle = LABEL) + theme_viz(), 6.5, 4.4)
if (nrow(ib)) sf("B_score_vs_focus.png", ggplot(ib, aes(focus, hrs_confidence, colour = kind)) + geom_jitter(width = 0, height = .15, size = 1.8, alpha = .75) +
     geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = .8) +
     scale_colour_manual(values = c(candidate = "#2a78d6", control = "#8c8c8c"), name = NULL) + scale_y_continuous(breaks = 1:5) +
     labs(x = "log focus R (DNA, 20 um box)", y = "reader's score (jittered)", title = "Reader's score against image focus, IB1 adequate", subtitle = LABEL) + theme_viz(), 6.5, 4.2)
cat("wrote", OUT, "\n")
