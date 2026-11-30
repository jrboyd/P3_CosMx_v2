## ============================================================================
## Step 40 -- Is "depth" how well the 5 um section caught the cell? A z-plane test.
##
## QUESTION. Step 38 found the pathologist's score among bright IB1 cells tracks depth0
## (non-chemokine transcripts per polygon), and that depth beats polygon area. One reading
## is biological (bright-deep = the source cell, bright-shallow = fragment / spill-over);
## another is GEOMETRIC: an HRS cell is 20-50 um across and the section ~5 um thick, so a
## section that grazes a cell near its top or bottom yields a small polygon, few
## transcripts, and no visible nucleus -- the reader cannot call what was not cut.
##
## WHAT z IS. Every transcript in the tx file carries `z`, an integer imaging plane 0-7
## through the section. Detection climbs steeply toward one face (IB1: plane 7 holds ~10x
## plane 0; RB1 ~3x), so raw z is dominated by that gradient. Every metric below is
## RELATIVE TO THE CELL'S OWN FOV, whose z profile comes from all cell-assigned transcripts.
##
## DESIGN (fixed before running)
##   cells     every reviewed cell (step 38, both samples); every step-29 source (>= 10);
##             20,000 random dim (< 10) matched-tier defect-free cells per sample as the
##             reference population. Transcripts: all except CCL17, CCL22, Negative*,
##             SystemControl* (so the count is depth0's, and spill-over clouds do not set z).
##   metrics   per cell, against its FOV's z distribution (mean m_f, SD s_f):
##               offset   = (cell mean z - m_f) / s_f   signed; < 0 = toward the low-detection face
##               spread   = cell SD of z / s_f          ~1 if the cell fills the section like
##                                                      the average transcript does
##               planes50 = expected number of distinct planes in a 50-transcript subsample
##                          (hypergeometric, exact) minus the same for the FOV profile --
##                          count-matched, so it does not grow with depth by construction.
##   GRAZING predicts: shallow cells have LOW spread / planes50 and |offset| away from 0;
##   specifically a NEGATIVE offset if clipping toward the low-detection face is what
##   removes transcripts.
##   tests     (A) reference + sources: depth0 vs the metrics, within sample, with area --
##             does section geometry explain depth in general? (B) adequate IB1 candidates:
##             score ~ log depth0 with and without the z metrics -- does depth's effect on the
##             reader shrink when geometry is in the model? (C) the shallowest candidates'
##             metrics as percentiles of the reference. (D) candidates vs matched controls.
##
## LIMITS. 8 planes over ~5 um is coarse; z is the imaging focal plane, so a transcript's
## plane is an estimate. A low spread can also come from a cell that is genuinely thin in z
## (flattened). The test can SUPPORT geometry; it cannot prove biology absent.
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   sbatch ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/40_submit_zplane.sh [smoke]
##   (runs: this script `select` -> one awk pass per sample over the tx file -> `analyze`)
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args  <- commandArgs(trailingOnly = TRUE)
MODE  <- args[1]; SMOKE <- "smoke" %in% args
OUT   <- if (SMOKE) "output/40_zplane_smoke" else "output/40_zplane"
FIG   <- file.path(OUT, "figures"); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
SLIDE <- c(IB1 = 2L, RB1 = 1L)            # c_2_ = IB1, c_1_ = RB1 (CLAUDE.md)
N_REF <- if (SMOKE) 2000L else 20000L
SUB   <- 50L                              # subsample size for planes50
MIN_TX <- 50L                             # cells with fewer transcripts get planes50 = NA
set.seed(40)
r3 <- function(x) round(x, 3)

## ============================================================ select
if (MODE == "select") {
  reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
               select = c("cell_id", "samp", "is_defect", "tier_matched", "nCount_RNA", "chemo_ct"))
  reg <- reg[tier_matched == TRUE & is_defect == FALSE]
  src <- fread("output/29_bright_cells/source_cells.csv.gz", select = c("cell_id", "samp"))
  rv  <- fread("output/38_pathology_review/review_cells.csv", select = c("cell_id", "samp"))
  ref <- reg[chemo_ct < 10 & !cell_id %in% c(src$cell_id, rv$cell_id), .SD[sample(.N, min(.N, N_REF))], by = samp]
  sel <- unique(rbind(rv[, .(cell_id, samp, set = "reviewed")], src[, .(cell_id, samp, set = "source")],
                      ref[, .(cell_id, samp, set = "reference")]), by = "cell_id")
  ## reviewed beats source beats reference when a cell is in two sets (unique keeps the first)
  for (s in names(SLIDE)) {
    x <- sel[samp == s]
    stopifnot(all(startsWith(x$cell_id, sprintf("c_%d_", SLIDE[[s]]))))
    writeLines(x$cell_id, file.path(OUT, sprintf("keys_%s.txt", s)))
  }
  fwrite(sel, file.path(OUT, "selected_cells.csv"))
  cat(sprintf("selected: %s\n", paste(sel[, .N, by = .(samp, set)][, sprintf("%s %s %d", samp, set, N)], collapse = "; ")))
  quit(save = "no")
}

## ============================================================ analyze
stopifnot(MODE == "analyze")
sel <- fread(file.path(OUT, "selected_cells.csv"))
rd_z <- function(s) {
  z <- fread(file.path(OUT, sprintf("z_%s.csv", s)), header = FALSE, col.names = c("kind", "key", "z", "n"))
  list(C = z[kind == "C", .(cell_id = key, z = as.integer(z), n)],
       F = z[kind == "F", .(fov = as.integer(key), z = as.integer(z), n)][, samp := s])
}
zz <- lapply(names(SLIDE), rd_z)
C  <- rbindlist(lapply(zz, `[[`, "C")); Fz <- rbindlist(lapply(zz, `[[`, "F"))
C[, fov := as.integer(tstrsplit(cell_id, "_", keep = 3)[[1]])]
C <- merge(C, sel[, .(cell_id, samp, set)], by = "cell_id")
cat(sprintf("cells with transcripts: %d of %d selected; FOV profiles: %d\n", uniqueN(C$cell_id), nrow(sel), uniqueN(Fz[, .(samp, fov)])))

## global gradient, for the record
grad <- Fz[, .(n = sum(n)), by = .(samp, z)][, share := n / sum(n), by = samp][order(samp, z)]
fwrite(grad, file.path(OUT, "z_profile_by_sample.csv"))
cat("\nshare of cell-assigned transcripts per plane:\n"); print(dcast(grad, z ~ samp, value.var = "share")[, lapply(.SD, r3)])

## FOV profile summaries
fs <- Fz[, { N <- sum(n); m <- sum(z * n) / N
  q <- setNames(numeric(8), 0:7); q[as.character(z)] <- n / N
  .(n_fov = N, m_f = m, s_f = sqrt(sum(n * (z - m)^2) / (N - 1)),
    planes50_fov = sum(1 - (1 - q)^SUB)) }, by = .(samp, fov)]

## per-cell metrics
hyp_planes <- function(np, N, k) {         # expected distinct planes in k draws w/o replacement
  if (N < k) return(NA_real_)
  sum(1 - exp(lchoose(N - np, k) - lchoose(N, k)))
}
cz <- C[, { N <- sum(n); m <- sum(z * n) / N
  .(n_tx = N, m_c = m, sd_c = if (N > 1) sqrt(sum(n * (z - m)^2) / (N - 1)) else NA_real_,
    planes = sum(n > 0), planes50_raw = if (N >= MIN_TX) hyp_planes(n, N, SUB) else NA_real_) },
  by = .(cell_id, samp, set, fov)]
cz <- merge(cz, fs, by = c("samp", "fov"))
cz[, `:=`(offset = (m_c - m_f) / s_f, spread = sd_c / s_f, planes50 = planes50_raw - planes50_fov)]

reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "nCount_RNA", "chemo_ct", "Area.um2", "region"))
cz <- merge(cz, reg, by = "cell_id", all.x = TRUE)
cz[, depth0 := nCount_RNA - chemo_ct]
cat(sprintf("transcripts counted vs depth0 (should match; Spearman): %.3f, median ratio %.3f\n",
            cor(cz$n_tx, cz$depth0, method = "spearman", use = "complete.obs"), median(cz$n_tx / cz$depth0, na.rm = TRUE)))
fwrite(cz[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 4) else x)], file.path(OUT, "cell_z.csv.gz"))

## ---- (A) does section geometry explain depth in general?
A <- rbindlist(lapply(c("reference", "source"), function(st) rbindlist(lapply(names(SLIDE), function(s) {
  d <- cz[samp == s & set == st & !is.na(depth0) & depth0 > 0 & !is.na(planes50)]
  if (nrow(d) < 50) return(NULL)
  sp <- function(v) cor(log(d$depth0), d[[v]], method = "spearman")
  f  <- summary(lm(log(depth0) ~ log(Area.um2) + spread + offset + I(offset^2), d))
  f0 <- summary(lm(log(depth0) ~ log(Area.um2), d))
  data.table(set = st, samp = s, n = nrow(d), rho_spread = sp("spread"), rho_offset = sp("offset"),
             rho_planes50 = sp("planes50"), rho_area = sp("Area.um2"),
             r2_area_only = f0$r.squared, r2_area_plus_z = f$r.squared,
             coef_spread = f$coefficients["spread", 1], p_spread = f$coefficients["spread", 4],
             coef_offset = f$coefficients["offset", 1], p_offset = f$coefficients["offset", 4])
}))))
fwrite(A[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)], file.path(OUT, "depth_vs_geometry.csv"))
cat("\n(A) depth vs section geometry (rho with log depth0; R2 of log depth0 ~ area, then + z metrics):\n"); print(A[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
DEC <- cz[!is.na(depth0) & depth0 > 0, .(n = .N, spread_med = median(spread, na.rm = TRUE), offset_med = median(offset, na.rm = TRUE),
                                          planes50_med = median(planes50, na.rm = TRUE), area_med = median(Area.um2, na.rm = TRUE),
                                          depth_med = as.numeric(median(depth0))),
          by = .(samp, set, decile = cut(depth0, unique(quantile(depth0, 0:10 / 10)), include.lowest = TRUE, labels = FALSE))][order(samp, set, decile)]
fwrite(DEC[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)], file.path(OUT, "geometry_by_depth_decile.csv"))

## ---- (B)-(D) the reviewed cells
rv <- fread("output/38_pathology_review/review_cells.csv", colClasses = list(character = c("adequate", "repeat_of")))[repeat_of == ""]
rv <- merge(rv[, .(cell_id, samp, kind, stratum, adequate, hrs_confidence, depth0_rv = depth0, Area.um2_rv = Area.um2, chemo)],
            cz[, .(cell_id, n_tx, offset, spread, planes50, planes)], by = "cell_id", all.x = TRUE)
if (!SMOKE) stopifnot(rv[is.na(spread), .N] <= 2)    # every reviewed cell should have been read
fwrite(rv, file.path(OUT, "reviewed_cells_z.csv"))

ib <- rv[samp == "IB1" & adequate == "yes" & !is.na(spread)]
cand <- ib[kind == "candidate"]
if (nrow(cand) < 10 || ib[kind == "control", .N] < 5) { cat("too few reviewed cells with z (smoke?) -- (B)-(D) skipped\n"); ib <- NULL } else {
fitB <- function(f, d, lab) { m <- lm(f, d); s <- summary(m)$coefficients
  data.table(model = lab, n = nobs(m), r2 = summary(m)$r.squared, term = rownames(s), estimate = s[, 1], se = s[, 2], p = s[, 4]) }
B <- rbind(
  fitB(hrs_confidence ~ log(depth0_rv), cand, "score ~ depth"),
  fitB(hrs_confidence ~ spread + offset + I(offset^2), cand, "score ~ geometry"),
  fitB(hrs_confidence ~ log(depth0_rv) + spread + offset + I(offset^2), cand, "score ~ depth + geometry"),
  if (cand[!is.na(planes50), .N] >= 20) fitB(hrs_confidence ~ log(depth0_rv) + planes50, cand[!is.na(planes50)], "score ~ depth + planes50"))
fwrite(B[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)], file.path(OUT, "score_models_geometry.csv"))
cat("\n(B) IB1 adequate candidates:\n"); print(B[term != "(Intercept)", lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
Bc <- rbindlist(lapply(c("spread", "offset", "planes50"), function(v) rbindlist(lapply(c("candidate", "control"), function(k) {
  d <- ib[kind == k & !is.na(get(v))]; if (nrow(d) < 8) return(NULL)
  ct <- cor.test(d$hrs_confidence, d[[v]], method = "spearman", exact = FALSE)
  cd <- cor.test(log(d$depth0_rv), d[[v]], method = "spearman", exact = FALSE)
  data.table(variable = v, kind = k, n = nrow(d), rho_score = unname(ct$estimate), p_score = ct$p.value,
             rho_depth = unname(cd$estimate), p_depth = cd$p.value) }))))
fwrite(Bc[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)], file.path(OUT, "reviewed_geometry_correlates.csv"))
cat("\nSpearman with the score and with depth, IB1 adequate:\n"); print(Bc[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])

## (C) shallowest candidates against the IB1 reference distribution
refI <- cz[samp == "IB1" & set == "reference"]
pctl <- function(v, x) if (is.na(x)) NA_real_ else mean(refI[[v]] <= x, na.rm = TRUE)
Csh <- cand[order(depth0_rv)][1:min(6, .N), .(cell_id, stratum, chemo, depth0 = depth0_rv, area = r3(Area.um2_rv), hrs_confidence, n_tx,
                                               spread = r3(spread), spread_pct = r3(mapply(pctl, "spread", spread)),
                                               offset = r3(offset), offset_pct = r3(mapply(pctl, "offset", offset)),
                                               planes50 = r3(planes50), planes = planes)]
fwrite(Csh, file.path(OUT, "shallowest_candidates.csv"))
cat("\n(C) shallowest IB1 candidates (percentiles within the IB1 dim reference):\n"); print(Csh)

## (D) candidates vs controls
D <- ib[, .(n = .N, spread_med = median(spread), offset_med = median(offset), planes50_med = median(planes50, na.rm = TRUE),
            depth_med = as.numeric(median(depth0_rv))), by = kind]
wt <- function(v) wilcox.test(ib[kind == "candidate"][[v]], ib[kind == "control"][[v]], exact = FALSE)$p.value
D[, `:=`(p_spread = wt("spread"), p_offset = wt("offset"))]
fwrite(D[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)], file.path(OUT, "candidates_vs_controls_geometry.csv"))
cat("\n(D) candidates vs controls (IB1 adequate):\n"); print(D)
}

## ---- figures
SURF <- "#fcfcfb"; INK2 <- "#52514e"; MUTED <- "#898781"; GRID <- "#e1e0d9"
theme_viz <- function(base = 11) theme_minimal(base_size = base) +
  theme(plot.background = element_rect(fill = SURF, colour = NA), panel.background = element_rect(fill = SURF, colour = NA),
        panel.grid.major = element_line(colour = GRID, linewidth = .25), panel.grid.minor = element_blank(),
        axis.text = element_text(colour = MUTED, size = base - 2), axis.title = element_text(colour = INK2, size = base - 1),
        plot.title = element_text(face = "bold", size = base + 1), plot.subtitle = element_text(colour = INK2, size = base - 2),
        strip.text = element_text(face = "bold", hjust = 0), legend.position = "top", legend.justification = "left")
sf <- function(n, p, w, h) { ggsave(file.path(FIG, n), p, width = w, height = h, dpi = 150, bg = SURF); cat("wrote", file.path(FIG, n), "\n") }
SAMP_COLS <- c(IB1 = "#2a78d6", RB1 = "#eb6834")
sf("z_profile.png", ggplot(grad, aes(z, share, colour = samp)) + geom_line(linewidth = .8) + geom_point(size = 2) +
     scale_colour_manual(values = SAMP_COLS, name = NULL) + scale_x_continuous(breaks = 0:7) +
     labs(x = "imaging plane z", y = "share of cell-assigned transcripts", title = "Detection climbs toward one face of the section") + theme_viz(), 6, 3.6)
dl <- melt(DEC, id.vars = c("samp", "set", "decile", "n", "depth_med", "area_med"), measure.vars = c("spread_med", "offset_med", "planes50_med"))
dl[, variable := factor(variable, c("spread_med", "offset_med", "planes50_med"), c("spread (cell SD / FOV SD)", "offset (SD units)", "planes in 50 transcripts, vs FOV"))]
sf("geometry_by_depth.png", ggplot(dl, aes(depth_med, value, colour = samp, linetype = set)) + geom_line(linewidth = .7) + geom_point(size = 1.4) +
     facet_wrap(~variable, scales = "free_y", nrow = 1) + scale_x_log10() + scale_colour_manual(values = SAMP_COLS, name = NULL) +
     scale_linetype_manual(values = c(reference = "solid", source = "22"), name = NULL) +
     labs(x = "depth0, decile median (log)", y = "decile median", title = "Section geometry against depth",
          subtitle = "Grazing predicts spread and plane coverage falling, and offset moving from 0, as depth falls") + theme_viz(), 11, 3.8)
if (!is.null(ib)) sf("reviewed_geometry.png", ggplot(ib, aes(spread, hrs_confidence, colour = kind)) + geom_jitter(width = 0, height = .15, size = 1.8, alpha = .75) +
     geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = .8) +
     scale_colour_manual(values = c(candidate = "#2a78d6", control = "#8c8c8c"), name = NULL) + scale_y_continuous(breaks = 1:5) +
     labs(x = "spread (cell z SD / FOV z SD)", y = "reader's score (jittered)", title = "Reader's score against how much of the section the cell fills") + theme_viz(), 6.5, 4)
cat("wrote", OUT, "\n")
