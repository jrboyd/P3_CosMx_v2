## ============================================================================
## Step 46 -- Nuclear FORM of the resegmented candidates: lobation, multinucleation, chromatin.
##
## WHY. Step 44 asked whether nuclear shape carries the reader's depth-score link and found its
## "lobes" (DNA maxima in a field-thresholded mask) were texture inside one nucleus, or slivers between
## neighbours; its reading was "a large irregular nucleus caught whole". Step 45 supplied what step 44
## lacked: field-independent nuclei (Cellpose) and whole-cell units (rule B). Step 45's T1 already
## found main-nucleus AREA and SOLIDITY add nothing over depth; this step measures what those miss.
##
## MEASURES (46_nuclear_form.py, every Cellpose nucleus; fixed before running). Per unit, of its MAIN
## nucleus (largest overlap) unless noted:
##   log_area    log main-nucleus area (reported; step 45 showed it adds nothing for the reader)
##   n_lobes     bodies separated by a waist (distance-transform levels; >= 0.5 um peak above the waist)
##   n_indent    convexity defects >= 1 um deep
##   form        4 pi A / P^2 (outline irregularity)
##   elong       1 - minor / major axis
##   dna_rel     main-nucleus DNA mean / FOV median nucleus (hyper- vs hypochromasia)
##   dna_cv      chromatin texture (interior SD / mean)
##   clear_frac  interior below half the nucleus median (vesicular chromatin, nucleoli)
##   n_dark      dark interior holes >= 0.5 um^2 (nucleoli-like)
##   n_owned     Cellpose nuclei the UNIT owns (>= 8 um^2, >= half inside): multinucleation, or a
##               lobed nucleus Cellpose split
## GATE L0 (calibration, before any test is read): among dim controls owning their main nucleus, >= 85%
##   have n_lobes == 1 and the median main area is 15-60 um^2 (lymphocyte-sized). Fail -> the lobe and
##   indent measures are not interpreted.
## TESTS (unit = rule B, the whole cell; poly reported beside it)
##   A reader   adequate IB1 candidates: each measure's Spearman with log depth and score; score ~ log
##              depth + measure, BH over the 10. CARRIES the link if (a) |rho with depth| >= 0.2,
##              (b) q < 0.1 given depth, (c) depth's coefficient falls >= 1/3 (step 44's rule).
##              Score and depth by n_lobes / n_indent / n_owned strata.
##   B sources  per band (>= 50 run, 20-49 run): seed B unit minus its paired dim control (same FOV and
##              polygon-area decile), FOV cluster bootstrap, BH over measures within band. Controls are
##              matched on POLYGON area, so a size difference is partly the merge; read form measures.
##   C RNA      within each band's seeds: partial Spearman of each measure with RNA d-likeness per
##              transcript (step 45, chemokines excluded), both residualised on log depth and FOV
##              (within-FOV); FOV cluster bootstrap CI, BH within band. Tests "morphology-HRS-like and
##              RNA-HRS-like are different cells" on whole cells instead of polygons.
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/46_submit_nuclear_form.sh [smoke]
## ============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE); SMOKE <- "smoke" %in% args
OUT <- if (SMOKE) "output/46_nuclear_form_smoke" else "output/46_nuclear_form"
RUNS <- c(b50 = "output/45_hrs_units", b20 = "output/45_hrs_units_dim")
UM2 <- 0.120280945^2; NUC_MIN <- 8; N_BOOT <- if (SMOKE) 50L else 1000L
MEAS <- c("log_area", "n_lobes", "n_indent", "form", "elong", "dna_rel", "dna_cv", "clear_frac", "n_dark", "n_owned")
set.seed(46)
sg <- function(DT) DT[, lapply(.SD, function(x) if (is.double(x)) signif(x, 4) else x)]   # doubles only: nuc ids exceed 4 digits
pboot <- function(x) { x <- x[is.finite(x)]; n <- length(x); min(1, 2 * min((1 + sum(x <= 0)) / (1 + n), (1 + sum(x >= 0)) / (1 + n))) }
fovboot <- function(DT, stat) { fv <- unique(DT$fov)
  replicate(N_BOOT, stat(DT[data.table(fov = sample(fv, replace = TRUE)), on = "fov", allow.cartesian = TRUE, nomatch = 0])) }

FM <- rbindlist(lapply(list.files(OUT, "^form_[0-9]+\\.csv$", full.names = TRUE), fread))
stopifnot(nrow(FM) > 0)
FM[, elong := 1 - minor_um / pmax(major_um, 1e-9)]
cat(sprintf("nuclei measured: %d in %d FOVs\n", nrow(FM), uniqueN(FM$fov)))
OV <- rbindlist(lapply(list.files(RUNS[["b50"]], "^overlap_[0-9]+\\.csv$", full.names = TRUE), fread))[fov %in% FM$fov]
NUC <- rbindlist(lapply(list.files(RUNS[["b50"]], "^nuclei_[0-9]+\\.csv$", full.names = TRUE), fread))[fov %in% FM$fov]
OV[, node := paste(fov, cell_ID, sep = ":")]

unit_form <- function(run) {
  d <- RUNS[[run]]
  U <- fread(file.path(d, "unit_members.csv.gz"))[rule %in% c("poly", "B", "control")]
  US <- fread(file.path(d, "units.csv.gz"))[rule %in% c("poly", "B", "control"),
                                            .(unit, seed, rule, fov, depth0, n_members, dlike_pt, seed_id, seed_chemo, reviewed)]
  UO <- merge(U[, .(unit, node)], OV[, .(node, fov, nuc, px)], by = "node", allow.cartesian = TRUE)[, .(inside = sum(px)), by = .(unit, fov, nuc)]
  UO <- merge(UO, NUC[, .(fov, nuc, size = px)], by = c("fov", "nuc"))[inside * UM2 >= 1]
  UO[, owned := size * UM2 >= NUC_MIN & inside / size >= 0.5]
  own <- UO[, .(n_owned = sum(owned)), by = unit]
  main <- UO[order(unit, -inside)][, .SD[1], by = unit][, .(unit, fov, nuc, capture = inside / size, main_owned = owned)]
  main <- merge(main, FM, by = c("fov", "nuc"))
  main[, log_area := log(area_um2)]
  r <- merge(US, merge(main[, !"fov"], own, by = "unit"), by = "unit", all.x = TRUE)
  r[is.na(n_owned), n_owned := 0L]
  r[, run := run][] }
UF <- rbindlist(lapply(names(RUNS)[file.exists(file.path(RUNS, "units.csv.gz"))], unit_form), fill = TRUE)
if (SMOKE) UF <- UF[fov %in% FM$fov]
fwrite(sg(UF), file.path(OUT, "unit_form.csv.gz"))
cat(sprintf("units with a main nucleus: %s\n", paste(UF[, .(n = sum(!is.na(nuc)), N = .N), by = .(run, rule)][, sprintf("%s/%s %d of %d", run, rule, n, N)], collapse = "; ")))

## ---- gate L0
ctl <- UF[rule == "control" & main_owned == TRUE]
L0 <- data.table(n_controls = nrow(ctl), one_lobe = ctl[, mean(n_lobes == 1)], zero_lobe = ctl[, mean(n_lobes == 0)],
                 indent0 = ctl[, mean(n_indent == 0)], area_med = ctl[, median(area_um2)])
L0[, pass := one_lobe >= 0.85 & area_med >= 15 & area_med <= 60]
LOBE_OK <- isTRUE(L0$pass)
fwrite(sg(L0), file.path(OUT, "gate_L0.csv")); cat("\nGATE L0 (dim controls):\n"); print(sg(L0))
fwrite(sg(UF[!is.na(nuc), c(list(n = .N), lapply(.SD, function(x) as.numeric(median(x, na.rm = TRUE))), list(lobes2 = mean(n_lobes >= 2), indent1 = mean(n_indent >= 1), multi = mean(n_owned >= 2))),
             by = .(run, rule), .SDcols = c("area_um2", MEAS[-1], "capture")]), file.path(OUT, "medians_by_group.csv"))

## ---- A reader
rv <- fread("output/40_zplane/reviewed_cells_z.csv")[samp == "IB1" & adequate == "yes" & kind == "candidate"]
A <- merge(rv[, .(seed_id = cell_id, score = hrs_confidence, depth0_rv)], UF[run == "b50" & rule == "B"], by = "seed_id")
A[, lpd := log(depth0_rv)]
cat(sprintf("\nA: adequate IB1 candidates with a B-unit main nucleus: %d of %d\n", A[!is.na(nuc), .N], nrow(rv)))
TA <- NULL
if (A[!is.na(nuc), .N] >= 15) {
  m0 <- coef(lm(score ~ lpd, A[!is.na(nuc)]))[["lpd"]]
  TA <- rbindlist(lapply(MEAS, function(v) { d <- A[is.finite(get(v)) & is.finite(lpd)]
    if (uniqueN(d[[v]]) < 2) return(data.table(measure = v, n = nrow(d), rho_depth = NA_real_, rho_score = NA_real_, coef = NA_real_,
                                               p_given_depth = NA_real_, depth_alone = m0, depth_with = NA_real_, note = sprintf("constant (%s)", d[[v]][1])))
    f <- summary(lm(as.formula(paste("score ~ lpd +", v)), d))$coefficients
    data.table(measure = v, n = nrow(d), rho_depth = cor(d[[v]], d$lpd, method = "spearman"), rho_score = cor(d[[v]], d$score, method = "spearman"),
               coef = f[v, 1], p_given_depth = f[v, 4], depth_alone = m0, depth_with = f["lpd", 1], note = "") }), fill = TRUE)
  TA[, `:=`(q = p.adjust(p_given_depth, "BH"), drop_frac = 1 - depth_with / depth_alone)]
  TA[, carries := !is.na(q) & abs(rho_depth) >= 0.2 & q < 0.1 & drop_frac >= 1 / 3]
  if (!LOBE_OK) TA[measure %in% c("n_lobes", "n_indent"), carries := NA]
  fwrite(sg(TA), file.path(OUT, "A_reader.csv")); cat("\nA reader (B unit; step-44 rule):\n"); print(sg(TA))
  trk <- TA[!is.na(rho_depth) & abs(rho_depth) >= 0.2, measure]
  if (length(trk)) { f <- summary(lm(as.formula(paste("score ~ lpd +", paste(trk, collapse = " + "))), A[complete.cases(A[, c("lpd", trk), with = FALSE])]))
    cat(sprintf("all depth-tracking measures together (%s): depth %.2f -> %.2f, R2 %.3f\n", paste(trk, collapse = ", "), m0, f$coefficients["lpd", 1], f$r.squared)) }
  strat <- function(v, d) d[, .(n = .N, score = mean(score), depth_med = median(depth0_rv)), by = .(level = pmin(get(v), 3))][, measure := v][]
  strata <- rbind(strat("n_lobes", A[!is.na(nuc)]), strat("n_indent", A[!is.na(nuc)]), strat("n_owned", A))[order(measure, level)]
  fwrite(sg(strata), file.path(OUT, "A_strata.csv")); cat("\nscore by stratum (3 = 3+):\n"); print(sg(strata))
  s44 <- "output/44_nuclear_mediator/reviewed_nuclear.csv"
  if (file.exists(s44)) { x <- merge(A, fread(s44)[, .(seed_id = cell_id, n_maxima)], by = "seed_id")
    cat(sprintf("step-44 maxima vs n_lobes: rho %.2f (n %d); vs n_indent %.2f\n", x[, cor(n_maxima, n_lobes, method = "spearman", use = "complete")],
                x[!is.na(n_maxima) & !is.na(n_lobes), .N], x[, cor(n_maxima, n_indent, method = "spearman", use = "complete")])) }
  fwrite(sg(A), file.path(OUT, "A_candidates.csv"))
}

## ---- B sources vs paired dim controls, per band
TB <- rbindlist(lapply(unique(UF$run), function(r) {
  cp <- fread(file.path(RUNS[[r]], "controls.csv"))
  rbindlist(lapply(c("B", "poly"), function(rl) {
    s <- UF[run == r & rule == rl & !is.na(nuc)]; c0 <- UF[run == r & rule == "control" & !is.na(nuc)]
    pr <- merge(cp[, .(seed, cseed = ctl_seed)], s, by = "seed")
    pr <- merge(pr, c0[, c("seed", MEAS), with = FALSE], by.x = "cseed", by.y = "seed", suffixes = c("", "_c"))
    rbindlist(lapply(MEAS, function(v) { pr[, dlt := get(v) - get(paste0(v, "_c"))]; d <- pr[is.finite(dlt)]
      bt <- fovboot(d, function(x) mean(x$dlt))
      data.table(band = r, unit = rl, measure = v, n_pairs = nrow(d), seed_mean = mean(d[[v]]), ctl_mean = mean(d[[paste0(v, "_c")]]),
                 diff = mean(d$dlt), lo = quantile(bt, .025), hi = quantile(bt, .975), p = pboot(bt)) })) }))
}))
TB[, q := p.adjust(p, "BH"), by = .(band, unit)]
if (!LOBE_OK) TB[measure %in% c("n_lobes", "n_indent"), q := NA]
fwrite(sg(TB), file.path(OUT, "B_sources_vs_controls.csv")); cat("\nB sources (seed unit) minus paired dim control:\n"); print(sg(TB[unit == "B"]))

## ---- C RNA d-likeness vs form, within FOV, given depth
TC <- rbindlist(lapply(unique(UF$run), function(r) {
  s <- UF[run == r & rule == "B" & !is.na(nuc) & is.finite(dlike_pt) & depth0 > 0][, ld := log(depth0)]
  s <- s[fov %in% s[, .N, by = fov][N >= 3, fov]]
  if (nrow(s) < 30) return(NULL)
  res <- function(y, d) resid(lm(y ~ ld + factor(fov), d))
  rbindlist(lapply(MEAS, function(v) { d <- s[is.finite(get(v))]
    d[, `:=`(ry = rank(res(rank(get(v)), d)), rx = rank(res(rank(dlike_pt), d)))]
    bt <- fovboot(d, function(x) cor(x$rx, x$ry))
    data.table(band = r, measure = v, n = nrow(d), n_fov = uniqueN(d$fov), partial_rho = cor(d$rx, d$ry),
               raw_rho = cor(d[[v]], d$dlike_pt, method = "spearman"), lo = quantile(bt, .025, na.rm = TRUE), hi = quantile(bt, .975, na.rm = TRUE), p = pboot(bt)) })) }))
if (!is.null(TC) && nrow(TC)) { TC[, q := p.adjust(p, "BH"), by = band]; if (!LOBE_OK) TC[measure %in% c("n_lobes", "n_indent"), q := NA]
  fwrite(sg(TC), file.path(OUT, "C_rna_vs_form.csv")); cat("\nC RNA d-likeness vs nuclear form (within FOV, given log depth):\n"); print(sg(TC)) }

writeLines(c(sprintf("L0 lobe calibration: %s (one-lobe share in dim controls %.2f, median area %.0f um2)", if (LOBE_OK) "PASS" else "FAIL", L0$one_lobe, L0$area_med),
             sprintf("A reader, carries the depth link: %s", if (is.null(TA)) "not run" else if (any(TA$carries, na.rm = TRUE)) paste(TA[carries == TRUE, measure], collapse = ", ") else "none"),
             sprintf("A reader, predicts score given depth (q < 0.1): %s", if (is.null(TA)) "-" else if (any(TA$q < 0.1, na.rm = TRUE)) paste(TA[q < 0.1 & !is.na(q), sprintf("%s %+.2f", measure, coef)], collapse = ", ") else "none"),
             sprintf("B sources differ from controls (q < 0.05, B unit): %s", paste(TB[unit == "B" & q < 0.05, sprintf("%s:%s %+.3g", band, measure, diff)], collapse = ", ")),
             sprintf("C RNA-form partial (q < 0.05): %s", if (is.null(TC) || !nrow(TC)) "not run" else paste(TC[q < 0.05, sprintf("%s:%s %+.2f", band, measure, partial_rho)], collapse = ", "))),
           file.path(OUT, "verdict.txt"))
cat("\n"); cat(readLines(file.path(OUT, "verdict.txt")), sep = "\n")
