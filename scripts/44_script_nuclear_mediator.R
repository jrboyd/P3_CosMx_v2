## ============================================================================
## Step 44 -- Does NUCLEAR SHAPE carry the link between depth and the reader's score?
##
## CONTEXT. Among adequate IB1 candidates the reader's score follows log depth0 (coef 1.46, step 38).
## The reader sees no transcripts, so the link must run through something visible or through a
## common cause. Already excluded (docs/claude/pathology_review.md): area, z geometry (40), image
## focus (43), FOV yield, damage, edge, hotspot, spill-over proximity, composite depth, activation
## state, and all 40 step-41 intensity/texture tile features. What a pathologist actually reads is
## nuclear FORM, which those summaries do not capture. This step measures it inside each reviewed
## cell's vendor polygon with step 34's method (34_nuclear_in_polygon.py).
##
## POLYGONS. The vendor polygon file is on netfiles (down 2026-12-07/08); step 35 saved FOV-local
## vertices for its 436 fields (output/35_giant_cells/polygons/<samp>_<fov>.csv: fov, cellID, x, y).
## Canvas px by the analytic transform (cosmx_local_to_px): X = x0 + 4255 - x, Y = y0 + y, with x0/y0
## from step 35's fov_list.csv. CHECK: the vertex mean must land on the step-43 centroid (fitted mm
## affine, an independent route): median offset < 2 um, else stop. Coverage: 89 of 93 adequate IB1
## candidates; only 16 of 39 IB1 controls, so controls are descriptive.
##
## DESIGN (fixed before running)
##   measures (step 34, pre-listed): nuc_area, has_nucleus, n_maxima (lobation), n_holes (nucleoli /
##     clearing), nuc_ar, dna_rel (overall DNA level in the polygon), pale_area, pale_frac, pale_cv,
##     pale_n_holes, bright_outside, poly_area (polygon area as measured on the image).
##   (1) each measure: Spearman with log depth and with the score; score ~ log depth + measure, BH
##       over the 12 measures.
##   (2) mediation: depth's coefficient with ALL measures that correlate with depth at |rho| >= 0.2
##       in the model. A measure CARRIES the link if it (a) tracks depth, (b) predicts the score given
##       depth (q < 0.1) and (c) the depth coefficient falls by >= 1/3 with it in.
##   n = 89 gives ~80% power for a partial correlation of ~0.3; a null here bounds, it does not close.
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/44_submit_nuclear.sh
## ============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE); MODE <- args[1]
OUT <- "output/44_nuclear_mediator"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
UM <- 0.120280945; FOVPX <- 4256L
sg <- function(DT) DT[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)]

if (MODE == "select") {
  rv <- fread("output/40_zplane/reviewed_cells_z.csv")
  rv[, `:=`(fov = as.integer(tstrsplit(cell_id, "_")[[3]]), cellID = as.integer(tstrsplit(cell_id, "_")[[4]]))]
  fl <- fread("output/35_giant_cells/fov_list.csv")[, .(samp, fov, x0, y0)]
  pg <- rbindlist(lapply(split(unique(rv[, .(samp, fov)]), by = c("samp", "fov")), function(k) {
    p <- sprintf("output/35_giant_cells/polygons/%s_%d.csv", k$samp, k$fov)
    if (!file.exists(p)) return(NULL)
    d <- fread(p, header = FALSE, col.names = c("fov", "cellID", "x", "y"))[cellID %in% rv[samp == k$samp & fov == k$fov, cellID]]
    d[, samp := k$samp] }))
  pg <- merge(pg, fl, by = c("samp", "fov"))
  pg[, `:=`(X_px = x0 + (FOVPX - 1L) - x, Y_px = y0 + y)]
  pg <- merge(pg, rv[, .(samp, fov, cellID, cell_id)], by = c("samp", "fov", "cellID"))
  pg[, order := seq_len(.N), by = cell_id]
  ce <- fread("output/43_focus/cells.csv.gz")[cell_id %in% rv$cell_id]
  chk <- merge(pg[, .(cx = mean(X_px), cy = mean(Y_px), n_vertex = .N), by = cell_id], ce[, .(cell_id, X_px, Y_px)], by = "cell_id")
  chk[, off_um := sqrt((cx - X_px)^2 + (cy - Y_px)^2) * UM]
  cat(sprintf("polygons for %d of %d reviewed cells; vertex mean vs step-43 centroid: median %.2f um, 95th pct %.2f um\n",
              uniqueN(pg$cell_id), nrow(rv), median(chk$off_um), quantile(chk$off_um, .95)))
  if (median(chk$off_um) >= 2) stop("polygon transform disagrees with the step-43 centroids -- do not measure")
  fwrite(chk, file.path(OUT, "polygon_check.csv"))
  fwrite(pg[order(cell_id, order), .(cell_id, order, X_px = round(X_px, 1), Y_px = round(Y_px, 1))], file.path(OUT, "polygons_canvas.csv"))
  ## the measurement script centres its 40 um window on these
  fwrite(merge(ce[, .(cell_id, samp, X_px, Y_px)], rv[, .(cell_id, group = paste(kind, adequate, sep = "_"))], by = "cell_id")[
    cell_id %in% pg$cell_id], file.path(OUT, "cells.csv"))
  quit(save = "no")
}

stopifnot(MODE == "analyze")
nu <- fread(file.path(OUT, "nuclei_in_polygon.csv"))
cat(sprintf("measured: %d ok of %d; reasons: %s\n", nu[ok == TRUE, .N], nrow(nu),
            paste(nu[ok == FALSE, .N, by = reason][, sprintf("%s %d", reason, N)], collapse = ", ")))
rv <- fread("output/40_zplane/reviewed_cells_z.csv")
d0 <- merge(rv, nu[ok == TRUE], by = "cell_id")
d0[, has_nucleus := as.numeric(has_nucleus)]
fwrite(sg(d0), file.path(OUT, "reviewed_nuclear.csv"))
M <- c("nuc_area", "has_nucleus", "n_maxima", "n_holes", "nuc_ar", "dna_rel", "pale_area", "pale_frac", "pale_cv",
       "pale_n_holes", "bright_outside", "poly_area")
d <- d0[samp == "IB1" & adequate == "yes" & kind == "candidate"][, ld := log(depth0_rv)]
cat(sprintf("IB1 adequate candidates measured: %d\n", nrow(d)))
tr <- function(v, x) if (v %in% c("nuc_area", "pale_area", "poly_area")) log(x + 1) else x
base <- summary(lm(hrs_confidence ~ ld, d))$coefficients["ld", 1]
R1 <- rbindlist(lapply(M, function(v) {
  x <- tr(v, d[[v]]); ok <- !is.na(x); dd <- d[ok]; dd$x <- x[ok]
  if (nrow(dd) < 20 || sd(dd$x) == 0) return(data.table(measure = v, n = nrow(dd)))
  m <- summary(lm(hrs_confidence ~ ld, dd))$coefficients; m2 <- summary(lm(hrs_confidence ~ ld + x, dd))$coefficients
  data.table(measure = v, n = nrow(dd), rho_depth = cor(dd$ld, dd$x, method = "spearman"), rho_score = cor(dd$hrs_confidence, dd$x, method = "spearman"),
             depth_coef_same_n = m["ld", 1], depth_coef_with = m2["ld", 1], measure_coef = m2["x", 1], p = m2["x", 4])
}), fill = TRUE)
R1[, q := p.adjust(p, "BH")]
R1[, `:=`(drop_frac = 1 - depth_coef_with / depth_coef_same_n)]
R1[, carries := abs(rho_depth) >= 0.2 & q < 0.1 & drop_frac >= 1 / 3]
fwrite(sg(R1), file.path(OUT, "measures_vs_depth_score.csv"))
cat(sprintf("\n(1) depth coefficient alone: %.2f\n", base)); print(sg(R1))
sel <- R1[abs(rho_depth) >= 0.2, measure]
R2 <- if (length(sel)) {
  dd <- copy(d); for (v in sel) set(dd, j = v, value = tr(v, dd[[v]]))
  dd <- dd[complete.cases(dd[, c("ld", "hrs_confidence", sel), with = FALSE])]
  m0 <- summary(lm(hrs_confidence ~ ld, dd)); m1 <- summary(lm(reformulate(c("ld", sel), "hrs_confidence"), dd))
  data.table(measures = paste(sel, collapse = " + "), n = nrow(dd), depth_coef_alone = m0$coefficients["ld", 1],
             depth_coef_with = m1$coefficients["ld", 1], depth_p_with = m1$coefficients["ld", 4],
             r2_alone = m0$r.squared, r2_with = m1$r.squared)
} else data.table(measures = "none with |rho_depth| >= 0.2")
fwrite(sg(R2), file.path(OUT, "mediation.csv")); cat("\n(2) mediation:\n"); print(sg(R2))
## descriptive: candidates vs controls (IB1 adequate), and RB1
D <- d0[adequate == "yes", c(.N, lapply(.SD, function(x) as.numeric(median(x, na.rm = TRUE)))), by = .(samp, kind), .SDcols = M]
fwrite(sg(D), file.path(OUT, "medians_by_group.csv")); cat("\nmedians (adequate):\n"); print(sg(D))
writeLines(if (any(R1$carries, na.rm = TRUE)) paste("CARRIES:", paste(R1[carries == TRUE, measure], collapse = ", "))
           else "no pre-listed nuclear measure carries the depth-score link", file.path(OUT, "verdict.txt"))
cat(readLines(file.path(OUT, "verdict.txt")), "\n")
