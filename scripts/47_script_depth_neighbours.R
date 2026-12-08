## ============================================================================
## Step 47 -- Why does the reader follow DEPTH? (a) T-cell contamination and rosettes, (b) size vs
## density. Stage A: polygon contacts and counts (this script). Stage B: molecule positions
## (47_script_tx_boundary.R, on the netfiles tx file).
##
## CONTEXT. Adequate IB1 candidates: score ~ log depth0, coef 1.46 (step 38). Ruled out: acquisition,
## setting, every step-41 tile feature, nuclear form (44, 46), segmentation completeness (45). Two
## readings not yet tested:
##  (a) ROSETTE / CONTAMINATION. HRS cells are ringed by T cells, a VISIBLE cue. If rosetting T cells'
##      transcripts are assigned to the candidate's polygon (contact spill-over), one mechanism raises
##      both the score (the reader sees the rosette) and depth (the polygon gains T transcripts).
##      Steps 33-37 struggled to detect rosettes by image; this uses neighbour RNA instead.
##  (b) SIZE OR DENSITY. depth0 = area x density. Which half carries the score says whether "deep"
##      means big or transcriptionally busy.
##
## UNITS. Focal polygons: adequate reviewed IB1 cells (candidates; controls descriptive) and, for
## power, step 45's >= 50 sources and their paired dim controls (same FOV, polygon-area decile).
## Neighbours = step-35 touching polygons (contact >= 3 px). Counts from the step-01 BPCells matrix.
## A neighbour is T if its OWN CD3D+CD3E+CD3G >= 2 (sensitivity: step-16 lineage == "T", in-tier only).
##
## MEASURES (fixed before running)
##   t_rate       focal CD3 per 1000 depth0 (B and myeloid rates beside it)
##   n_nb, n_T    touching neighbours, of which T
##   t_contact    share of the focal polygon's contact going to T neighbours (the rosette measure)
##   enclosure    total contact / polygon perimeter (how surrounded the cell is; relative units)
##   ring_t_rate  CD3 per 1000 depth0 pooled over the neighbours
##   depth_tfree  depth0 minus the focal CD3 count x (depth per CD3 count in T-lineage cells), floor 10%
## TESTS
##   H1 contamination tracks depth: does the per-transcript CD3 RATE rise with depth? Quasi-Poisson
##      CD3 count ~ log depth0 + offset(log depth0) (+ log area for sources): the log-depth coefficient
##      is the rate's elasticity; cell bootstrap (candidates) / FOV bootstrap (sources). CONFIRMED if
##      the CI is above 0 in BOTH. DESIGN CHANGE AFTER THE FIRST RUN (disclosed): H1 was first a
##      Spearman of log depth vs t_rate, which returned rho 0.34 [0.16, 0.51] "CONFIRMED" -- but 60% of
##      candidates have ZERO CD3 counts, and a deeper cell is likelier to show any count at a constant
##      rate, so that Spearman rises with depth by construction. It is kept in the output, marked
##      superseded. And: depth's score coefficient on depth_tfree (reported; subtracting a noisy
##      324-per-count estimate adds measurement error, so a lower coefficient there is partly attenuation).
##   H2 rosette: each measure -- Spearman with log depth and score; score ~ log depth + measure, BH over
##      the 6; CARRIES the link by step 44's rule (|rho depth| >= 0.2, q < 0.1, depth coef falls >= 1/3).
##      Context: candidates vs reviewed controls, sources vs paired dim controls (FOV bootstrap).
##   H3 size vs density: score ~ log area + log density (vendor area); each coefficient with a cell
##      bootstrap CI. Variance split of log depth0 into area and density in candidates and sources.
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   sbatch --mem=32G scripts/sbatch/run_rscript.sh scripts/47_script_depth_neighbours.R
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(BPCells); library(Matrix) })
OUT <- "output/47_depth_neighbours"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
S35 <- "output/35_giant_cells"; S45 <- "output/45_hrs_units"
UM <- 0.120280945; MIN_CONTACT <- 3L; N_BOOT <- 2000L; T_MIN <- 2
TG <- c("CD3D", "CD3E", "CD3G"); BG <- c("CD79A", "MS4A1", "CD19"); MG <- c("LYZ", "CD68", "CD14", "CD163"); CHEMO <- c("CCL17", "CCL22")
set.seed(47)
sg <- function(DT) DT[, lapply(.SD, function(x) if (is.double(x)) signif(x, 4) else x)]
pboot <- function(x) { x <- x[is.finite(x)]; n <- length(x); min(1, 2 * min((1 + sum(x <= 0)) / (1 + n), (1 + sum(x >= 0)) / (1 + n))) }
ci <- function(bt) c(lo = unname(quantile(bt, .025, na.rm = TRUE)), hi = unname(quantile(bt, .975, na.rm = TRUE)), p = pboot(bt))

## ---- focal cells
rv <- fread("output/40_zplane/reviewed_cells_z.csv")[samp == "IB1" & adequate == "yes"]
seeds <- fread(file.path(S45, "seeds.csv")); ctl <- fread(file.path(S45, "controls.csv"))
node_id <- function(n) { p <- tstrsplit(n, ":"); paste0("c_2_", p[[1]], "_", p[[2]]) }
F <- unique(rbind(rv[, .(cell_id, set = ifelse(kind == "candidate", "candidate", "rv_control"))],
                  seeds[seed_chemo >= 50, .(cell_id = seed_id, set = "source")],
                  ctl[, .(cell_id = node_id(ctl), set = "dim_control")]))
F[, `:=`(fov = as.integer(tstrsplit(cell_id, "_")[[3]]), cell_ID = as.integer(tstrsplit(cell_id, "_")[[4]]))]
fl <- fread(file.path(S35, "fov_list.csv"))[samp == "IB1"]
F <- F[fov %in% fl$fov]
cat(sprintf("focal cells in step-35 FOVs: %s\n", paste(F[, .N, by = set][, sprintf("%s %d", set, N)], collapse = ", ")))

## ---- neighbours and perimeters
fovs <- sort(unique(F$fov))
ED <- rbindlist(lapply(fovs, function(f) { p <- file.path(S35, "adj", sprintf("IB1_%d_edges.csv", f)); if (file.exists(p)) fread(p) }))[contact_px >= MIN_CONTACT]
ED <- rbind(ED[, .(fov, a, b, contact_px)], ED[, .(fov, a = b, b = a, contact_px)])
NB <- merge(unique(F[, .(fov, a = cell_ID)]), ED, by = c("fov", "a"))
perim <- rbindlist(lapply(fovs, function(f) {
  d <- fread(file.path(S35, "polygons", sprintf("IB1_%d.csv", f)), header = FALSE, col.names = c("fov", "cell_ID", "x", "y"))[cell_ID %in% F[fov == f, cell_ID]]
  d[, .(perim_px = sum(sqrt((x - shift(x, -1, fill = x[1]))^2 + (y - shift(y, -1, fill = y[1]))^2)), area_px = abs(sum(x * shift(y, -1, fill = y[1]) - shift(x, -1, fill = x[1]) * y)) / 2), by = .(fov, cell_ID)] }))
F <- merge(F, perim, by = c("fov", "cell_ID"), all.x = TRUE)

## ---- counts
M <- open_matrix_dir("output/01_import_v1/seuratObject_IB1_BPCells_count_matrix")
ids <- unique(c(F$cell_id, NB[, paste0("c_2_", fov, "_", b)]))
ids <- intersect(ids, colnames(M))
X <- as(M[unique(c(TG, BG, MG, CHEMO)), ids], "dgCMatrix")
tot <- colSums(M[, ids])
C <- data.table(cell_id = ids, n = as.numeric(tot), chemo = as.numeric(colSums(X[CHEMO, , drop = FALSE])),
                cd3 = as.numeric(colSums(X[TG, , drop = FALSE])), bm = as.numeric(colSums(X[BG, , drop = FALSE])), mm = as.numeric(colSums(X[MG, , drop = FALSE])))
C[, depth0 := n - chemo]; rm(M, X)
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz", select = c("cell_id", "samp", "lineage", "Area.um2"))[samp == "IB1"]
C <- merge(C, reg[, .(cell_id, lineage, Area.um2)], by = "cell_id", all.x = TRUE)
## depth per CD3 count in T-lineage cells (for depth_tfree)
k_t <- C[lineage == "T" & cd3 > 0, sum(depth0) / sum(cd3)]
cat(sprintf("T-lineage neighbours: depth0 per CD3 count %.1f (n %d)\n", k_t, C[lineage == "T" & cd3 > 0, .N]))

NB[, nb_id := paste0("c_2_", fov, "_", b)]
NB <- merge(NB, C[, .(nb_id = cell_id, nb_depth = depth0, nb_cd3 = cd3, nb_lin = lineage)], by = "nb_id")
NB[, `:=`(isT = nb_cd3 >= T_MIN, isT_lin = !is.na(nb_lin) & nb_lin == "T")]
NS <- NB[, .(n_nb = .N, n_T = sum(isT), contact = sum(contact_px), t_contact = sum(contact_px[isT]) / sum(contact_px),
             t_contact_lin = sum(contact_px[isT_lin]) / sum(contact_px), ring_t_rate = 1000 * sum(nb_cd3) / sum(nb_depth)), by = .(fov, cell_ID = a)]
F <- merge(F, NS, by = c("fov", "cell_ID"), all.x = TRUE)
F <- merge(F, C[, .(cell_id, depth0, cd3, bm, mm, Area.um2)], by = "cell_id")
F[is.na(n_nb), `:=`(n_nb = 0L, n_T = 0L, contact = 0)]
F[, `:=`(t_rate = 1000 * cd3 / depth0, b_rate = 1000 * bm / depth0, m_rate = 1000 * mm / depth0, enclosure = contact / perim_px,
         area = fifelse(is.na(Area.um2), area_px * UM^2, Area.um2))]
F[, `:=`(density = depth0 / area, depth_tfree = pmax(depth0 - cd3 * k_t, 0.1 * depth0))]
F <- merge(F, rv[, .(cell_id, score = hrs_confidence, depth0_rv)], by = "cell_id", all.x = TRUE)
fwrite(sg(F), file.path(OUT, "focal_cells.csv.gz"))
MEAS <- c("t_rate", "n_nb", "n_T", "t_contact", "enclosure", "ring_t_rate")
grp <- F[, c(list(n = .N, depth_med = as.numeric(median(depth0))), lapply(.SD, function(x) as.numeric(median(x, na.rm = TRUE))),
             list(t_rate_mean = mean(t_rate), share_tfree_lost = median(1 - depth_tfree / depth0))), by = set, .SDcols = c(MEAS, "t_contact_lin", "b_rate", "m_rate", "area", "density")]
fwrite(sg(grp), file.path(OUT, "groups.csv")); cat("\nmedians by set:\n"); print(sg(grp))

## ---- H1 contamination tracks depth
A <- F[set == "candidate" & !is.na(score)][, `:=`(lpd = log(depth0_rv), la = log(area), ld = log(density))]
S <- F[set == "source"][, `:=`(lpd = log(depth0), la = log(area))]
rho_c <- cor(A$lpd, A$t_rate, method = "spearman")
bt_c <- replicate(N_BOOT, { i <- sample(nrow(A), replace = TRUE); cor(A$lpd[i], A$t_rate[i], method = "spearman") })
el <- function(d, area = FALSE) { d <- d[depth0 > 0]
  f <- if (area) cd3 ~ log(depth0) + log(area) + offset(log(depth0)) else cd3 ~ log(depth0) + offset(log(depth0))
  coef(glm(f, family = quasipoisson, data = d))[["log(depth0)"]] }
el_c <- el(A); bt_ec <- replicate(N_BOOT, el(A[sample(nrow(A), replace = TRUE)]))
el_s <- el(S, TRUE); fv <- unique(S$fov)
bt_es <- replicate(N_BOOT, el(S[data.table(fov = sample(fv, replace = TRUE)), on = "fov", allow.cartesian = TRUE, nomatch = 0], TRUE))
H1 <- rbind(data.table(set = "candidates", n = nrow(A), stat = "CD3 rate elasticity vs depth0 (quasi-Poisson)", est = el_c, t(ci(bt_ec))),
            data.table(set = ">= 50 sources", n = nrow(S), stat = "CD3 rate elasticity vs depth0 | log area", est = el_s, t(ci(bt_es))),
            data.table(set = "candidates", n = nrow(A), stat = "SUPERSEDED: Spearman(log depth, T rate), zero-inflated", est = rho_c, t(ci(bt_c))))
H1_OK <- all(H1$lo[1:2] > 0)
fm <- function(f, d = A) summary(lm(f, d))$coefficients
m0 <- fm(score ~ lpd); m1 <- fm(score ~ log(depth_tfree)); m2 <- fm(score ~ lpd + t_rate)
H1b <- data.table(model = c("score ~ log depth0", "score ~ log depth0 minus T-attributable", "score ~ log depth0 + T rate"),
                  depth_coef = c(m0["lpd", 1], m1[2, 1], m2["lpd", 1]), depth_p = c(m0["lpd", 4], m1[2, 4], m2["lpd", 4]),
                  extra = c("", "", sprintf("T rate %.3f (p %.2g)", m2["t_rate", 1], m2["t_rate", 4])),
                  r2 = c(summary(lm(score ~ lpd, A))$r.squared, summary(lm(score ~ log(depth_tfree), A))$r.squared, summary(lm(score ~ lpd + t_rate, A))$r.squared))
fwrite(sg(H1), file.path(OUT, "H1_contamination.csv")); fwrite(sg(H1b), file.path(OUT, "H1b_tfree.csv"))
cat("\nH1 T transcripts vs depth:\n"); print(sg(H1)); print(sg(H1b))
cat(sprintf("candidates: T-attributable share of depth0, median %.1f%%, 90th pct %.1f%%\n", 100 * A[, median(1 - depth_tfree / depth0)], 100 * A[, quantile(1 - depth_tfree / depth0, .9)]))

## ---- H2 rosette
d0 <- coef(lm(score ~ lpd, A))[["lpd"]]
H2 <- rbindlist(lapply(MEAS, function(v) { d <- A[is.finite(get(v))]
  f <- summary(lm(as.formula(paste("score ~ lpd +", v)), d))$coefficients
  data.table(measure = v, n = nrow(d), rho_depth = cor(d$lpd, d[[v]], method = "spearman"), rho_score = cor(d$score, d[[v]], method = "spearman"),
             coef = f[v, 1], p_given_depth = f[v, 4], p_alone = summary(lm(as.formula(paste("score ~", v)), d))$coefficients[2, 4], depth_with = f["lpd", 1]) }))
H2[, `:=`(q = p.adjust(p_given_depth, "BH"), drop_frac = 1 - depth_with / d0)][, carries := abs(rho_depth) >= 0.2 & q < 0.1 & drop_frac >= 1 / 3]
fwrite(sg(H2), file.path(OUT, "H2_rosette_reader.csv")); cat("\nH2 rosette measures (adequate IB1 candidates):\n"); print(sg(H2))
## context: candidates vs reviewed controls; sources vs paired dim controls
cc <- rbindlist(lapply(c(MEAS, "t_contact_lin"), function(v) {
  a <- F[set == "candidate", get(v)]; b <- F[set == "rv_control", get(v)]
  data.table(measure = v, cand_med = median(a, na.rm = TRUE), rvctl_med = median(b, na.rm = TRUE), p_wilcox = wilcox.test(a, b)$p.value) }))
pp <- merge(ctl[, .(seed_id = node_id(seed), ctl_id = node_id(ctl))], F[set == "source", c("cell_id", "fov", MEAS, "t_contact_lin"), with = FALSE], by.x = "seed_id", by.y = "cell_id")
pp <- merge(pp, F[set == "dim_control", c("cell_id", MEAS, "t_contact_lin"), with = FALSE], by.x = "ctl_id", by.y = "cell_id", suffixes = c("", "_c"))
fvp <- unique(pp$fov)
sc <- rbindlist(lapply(c(MEAS, "t_contact_lin"), function(v) { pp[, dl := get(v) - get(paste0(v, "_c"))]; d <- pp[is.finite(dl)]
  bt <- replicate(N_BOOT, mean(d[data.table(fov = sample(fvp, replace = TRUE)), on = "fov", allow.cartesian = TRUE, nomatch = 0]$dl))
  data.table(measure = v, n_pairs = nrow(d), source_mean = mean(d[[v]]), ctl_mean = mean(d[[paste0(v, "_c")]]), diff = mean(d$dl), t(ci(bt))) }))
fwrite(sg(cc), file.path(OUT, "H2_candidates_vs_controls.csv")); fwrite(sg(sc), file.path(OUT, "H2_sources_vs_dim_controls.csv"))
cat("\ncandidates vs reviewed IB1 controls:\n"); print(sg(cc)); cat("\nsources minus paired dim controls (FOV bootstrap):\n"); print(sg(sc))

## ---- H3 size vs density
f3 <- summary(lm(score ~ la + ld, A))
bt3 <- replicate(N_BOOT, { i <- sample(nrow(A), replace = TRUE); coef(lm(score ~ la + ld, A[i]))[c("la", "ld")] })
H3 <- data.table(term = c("log area", "log density"), coef = f3$coefficients[c("la", "ld"), 1], p = f3$coefficients[c("la", "ld"), 4],
                 lo = apply(bt3, 1, quantile, .025), hi = apply(bt3, 1, quantile, .975), r2 = f3$r.squared,
                 rho_score = c(cor(A$score, A$la, method = "spearman"), cor(A$score, A$ld, method = "spearman")))
vs <- function(d) { d <- d[is.finite(log(density)) & area > 0]; la <- log(d$area); ld <- log(d$density)
  c(var_area = var(la), var_density = var(ld), cov2 = 2 * cov(la, ld), rho_area_density = cor(la, ld)) / c(var(la + ld), var(la + ld), var(la + ld), 1) }
VS <- rbind(data.table(set = "candidates", t(vs(A))), data.table(set = ">= 50 sources", t(vs(S))), data.table(set = "dim controls", t(vs(F[set == "dim_control"]))))
fwrite(sg(H3), file.path(OUT, "H3_size_density.csv")); fwrite(sg(VS), file.path(OUT, "H3_variance_split.csv"))
cat(sprintf("\nH3 score ~ log area + log density (n %d; depth alone coef %.2f, R2 %.3f):\n", nrow(A), d0, summary(lm(score ~ lpd, A))$r.squared)); print(sg(H3))
cat("share of var(log depth0) from area, density, 2cov:\n"); print(sg(VS))

writeLines(c(sprintf("H1 CD3 rate rises with depth: %s (elasticity candidates %+.2f [%.2f, %.2f]; sources | area %+.2f [%.2f, %.2f])",
                     if (H1_OK) "CONFIRMED" else "NOT confirmed", H1$est[1], H1$lo[1], H1$hi[1], H1$est[2], H1$lo[2], H1$hi[2]),
             sprintf("H1b depth coef: %.2f raw -> %.2f on T-free depth -> %.2f with T rate", H1b$depth_coef[1], H1b$depth_coef[2], H1b$depth_coef[3]),
             sprintf("H2 rosette measure carries the link: %s", if (any(H2$carries)) paste(H2[carries == TRUE, measure], collapse = ", ") else "none"),
             sprintf("H2 predicts score given depth (q < 0.1): %s", if (any(H2$q < 0.1)) paste(H2[q < 0.1, sprintf("%s %+.3g", measure, coef)], collapse = ", ") else "none"),
             sprintf("H3 log area %.2f [%.2f, %.2f]; log density %.2f [%.2f, %.2f]", H3$coef[1], H3$lo[1], H3$hi[1], H3$coef[2], H3$lo[2], H3$hi[2])),
           file.path(OUT, "verdict.txt"))
cat("\n"); cat(readLines(file.path(OUT, "verdict.txt")), sep = "\n")
