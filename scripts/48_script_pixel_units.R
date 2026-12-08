## ============================================================================
## Step 48 -- Seeded HRS resegmentation, TIER 2: regrow each cell at the PIXEL level and reassign
## individual transcripts (including the ~5% the vendor left unassigned), then ask whether the regrown
## cell FITS an HRS cell better than a same-area region grown without guidance.
##
## WHY. Tier 1 (step 45) could only join whole vendor polygons. A carved HRS cell's pieces can also be
## buried inside neighbours' polygons or left unassigned; and the reader's score follows nuclear RNA
## (step 47). Tier 2 draws the cell itself.
##
## UNITS (fixed before running). Step 45's >= 50 seeds (and reviewed IB1 candidates among them) and
## their paired dim controls; each centred on its MAIN Cellpose nucleus (step 46 unit_form: B unit for
## seeds, control polygon for controls). Window +-22 um.
## VARIANTS per unit (all counted the same way: every transcript whose pixel lies in the mask):
##   P   the vendor polygon (rasterised step-35 vertices)          B   tier-1 rule-B members (seeds)
##   M   PRIMARY. Watershed on the smoothed Membrane channel (sigma 0.5 um), markers = every Cellpose
##       nucleus in the window; the unit's nucleus may extend <= 10 um beyond itself (HRS-sized
##       cytoplasm), every other nucleus <= 4 um (a lymphocyte rim); beyond both caps = background.
##   MC  M restricted to where the CCL17+CCL22 molecule density (sigma 1.5 um) >= 25% of its maximum
##       inside M, plus 1.5 um around the nucleus (the molecule cloud's extent). Seeds only.
##   N   NULL: the unit's nucleus grown ISOTROPICALLY (distance order, other nuclei excluded) to M's area.
##   Ring = 0-3 um annulus outside each mask.
## TESTS (seeds; FOV cluster bootstrap; chemokines excluded from every test, as in step 45)
##   P1 fit     per-transcript d-likeness (39b profiles, lldist): M - N, PASS if CI > 0. MC - N beside it.
##   P2 purity  log(HRS-leaning / lineage) : M - N, PASS if CI > 0.
##   P3 ring    HRS-leaning per 1000 ring transcripts: M - N, PASS if CI < 0.
##   Context: the same M - N in dim controls (what membrane guidance does to any cell); M - P and M - B
##   in seeds (does tier 2 improve on the vendor cell and on tier 1); T-marker rate per variant (G1).
##   T1 reader (adequate IB1 candidates): score ~ log depth of P vs M vs MC; nuclear transcripts.
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/48_submit_pixel_units.sh [smoke]
## ============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE); MODE <- args[1]; SMOKE <- "smoke" %in% args
OUT <- if (SMOKE) "output/48_pixel_units_smoke" else "output/48_pixel_units"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
S35 <- "output/35_giant_cells"; S45 <- "output/45_hrs_units"; S46 <- "output/46_nuclear_form"
UM <- 0.120280945; HALF_UM <- 22; N_BOOT <- if (SMOKE) 50L else 1000L; N_NEGPROBES <- 20
HRS_G <- c("IL13", "BATF3", "TNFRSF8", "IRF4", "LTA")
LIN_G <- list(T = c("CD3D", "CD3E", "CD3G"), B = c("CD79A", "MS4A1", "CD19"), M = c("LYZ", "CD68", "CD14", "CD163"))
CHEMO <- c("CCL17", "CCL22")
set.seed(48)
sg <- function(DT) DT[, lapply(.SD, function(x) if (is.double(x)) signif(x, 4) else x)]
pboot <- function(x) { x <- x[is.finite(x)]; n <- length(x); min(1, 2 * min((1 + sum(x <= 0)) / (1 + n), (1 + sum(x >= 0)) / (1 + n))) }

## ============================================================ prep
if (MODE == "prep") {
  UF <- fread(file.path(S46, "unit_form.csv.gz"))[run == "b50" & rule %in% c("B", "control") & !is.na(nuc)]
  UM45 <- fread(file.path(S45, "unit_members.csv.gz"))[rule %in% c("B", "control")]
  mem <- UM45[, .(members = paste(cell_ID, collapse = ";")), by = unit]
  foc <- UM45[, .(focal = if (rule[1] == "B") as.integer(sub(".*:", "", seed[1])) else cell_ID[1]), by = unit]
  U <- merge(merge(UF[, .(unit, kind = fifelse(rule == "B", "seed", "control"), seed, fov, nuc, seed_id, seed_chemo, reviewed)], mem, by = "unit"), foc, by = "unit")
  if (SMOKE) { rv <- U[reviewed == TRUE, .N, by = fov][order(-N)][1:2, fov]; U <- U[fov %in% rv] }
  U[, task := as.integer(factor(fov)) - 1L]
  fwrite(U, file.path(OUT, "units.csv"))
  ## extraction boxes in FOV-local px around the focal polygon centroid
  pc <- rbindlist(lapply(sort(unique(U$fov)), function(f) {
    fread(file.path(S35, "polygons", sprintf("IB1_%d.csv", f)), header = FALSE, col.names = c("fov", "cell_ID", "x", "y"))[cell_ID %in% U[fov == f, focal], .(cx = mean(x), cy = mean(y)), by = .(fov, cell_ID)] }))
  bx <- merge(U[, .(fov, cell_ID = focal)], pc, by = c("fov", "cell_ID"))
  h <- (HALF_UM + 8) / UM          # margin: the nucleus centre can sit off the polygon centroid
  fwrite(unique(bx[, .(fov, x0 = floor(cx - h), x1 = ceiling(cx + h), y0 = floor(cy - h), y1 = ceiling(cy + h))]), file.path(OUT, "boxes.csv"), col.names = FALSE)
  cat(sprintf("units: %s in %d FOVs; %d boxes\n", paste(U[, .N, by = kind][, sprintf("%s %d", kind, N)], collapse = ", "), uniqueN(U$fov), nrow(bx)))
  quit(save = "no")
}

## ============================================================ analyze
stopifnot(MODE == "analyze")
suppressPackageStartupMessages({ library(InSituType); library(Matrix) })
U <- fread(file.path(OUT, "units.csv"))
CT <- rbindlist(lapply(list.files(OUT, "^counts_[0-9]+\\.csv\\.gz$", full.names = TRUE), fread))
ST <- rbindlist(lapply(list.files(OUT, "^stats_[0-9]+\\.csv$", full.names = TRUE), fread))
stopifnot(nrow(CT) > 0, nrow(ST) > 0)
ST[, key := paste(unit, variant, sep = "#")]; CT[, key := paste(unit, variant, sep = "#")]
cat(sprintf("units measured: %s\n", paste(ST[, .N, by = .(variant)][, sprintf("%s %d", variant, N)], collapse = ", ")))
ifit <- readRDS("output/39_source_clusters/insitutype/insitutype_fit.rds")
G <- setdiff(rownames(ifit$profiles), CHEMO)
keys <- ST$key
CTg <- CT[gene %in% G]
Y <- sparseMatrix(i = match(CTg$key, keys), j = match(CTg$gene, G), x = CTg$count, dims = c(length(keys), length(G)), dimnames = list(keys, G))
negU <- ST$n_neg / N_NEGPROBES
keep <- Matrix::rowSums(Y) > 0
bg <- estimateBackground(counts = Y[keep, ], neg = negU[keep])
LL <- as.matrix(lldist(x = ifit$profiles[G, ], mat = Y[keep, ], bg = bg, size = 10))
if (is.null(rownames(LL))) rownames(LL) <- keys[keep]
dl <- LL[, "d"] - apply(LL[, setdiff(colnames(LL), "d"), drop = FALSE], 1, max)
gsum <- function(genes) { x <- CT[gene %in% genes, .(v = sum(count)), by = key]; v <- x$v[match(keys, x$key)]; fifelse(is.na(v), 0, v) }
ST[, `:=`(nG = as.numeric(Matrix::rowSums(Y)), hrs = gsum(HRS_G), lin = gsum(unlist(LIN_G)), Tm = gsum(LIN_G$T), chemo = gsum(CHEMO))]
ST[keep, `:=`(dlike = dl, dlike_pt = dl / nG)]
ST[, `:=`(purity = log((hrs + 0.5) / (lin + 0.5)), ring_rate = 1000 * ring_hrs / pmax(ring_n, 1), t_rate = 1000 * Tm / pmax(nG, 1), depth0 = n_tx - chemo)]
ST <- merge(ST, U[, .(unit, kind, fov, nuc, seed_id, seed_chemo, reviewed)], by = "unit")
# seeds sharing a Cellpose nucleus have identical M/N/MC: one unit per nucleus (brightest seed) in the tests; all kept for T1
ST[, primary := seq_len(.N) == which.max(fifelse(is.na(seed_chemo), 0, seed_chemo)), by = .(kind, fov, nuc, variant)]
fwrite(sg(ST[, !"key"]), file.path(OUT, "unit_variants.csv.gz"))

desc <- ST[, .(n = .N, area_med = median(area_um2), depth_med = median(depth0), unassigned_med = median(n_unassigned / pmax(n_tx, 1)),
               other_cells_med = median(n_other / pmax(n_tx, 1)), dlike_pt = median(dlike_pt, na.rm = TRUE), purity = median(purity),
               ring_rate = median(ring_rate, na.rm = TRUE), t_rate = mean(t_rate)), by = .(kind, variant)][order(kind, variant)]
fwrite(sg(desc), file.path(OUT, "variants_summary.csv")); cat("\nvariants (medians; t_rate mean):\n"); print(sg(desc))

cat(sprintf("\nunits in tests (one per nucleus): %s\n", paste(ST[primary == TRUE & variant == "N", .N, by = kind][, sprintf("%s %d", kind, N)], collapse = ", ")))
W <- dcast(ST[primary == TRUE], unit + kind + fov ~ variant, value.var = c("dlike_pt", "purity", "ring_rate"))
fvb <- function(d, col) { d <- d[is.finite(get(col))]; fv <- unique(d$fov)
  bt <- replicate(N_BOOT, mean(d[data.table(fov = sample(fv, replace = TRUE)), on = "fov", allow.cartesian = TRUE, nomatch = 0][[col]]))
  data.table(n = nrow(d), est = mean(d[[col]]), lo = quantile(bt, .025), hi = quantile(bt, .975), p = pboot(bt)) }
cmp <- function(meas, a, b, kd) { d <- W[kind == kd]; d[, dd := get(paste0(meas, "_", a)) - get(paste0(meas, "_", b))]
  if (!all(paste0(meas, "_", c(a, b)) %in% names(W))) return(NULL)
  cbind(data.table(measure = meas, contrast = paste(a, "-", b), kind = kd), fvb(d, "dd")) }
TT <- rbindlist(c(
  lapply(c("dlike_pt", "purity", "ring_rate"), function(m) cmp(m, "M", "N", "seed")),
  lapply(c("dlike_pt", "purity", "ring_rate"), function(m) cmp(m, "MC", "N", "seed")),
  lapply(c("dlike_pt", "purity", "ring_rate"), function(m) cmp(m, "M", "N", "control")),
  lapply(c("dlike_pt", "purity", "ring_rate"), function(m) cmp(m, "M", "P", "seed")),
  lapply(c("dlike_pt", "purity", "ring_rate"), function(m) cmp(m, "M", "B", "seed")),
  lapply(c("dlike_pt", "purity", "ring_rate"), function(m) cmp(m, "M", "P", "control"))))
TT[, pass := fifelse(measure == "ring_rate", hi < 0, lo > 0)]
fwrite(sg(TT), file.path(OUT, "tests.csv")); cat("\nTESTS (primary: seed M - N):\n"); print(sg(TT))

## T1 reader
rv <- fread("output/40_zplane/reviewed_cells_z.csv")[samp == "IB1" & adequate == "yes" & kind == "candidate"]
R <- dcast(ST[kind == "seed" & seed_id %in% rv$cell_id], seed_id ~ variant, value.var = c("depth0", "n_nuc_tx", "area_um2", "dlike_pt"))
R <- merge(rv[, .(seed_id = cell_id, score = hrs_confidence, depth0_rv)], R, by = "seed_id")
T1 <- NULL
if (nrow(R) >= 15) {
  fm <- function(f, lab) { d <- R[complete.cases(R[, all.vars(f), with = FALSE])]; s <- summary(lm(f, d))
    data.table(model = lab, n = nrow(d), r2 = s$r.squared, terms = paste(sprintf("%s %.2f (p %.2g)", rownames(s$coefficients)[-1], s$coefficients[-1, 1], s$coefficients[-1, 4]), collapse = "; ")) }
  T1 <- rbindlist(list(fm(score ~ log(depth0_rv), "vendor depth"), fm(score ~ log(depth0_P), "P depth (pixel)"), fm(score ~ log(depth0_M), "M depth"),
                       fm(score ~ log(depth0_MC), "MC depth"), fm(score ~ log(depth0_P) + log(depth0_M), "P + M depth"),
                       fm(score ~ log(n_nuc_tx_M + 1), "nuclear transcripts"), fm(score ~ log(depth0_P) + dlike_pt_M, "P depth + M d-likeness")))
  fwrite(sg(T1), file.path(OUT, "t1_reader.csv")); cat(sprintf("\nT1 reader (n %d):\n", nrow(R))); print(T1)
}
fwrite(sg(R), file.path(OUT, "reviewed_variants.csv"))
g <- function(m, c) TT[measure == m & contrast == c & kind == "seed"]
writeLines(c(sprintf("P1 fit (M - N): %s %+.4f [%.4f, %.4f]", if (isTRUE(g("dlike_pt", "M - N")$pass)) "PASS" else "fail", g("dlike_pt", "M - N")$est, g("dlike_pt", "M - N")$lo, g("dlike_pt", "M - N")$hi),
             sprintf("P2 purity (M - N): %s %+.3f [%.3f, %.3f]", if (isTRUE(g("purity", "M - N")$pass)) "PASS" else "fail", g("purity", "M - N")$est, g("purity", "M - N")$lo, g("purity", "M - N")$hi),
             sprintf("P3 ring (M - N): %s %+.3f [%.3f, %.3f]", if (isTRUE(g("ring_rate", "M - N")$pass)) "PASS" else "fail", g("ring_rate", "M - N")$est, g("ring_rate", "M - N")$lo, g("ring_rate", "M - N")$hi)),
           file.path(OUT, "verdict.txt"))
cat("\n"); cat(readLines(file.path(OUT, "verdict.txt")), sep = "\n")
