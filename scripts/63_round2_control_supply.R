## Step 63: supply of LYMPHOID-compatible, depth-matched, local dim controls for review round 2.
##
##   cd "$P3_ROOT" && sbatch --mem=48G --time=1:00:00 \
##     --output=logs/63_%j.out --error=logs/63_%j.err \
##     $P3_CODE/scripts/sbatch/run_rscript.sh scripts/63_round2_control_supply.R [smoke]
##
## Round-2 design (decided 2026-12-18): IB1 only; the primary question is the depth slope of the reader's score
## in CONTROLS (common cause vs reader bias, pathology_review.md "Where the depth preference stands"); deep
## controls are restricted to lymphoid-compatible cells, because step 62 found the deep dim tail is mostly
## macrophages, FRC stroma and endothelium -- cells a pathologist rules out by lineage.
##
## The gate is LABEL-FREE (fact 10: no per-cell T call is reliable; InSituType "GC B" in IB1 is mostly the
## HRS-programme cluster, step 62 D07): a cell is excluded by its share of NON-lymphoid marker transcripts
## (myeloid, stromal/FRC, endothelial, plasma, pDC, HRS programme without the chemokines) in depth0. No cut is
## fixed here: a grid of cuts is scanned, and for each the script reports
##   A. retention by step-62 deep type (IB1 top 1%): a good cut drops D03 macrophage, D05 FRC, D06/D09 endo,
##      D07 HRS programme, D08 pDC, D11 plasma, and keeps D04 (T/histone);
##   B. the slide-wide gated pool by depth bin (the slope needs controls ACROSS depth, paired or not);
##   C. per candidate (round-1 IB1 candidates + every IB1 chemo >= 50 cell): gated dim cells with depth0 +-15%,
##      a NON-overlapping window (Chebyshev > 150 um) and no chemo >= 50 cell in their own window, within 300 /
##      500 / 1000 um, by candidate depth bin -- step 61's construction plus the gate.
## Pool: IB1, matched tier, defect-free, chemo < 10, depth0 > 0 (as step 61).
## Writes output/63_round2_controls/: gate_by_type.csv, pool_by_depth.csv, supply_summary.csv,
## supply_per_candidate.csv.gz, pool_gated.csv.gz (pool cells with panel counts, for the round-2 build), verdict.txt.
## No reader scores are used.
suppressPackageStartupMessages({ library(data.table); library(BPCells); library(Matrix) })
setDTthreads(1)
SMOKE <- "smoke" %in% commandArgs(TRUE)
OUT <- paste0("output/63_round2_controls", if (SMOKE) "_smoke" else "")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LOG <- character()
say <- function(...) { s <- sprintf(...); cat(s, "\n"); LOG <<- c(LOG, s) }
set.seed(63)
HALF <- 0.075                                     # mm; tile half-width (WIN_UM 150 in 02_render_tiles.py)
CUTS <- c(0.005, 0.01, 0.015, 0.02, 0.03, 0.05)    # non-lymphoid marker share of depth0
DBINS <- c(0, 1000, 1500, 2000, 2500, Inf)
DLAB <- c("< 1000", "1000-1499", "1500-1999", "2000-2499", ">= 2500")

PANELS <- list(
  ## lineage-SPECIFIC genes only: the first smoke run with broad genes (PSAP, CTSB, CLU, C3, HSPG2, COL4A1, XBP1,
  ## GZMB, IRF7, PTPRS, ACTA2, APOE, MMP9, FUCA1) left T/histone cells (D04) inseparable from endothelium
  myeloid = c("LYZ", "C1QA", "C1QB", "C1QC", "CD68", "CD163", "LILRB4", "CD14", "CSF1R", "MARCO", "SPP1"),
  stromal = c("COL1A1", "COL1A2", "COL3A1", "COL6A1", "COL6A2", "CCL19", "CCL21", "C7", "DCN", "LUM", "PDGFRB", "CR2"),
  endo    = c("VWF", "PECAM1", "PLVAP", "AQP1", "CLDN5", "LYVE1", "PROX1", "ACKR1", "CDH5", "EMCN", "RAMP3"),
  plasma  = c("JCHAIN", "IGKC", "IGHG1/2", "IGHA1", "IGLC1/2", "IGLL5", "MZB1"),
  pdc     = c("CLEC4C", "LILRA4", "PLD4"),
  hrs     = c("BATF3", "IL13", "TNFRSF8"),   # d-signature leads; with IL6/IL9/DHRS2 the smoke run excluded 27-42% of every deep type
  lymph   = c("PTPRC", "CD3D", "CD3E", "CD3G", "TRAC", "CD2", "CD5", "CD7", "MS4A1", "CD79A", "CD79B", "CD19", "PAX5",
              "CD22", "BANK1", "CD37", "CD52", "CORO1A"))   # reported, not gated on
NONLYMPH <- setdiff(names(PANELS), c("lymph", "hrs"))   # hrs is a separate exclusion (n_hrs <= HRS_MAX)
HRS_MAX <- 1
RCUTS <- c(0.1, 0.2, 0.3, 0.4, 0.5)   # second gate: lymphoid share of (lymphoid + non-lymphoid) panel counts

## ---- inputs ---------------------------------------------------------------------------------------------------
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "x_slide_mm", "y_slide_mm", "is_defect", "tier_matched",
                        "Area.um2", "nCount_RNA", "chemo_ct"))
reg <- reg[samp == "IB1" & !is.na(x_slide_mm) & !is.na(y_slide_mm)]
reg[, depth0 := nCount_RNA - chemo_ct]
setorder(reg, x_slide_mm)
bright <- reg[chemo_ct >= 50]
pool <- reg[tier_matched == TRUE & is_defect == FALSE & chemo_ct < 10 & depth0 > 0]
say("IB1 cells %d; dim pool %d; chemo >= 50 cells %d", nrow(reg), nrow(pool), nrow(bright))
bx <- bright$x_slide_mm; by <- bright$y_slide_mm
pool[, near_bright := vapply(seq_len(.N), function(i) {
  lo <- findInterval(x_slide_mm[i] - HALF, bx) + 1L; hi <- findInterval(x_slide_mm[i] + HALF, bx)
  hi >= lo && any(abs(by[lo:hi] - y_slide_mm[i]) <= HALF)
}, logical(1))]
say("pool cells with a chemo >= 50 cell in their window: %d (excluded)", sum(pool$near_bright))
pool <- pool[near_bright == FALSE][, near_bright := NULL]
if (SMOKE) pool <- pool[sample(.N, 50000)][order(x_slide_mm)]

## ---- panel counts from the step-01 BPCells matrix (gpfs1; same counts as the flat files) -----------------------
M <- open_matrix_dir("output/01_import_v1/seuratObject_IB1_BPCells_count_matrix")
genes <- unique(unlist(PANELS)); stopifnot(all(genes %in% rownames(M)))
miss <- setdiff(pool$cell_id, colnames(M))
if (length(miss)) say("pool cells not in the matrix: %d (dropped)", length(miss))
pool <- pool[cell_id %in% colnames(M)]
X <- as(M[genes, pool$cell_id], "dgCMatrix")
tot <- colSums(as(M[, pool$cell_id[seq_len(min(5000, nrow(pool)))]], "dgCMatrix"))
stopifnot(all(abs(tot - pool$nCount_RNA[seq_along(tot)]) < 0.5))   # same cells, same counts
rm(M); invisible(gc())
for (p in names(PANELS)) set(pool, j = paste0("n_", p), value = as.numeric(colSums(X[PANELS[[p]], , drop = FALSE])))
rm(X); invisible(gc())
pool[, nonlymph := rowSums(.SD), .SDcols = paste0("n_", NONLYMPH)]
pool[, share_nl := nonlymph / depth0]
pool[, share_lymph := n_lymph / depth0]
pool[, ratio_lymph := fifelse(n_lymph + nonlymph > 0, n_lymph / (n_lymph + nonlymph), NA_real_)]
say("pool cells excluded by the HRS-programme panel (n_hrs > %d): %d of %d", HRS_MAX, sum(pool$n_hrs > HRS_MAX), nrow(pool))
pool[, hrs_ok := n_hrs <= HRS_MAX]
pool[, depth_bin := cut(depth0, DBINS, DLAB, right = FALSE)]
say("non-lymphoid share in the pool: median %.4f, q75 %.4f, q90 %.4f; at depth0 >= 1500: median %.4f",
    median(pool$share_nl), quantile(pool$share_nl, .75), quantile(pool$share_nl, .9), median(pool[depth0 >= 1500]$share_nl))

## gates: name -> logical over pool rows. "nogate" = step 61's pool; every other gate also applies the HRS exclusion.
GATES <- c(list(nogate = rep(TRUE, nrow(pool)), hrs_only = pool$hrs_ok),
           setNames(lapply(CUTS, function(k) pool$hrs_ok & pool$share_nl <= k), sprintf("nl%03.0f", CUTS * 1000)),
           setNames(lapply(RCUTS, function(k) pool$hrs_ok & !is.na(pool$ratio_lymph) & pool$ratio_lymph >= k), sprintf("ratio%02.0f", RCUTS * 100)))
say("gates: nlNNN = non-lymphoid share <= NNN/1000; ratioNN = lymphoid share of panel counts >= NN%%; all but nogate also need n_hrs <= %d", HRS_MAX)

## ---- A. retention by step-62 deep type --------------------------------------------------------------------------
dt <- fread(cmd = "zcat output/62_deep_cells/deep_cells.csv.gz", select = c("cell_id", "type"))
ia <- match(dt$cell_id, pool$cell_id); dt <- dt[!is.na(ia)]; ia <- ia[!is.na(ia)]
say("A. deep (step-62 top 1%%) pool cells with a type: %d", nrow(dt))
gA <- rbindlist(lapply(names(GATES), function(g) dt[, .(gate = g, n = .N, kept = sum(GATES[[g]][ia[.I]])), by = type]))
gA[, kept_pct := 100 * kept / n]
med <- dt[, .(n = .N, share_nl = median(pool$share_nl[ia[.I]]), share_lymph = median(pool$share_lymph[ia[.I]]),
              ratio_lymph = median(pool$ratio_lymph[ia[.I]], na.rm = TRUE), hrs_gt = mean(!pool$hrs_ok[ia[.I]])), by = type]
setorder(med, type)
fwrite(gA, file.path(OUT, "gate_by_type.csv"))
for (r in seq_len(nrow(med))) with(med[r], say("  %s n %4d: median non-lymphoid share %.4f, lymphoid share %.4f, lymphoid ratio %.2f; n_hrs > %d in %.0f%%",
  type, n, share_nl, share_lymph, ratio_lymph, HRS_MAX, 100 * hrs_gt))
for (g in names(GATES)) say("  %-8s kept %% by type  %s", g,
  paste(gA[gate == g][order(type), sprintf("%s %.0f", sub("IB1_", "", type), kept_pct)], collapse = ", "))

## ---- B. slide-wide gated pool by depth ---------------------------------------------------------------------------
gB <- rbindlist(lapply(names(GATES), function(g) pool[GATES[[g]], .(gate = g, n = .N), by = depth_bin]))
gB <- dcast(gB, gate ~ depth_bin, value.var = "n", fill = 0)
gB <- gB[match(names(GATES), gate)]
fwrite(gB, file.path(OUT, "pool_by_depth.csv"))
say("B. gated dim pool, slide-wide, by depth bin (%s):", paste(names(gB)[-1], collapse = " | "))
for (r in seq_len(nrow(gB))) say("  %-8s %s", gB$gate[r], paste(unlist(gB[r, -1]), collapse = " | "))

## ---- C. per-candidate local supply ------------------------------------------------------------------------------
rv <- fread("output/38_pathology_review/review_cells.csv", select = c("cell_id", "samp", "kind", "repeat_of"))
r1 <- unique(rv[samp == "IB1" & kind == "candidate"]$cell_id)
cand <- rbind(reg[cell_id %in% r1, .(cell_id, x_slide_mm, y_slide_mm, depth0, set = "round1")],
              bright[!cell_id %in% r1, .(cell_id, x_slide_mm, y_slide_mm, depth0, set = "bright50")])
if (SMOKE) cand <- cand[sample(.N, 150)]
say("C. candidates: %d (%d round-1, %d other chemo >= 50)", nrow(cand), sum(cand$set == "round1"), sum(cand$set == "bright50"))
px <- pool$x_slide_mm
RADII <- c(0.3, 0.5, 1.0)
GM <- do.call(cbind, GATES)
sup <- rbindlist(lapply(seq_len(nrow(cand)), function(i) {
  c0 <- cand[i]
  lo <- findInterval(c0$x_slide_mm - 1.0, px) + 1L; hi <- findInterval(c0$x_slide_mm + 1.0, px)
  idx <- if (hi < lo) integer() else (lo:hi)[abs(pool$y_slide_mm[lo:hi] - c0$y_slide_mm) <= 1.0]
  dx <- abs(pool$x_slide_mm[idx] - c0$x_slide_mm); dy <- abs(pool$y_slide_mm[idx] - c0$y_slide_mm)
  ok <- pmax(dx, dy) > 2 * HALF & abs(log(pool$depth0[idx] / c0$depth0)) < log(1.15)
  eu <- sqrt(dx^2 + dy^2)
  res <- list(cell_id = c0$cell_id, set = c0$set, depth0 = c0$depth0)
  for (g in names(GATES)) for (r in RADII) res[[sprintf("n_%s_%d", g, r * 1000)]] <- sum(ok & eu <= r & GM[idx, g])
  res
}))
sup[, depth_bin := cut(depth0, DBINS, DLAB, right = FALSE)]
fwrite(sup, file.path(OUT, "supply_per_candidate.csv.gz"))
nc <- grep("^n_", names(sup), value = TRUE)
ss <- rbind(sup[, c(list(candidates = .N), lapply(.SD, function(v) mean(v >= 1))), by = .(set, depth_bin), .SDcols = nc],
            sup[, c(list(depth_bin = "all", candidates = .N), lapply(.SD, function(v) mean(v >= 1))), by = set, .SDcols = nc], fill = TRUE)
ss[, depth_bin := as.character(depth_bin)]
setorder(ss, set, depth_bin)
fwrite(ss, file.path(OUT, "supply_summary.csv"))
say("C. share of candidates with >= 1 local depth-matched control (300 / 500 / 1000 um):")
for (g in names(GATES)) {
  cols <- sprintf("n_%s_%d", g, RADII * 1000)
  for (st in c("bright50", "round1")) for (b in c(DLAB, "all")) { d <- ss[set == st & depth_bin == b]; if (!nrow(d)) next
    say("  %-8s %-8s depth %-9s n %4d: %s", g, st, b, d$candidates, paste(sprintf("%3.0f%%", 100 * unlist(d[, ..cols])), collapse = " / ")) }
}

fwrite(pool[, c("cell_id", "x_slide_mm", "y_slide_mm", "Area.um2", "depth0", "chemo_ct", paste0("n_", names(PANELS)),
                "share_nl", "share_lymph", "ratio_lymph", "hrs_ok"), with = FALSE], file.path(OUT, "pool_gated.csv.gz"))
if (SMOKE) say("SMOKE run: subsampled pool and candidates; numbers are not results.")
writeLines(LOG, file.path(OUT, "verdict.txt"))
