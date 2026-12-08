## ============================================================================
## Step 45 -- Seeded HRS resegmentation, tier 1: merge vendor polygons into whole source cells,
## and test whether the merged unit FITS an HRS cell better than an arbitrary merge of the same size.
##
## WHY. Steps 35-36: chemokine-bright polygons are contiguous far beyond chance, and ~75% of touching
## bright pairs are ONE molecule cloud across the polygon boundary -- one source carved into polygons.
## Step 44 + its contact sheet: the reader's score follows a polygon that holds one large nucleus.
## TIER 1 merges whole vendor polygons and sums their existing counts; nothing is reassigned below the
## polygon (the per-molecule file is on netfiles; pixel-level regrowth is tier 2, undecided).
##
## UNITS (fixed before running)
##   graph      IB1 polygons in step 35's seed FOVs; touching = contact >= 3 px. One-cloud edges = pairs
##              step 36 classified one cloud (thr 10, partition comp; dip cut 0.74, ~10% error each way;
##              both members need >= 10 CCL17+CCL22 molecules to be classified).
##   seeds      defect-free matched-tier polygons with chemo >= 50, plus every reviewed IB1 candidate.
##   poly       the seed polygon alone.
##   B          PRIMARY, "one cell": from the seed, follow one-cloud edges into polygons WITHOUT their own
##              dense nucleus (step 35: >= 8 um^2 above the FOV Otsu). If the unit has no nucleated member
##              it adopts the one-cloud neighbour WITH a nucleus that has the most contact, then continues
##              through nucleus-free polygons. At most one nucleated member is added.
##   A          sensitivity, "the cloud": the whole one-cloud component.
##   rand       NULL: for every seed whose B unit has m > 1 members, N_RAND random CONNECTED growths of the
##              seed to m members over the full touching graph (any polygon, any brightness).
##   control    per >= 50 seed, a defect-free matched-tier dim polygon (chemo < 10) from the same FOV and
##              polygon-area decile; ctlrand = the same random growth from it, to the paired seed's m.
## NO RB1 ARM: the one-cloud classifier needs molecule positions, which exist off netfiles only for IB1
##   (step 29's extract); step 36 never classified RB1. The dim-seed random growth replaces it as the
##   control for "does merging alone make a cell look HRS-like".
## NUCLEI come from CELLPOSE (45_nuclei_cellpose.py, run first on every step-35 IB1 FOV). A polygon OWNS
##   a nucleus if >= 8 um^2 and >= half of that nucleus lies inside it. Rule B's "without their own nucleus"
##   uses this. DESIGN CHANGE after the smoke QA sheet, before the full run: B first used step 35's
##   dense-DNA threshold, which misses pale nuclei, and visibly merged neighbours holding a whole nucleus.
## CIRCULARITY: seeds and edges use CCL17/CCL22 only; every test below excludes them.
##
## TESTS (fixed before running; >= 50 seeds whose B unit merged, i.e. m > 1; FOV cluster bootstrap)
##   F1 fit     per-transcript d-likeness = (lldist d - best other 39b profile) / counts, background from
##              the negative probes (nCount_negprobes / 20 per polygon, summed over members; one
##              estimateBackground call over every unit so the scaling is shared). Delta = unit - seed
##              polygon. PASS: real B Delta exceeds the mean of its own random merges (CI above 0). The
##              dim-seed growths report the generic effect of merging.
##   F2 purity  log(HRS-leaning rate / lineage rate) in the unit, HRS-leaning = IL13 BATF3 TNFRSF8 IRF4
##              LTA, lineage = T + B + myeloid markers. PASS: B above its random merges.
##   F3 ring    HRS-leaning genes per 1000 depth0 in the RING (touching polygons outside the unit). If the
##              merge pulled the right pieces in, the ring around B holds LESS than the ring around a
##              random merge of the same size (which moves the ring outward just as far). PASS: CI below 0.
##              Pre-merge ring (around the seed alone) and dim-seed rings reported beside it.
##   F4 nucleus capture of the main nucleus, poly vs B vs controls, descriptive. Nuclei from CELLPOSE
##              (45_unit_nuclei_cellpose.py): a threshold cannot separate packed nuclei here (smoke run).
##              Gate: dim controls must hold their own nucleus (median capture >= 0.5), else not read.
##   G1 contamination: added members' T markers per 1000 depth0 vs the unit's touching non-merged
##              neighbours (upper 95% < 1). B and myeloid beside it.
##   T1 reader (adequate IB1 candidates): score ~ log polygon depth, then + unit depth / capture /
##              d-likeness; a measure ABSORBS depth if depth's coefficient falls >= 1/3.
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/45_submit_hrs_units.sh [smoke]
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(igraph) })
args <- commandArgs(trailingOnly = TRUE); MODE <- args[1]; SMOKE <- "smoke" %in% args
## DIM: the same units and tests on DIMMER sources, seeds with 20 <= chemo < 50 (added after the >= 50 run).
##   Reuses the >= 50 run's Cellpose nuclei (same 294 FOVs); no reviewed candidates, so no T1.
DIM <- "dim" %in% args
OUT <- paste0("output/45_hrs_units", if (DIM) "_dim" else "", if (SMOKE) "_smoke" else "")
NUC_DIR <- if (DIM) "output/45_hrs_units" else OUT
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
S35 <- "output/35_giant_cells"; UM2 <- 0.120280945^2; NUC_MIN <- 8; MIN_CONTACT <- 3L; SEED_MIN <- 50
SEED_LO <- if (DIM) 20 else SEED_MIN; SEED_HI <- if (DIM) SEED_MIN else Inf
in_band <- function(x) x >= SEED_LO & x < SEED_HI
BAND <- if (DIM) sprintf("%g-%g", SEED_LO, SEED_HI - 1) else sprintf(">= %g", SEED_LO)
N_RAND <- if (SMOKE) 5L else 20L; N_BOOT <- if (SMOKE) 50L else 1000L; N_NEGPROBES <- 20
HRS_G <- c("IL13", "BATF3", "TNFRSF8", "IRF4", "LTA")
LIN_G <- list(T = c("CD3D", "CD3E", "CD3G"), B = c("CD79A", "MS4A1", "CD19"), M = c("LYZ", "CD68", "CD14", "CD163"))
CHEMO <- c("CCL17", "CCL22")
set.seed(45)
sg <- function(DT) DT[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 4) else x)]
pboot <- function(x) { x <- x[is.finite(x)]; n <- length(x); min(1, 2 * min((1 + sum(x <= 0)) / (1 + n), (1 + sum(x >= 0)) / (1 + n))) }

## ============================================================ fovs (before Cellpose)
if (MODE == "fovs") {
  fl <- fread(file.path(S35, "fov_list.csv"))[samp == "IB1"]
  rv <- fread("output/40_zplane/reviewed_cells_z.csv")[samp == "IB1" & kind == "candidate"]
  if (SMOKE) fl <- fl[fov %in% rv[, .N, by = .(fov = as.integer(tstrsplit(cell_id, "_")[[3]]))][order(-N)][1:3, fov]]
  fwrite(fl[, .(samp, fov, x0, y0)][, task := .I - 1L], file.path(OUT, "fov_list.csv"))
  cat(sprintf("%d FOVs for Cellpose\n", nrow(fl))); quit(save = "no")
}

## ============================================================ build
if (MODE == "build") {
  fl <- fread(file.path(NUC_DIR, "fov_list.csv"))
  if (DIM && SMOKE) fl <- fl[1:3]
  rv <- fread("output/40_zplane/reviewed_cells_z.csv")[samp == "IB1" & kind == "candidate"]
  if (DIM) rv <- rv[0]
  OV <- rbindlist(lapply(list.files(NUC_DIR, "^overlap_[0-9]+\\.csv$", full.names = TRUE), fread))
  NUC <- rbindlist(lapply(list.files(NUC_DIR, "^nuclei_[0-9]+\\.csv$", full.names = TRUE), fread))
  stopifnot(nrow(OV) > 0, nrow(NUC) > 0)
  OV <- merge(OV, NUC[, .(fov, nuc, size = px)], by = c("fov", "nuc"))
  own <- OV[size * UM2 >= NUC_MIN & px / size >= 0.5, .(n_own = .N), by = .(fov, cell_ID)]
  fl <- fl[fov %in% NUC$fov]
  d <- fread(file.path(S35, "cells_IB1.csv.gz"), select = c("cell_id", "fov", "cell_ID", "chemo", "depth0", "is_defect", "in_tier"))[fov %in% fl$fov]
  pc <- rbindlist(lapply(fl$fov, function(f) { p <- file.path(S35, "adj", sprintf("IB1_%d_cells.csv", f)); if (file.exists(p)) fread(p) }))
  ed <- rbindlist(lapply(fl$fov, function(f) { p <- file.path(S35, "adj", sprintf("IB1_%d_edges.csv", f)); if (file.exists(p)) fread(p) }))[contact_px >= MIN_CONTACT]
  d <- merge(d, pc[, .(fov, cell_ID, poly_px, dense_px)], by = c("fov", "cell_ID"))
  d <- merge(d, own, by = c("fov", "cell_ID"), all.x = TRUE)
  d[is.na(n_own), n_own := 0L]
  d[, `:=`(node = paste(fov, cell_ID, sep = ":"), poly_um2 = poly_px * UM2, has_nuc = n_own > 0,
           has_nuc35 = !is.na(dense_px) & dense_px * UM2 >= NUC_MIN)]
  cat(sprintf("polygons owning a Cellpose nucleus: %.1f%% (step-35 dense threshold said %.1f%%; agree on %.1f%%)\n",
              100 * d[, mean(has_nuc)], 100 * d[, mean(has_nuc35)], 100 * d[, mean(has_nuc == has_nuc35)]))
  ed <- ed[, .(from = paste(fov, a, sep = ":"), to = paste(fov, b, sep = ":"), contact_px)][from %in% d$node & to %in% d$node]
  pcl <- fread("output/36_molecule_dip/pair_class.csv")[thr == 10 & partition == "comp" & fov %in% fl$fov]
  one <- pcl[class == "one_cloud", .(from = paste(fov, a, sep = ":"), to = paste(fov, b, sep = ":"), contact_px)]
  cat(sprintf("IB1: %d polygons in %d FOVs; %d touching pairs; step-36 pairs %d, one-cloud %d (%.0f%%)\n",
              nrow(d), uniqueN(d$fov), nrow(ed), nrow(pcl), nrow(one), 100 * nrow(one) / max(nrow(pcl), 1)))
  g1 <- graph_from_data_frame(one, directed = FALSE, vertices = d[, .(node)])
  ga <- graph_from_data_frame(ed[, .(from, to)], directed = FALSE, vertices = d[, .(node)])
  hn <- setNames(d$has_nuc, d$node); compA <- components(g1)$membership
  nbrs1 <- function(v) names(unlist(lapply(v, function(x) neighbors(g1, x))))
  walk <- function(unit, frontier) {
    while (length(frontier)) { nb <- setdiff(unique(nbrs1(frontier)), unit); nb <- nb[!hn[nb]]; unit <- c(unit, nb); frontier <- nb }
    unit }
  grow_B <- function(seed) {
    unit <- walk(seed, seed); adopted <- FALSE
    if (!any(hn[unit])) {
      inc <- one[(from %in% unit & !to %in% unit) | (to %in% unit & !from %in% unit)][, other := fifelse(from %in% unit, to, from)]
      inc <- inc[hn[other] == TRUE, .(contact = sum(contact_px)), by = other][order(-contact)]
      if (nrow(inc)) { unit <- walk(c(unit, inc$other[1]), inc$other[1]); adopted <- TRUE }
    }
    list(members = unit, adopted = adopted) }
  grow_rand <- function(seed, m) {
    unit <- seed
    while (length(unit) < m) {
      fr <- setdiff(unique(names(unlist(lapply(unit, function(x) neighbors(ga, x))))), unit)
      if (!length(fr)) break
      unit <- c(unit, fr[sample.int(length(fr), 1)]) }
    unit }
  seeds <- d[(in_tier & is_defect == FALSE & in_band(chemo)) | cell_id %in% rv$cell_id,
             .(seed = node, seed_id = cell_id, fov, seed_chemo = chemo, reviewed = cell_id %in% rv$cell_id)]
  cat(sprintf("seeds: %d (%s: %d; reviewed candidates here: %d of %d)\n", nrow(seeds), BAND,
              seeds[in_band(seed_chemo), .N], seeds[reviewed == TRUE, .N], nrow(rv)))
  t0 <- Sys.time()
  U <- rbindlist(lapply(seq_len(nrow(seeds)), function(i) {
    s <- seeds$seed[i]; b <- grow_B(s); m <- length(b$members)
    out <- list(data.table(seed = s, rule = "poly", node = s, adopted = FALSE),
                data.table(seed = s, rule = "B", node = b$members, adopted = b$adopted),
                data.table(seed = s, rule = "A", node = names(compA)[compA == compA[[s]]], adopted = FALSE))
    if (m > 1) for (k in seq_len(N_RAND)) out[[length(out) + 1]] <- data.table(seed = s, rule = sprintf("rand%02d", k), node = grow_rand(s, m), adopted = FALSE)
    rbindlist(out) }))
  cat(sprintf("units grown in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  ## dim controls, paired to >= 50 seeds; their random growth to the paired seed's B size
  d[, area_dec := cut(poly_um2, unique(quantile(poly_um2, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)]
  pool <- d[in_tier & is_defect == FALSE & chemo < 10]
  msz <- U[rule == "B", .(m = .N), by = seed]
  sd50 <- merge(merge(seeds[in_band(seed_chemo)], d[, .(seed = node, area_dec)], by = "seed"), msz, by = "seed")
  ctl <- sd50[, { p <- pool[fov == .BY$fov & area_dec == .BY$area_dec]
                  if (nrow(p)) .(seed = seed, m = m, ctl = p$node[sample.int(nrow(p), .N, replace = nrow(p) < .N)]) else NULL }, by = .(fov, area_dec)]
  CU <- rbindlist(lapply(seq_len(nrow(ctl)), function(i) {
    s <- paste0("ctl_", ctl$seed[i]); c0 <- ctl$ctl[i]
    out <- list(data.table(seed = s, rule = "control", node = c0, adopted = FALSE))
    if (ctl$m[i] > 1) for (k in seq_len(N_RAND)) out[[length(out) + 1]] <- data.table(seed = s, rule = sprintf("ctlrand%02d", k), node = grow_rand(c0, ctl$m[i]), adopted = FALSE)
    rbindlist(out) }))
  U <- rbind(U, CU)
  U[, unit := paste(rule, seed, sep = "|")]
  U <- merge(U, d[, .(node, fov, cell_ID)], by = "node")
  ## rings: touching polygons outside each unit
  edl <- rbind(ed[, .(node = from, nb = to)], ed[, .(node = to, nb = from)])
  RG <- unique(merge(U[, .(unit, node)], edl, by = "node", allow.cartesian = TRUE)[, .(unit, node = nb)])
  RG <- RG[!U[, .(unit, node)], on = c("unit", "node")]
  fwrite(U, file.path(OUT, "unit_members.csv.gz")); fwrite(RG, file.path(OUT, "unit_rings.csv.gz"))
  fwrite(seeds, file.path(OUT, "seeds.csv")); fwrite(ctl[, .(ctl_seed = paste0("ctl_", seed), seed, ctl, m)], file.path(OUT, "controls.csv"))
  fwrite(d[, .(node, cell_id, fov, cell_ID, chemo, depth0, poly_um2, has_nuc, in_tier, is_defect)], file.path(OUT, "polygons.csv.gz"))
  cat(sprintf("units: %s; ring rows %d\n",
              paste(U[, .(n = uniqueN(unit)), by = .(r = sub("[0-9]+$", "", rule))][, sprintf("%s %d", r, n)], collapse = ", "), nrow(RG)))
  quit(save = "no")
}

## ============================================================ analyze
stopifnot(MODE == "analyze")
suppressPackageStartupMessages({ library(BPCells); library(InSituType); library(Matrix) })
U <- fread(file.path(OUT, "unit_members.csv.gz")); RG <- fread(file.path(OUT, "unit_rings.csv.gz"))
P <- fread(file.path(OUT, "polygons.csv.gz")); seeds <- fread(file.path(OUT, "seeds.csv")); ctl <- fread(file.path(OUT, "controls.csv"))
## nucleus measures per unit, from the Cellpose polygon x nucleus overlap table (45_nuclei_cellpose.py)
OV <- rbindlist(lapply(list.files(NUC_DIR, "^overlap_[0-9]+\\.csv$", full.names = TRUE), fread))
NUC <- rbindlist(lapply(list.files(NUC_DIR, "^nuclei_[0-9]+\\.csv$", full.names = TRUE), fread))
OV[, node := paste(fov, cell_ID, sep = ":")]
UO <- merge(U[, .(unit, node)], OV[, .(node, fov, nuc, px)], by = "node", allow.cartesian = TRUE)[, .(inside = sum(px)), by = .(unit, fov, nuc)]
UO <- merge(UO, NUC[, .(fov, nuc, size = px, solidity)], by = c("fov", "nuc"))[inside * UM2 >= 1]
NU <- UO[order(unit, -inside)][, .(n_nuc_overlap = .N, main_um2 = size[1] * UM2, capture_main = inside[1] / size[1],
                                   capture_all = sum(inside) / sum(size), n_owned = sum(size * UM2 >= NUC_MIN & inside / size >= 0.5),
                                   solidity_main = solidity[1], nuc_px = sum(inside)), by = unit]
stopifnot(nrow(NU) > 0)
U[, base := sub("[0-9]+$", "", rule)]

## ---- counts: per-gene, every member and ring polygon, from the step-01 BPCells matrix
ifit <- readRDS("output/39_source_clusters/insitutype/insitutype_fit.rds")
G <- setdiff(rownames(ifit$profiles), CHEMO)
M <- open_matrix_dir("output/01_import_v1/seuratObject_IB1_BPCells_count_matrix")
need_nodes <- unique(c(U$node, RG$node)); P <- P[node %in% need_nodes]
stopifnot(all(P$cell_id %in% colnames(M)))
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz", select = c("cell_id", "nCount_RNA", "chemo_ct", "nCount_negprobes"))
P <- merge(P, reg, by = "cell_id", all.x = TRUE)
## ~1/4 of polygons in these FOVs are outside the matched tier (QC-removed): not in cell_regions, but
## their BPCells counts are real and they can be fragments or neighbours. So depth comes from BPCells for
## every polygon (checked equal to nCount_RNA wherever cell_regions has it), and a missing negative-probe
## mean is filled from the in-tier fit neg ~ nCount (no intercept) -- the proportional model
## estimateBackground itself uses.
tot <- colSums(M[, P$cell_id]); chm <- colSums(M[CHEMO, P$cell_id])
P[, `:=`(n_bp = as.numeric(tot), chemo_bp = as.numeric(chm))]
stopifnot(P[!is.na(nCount_RNA), all(n_bp == nCount_RNA)])
P[, depth0 := n_bp - chemo_bp]
cat(sprintf("BPCells totals match nCount_RNA on all %d in-tier polygons; %d (%.0f%%) outside the tier\n",
            P[!is.na(nCount_RNA), .N], P[is.na(nCount_RNA), .N], 100 * P[, mean(is.na(nCount_RNA))]))
LG <- unlist(LIN_G); GENES_READ <- unique(c(G, HRS_G, LG)); GENES_READ <- intersect(GENES_READ, rownames(M))
X <- as(M[GENES_READ, P$cell_id], "dgCMatrix"); rm(M); colnames(X) <- P$node
P[, neg := nCount_negprobes / N_NEGPROBES]
bneg <- coef(lm(neg ~ n_bp - 1, P[!is.na(neg)]))[[1]]
P[is.na(neg), neg := bneg * n_bp]
cat(sprintf("reading %d polygons x %d genes; negprobe mean imputed for %d (slope %.2e per count)\n", nrow(P), nrow(X), P[is.na(nCount_RNA), .N], bneg))
gs <- function(genes, cols) Matrix::colSums(X[intersect(genes, rownames(X)), cols, drop = FALSE])

## ---- unit profiles: membership matrix (polygons x units), unit counts = X %*% W
units <- unique(U$unit); W <- sparseMatrix(i = match(U$node, P$node), j = match(U$unit, units), x = 1, dims = c(nrow(P), length(units)))
stopifnot(!anyNA(match(U$node, P$node)))
XU <- X %*% W; colnames(XU) <- units
negU <- as.numeric(crossprod(W, P$neg)); names(negU) <- units
YU <- t(XU[G, , drop = FALSE])                       # units x genes, for lldist
keep <- Matrix::rowSums(YU) > 0
bg <- estimateBackground(counts = YU[keep, ], neg = negU[keep])
LL <- as.matrix(lldist(x = ifit$profiles[G, ], mat = YU[keep, ], bg = bg, size = 10))
if (is.null(rownames(LL))) rownames(LL) <- rownames(YU)[keep]
dl <- LL[, "d"] - apply(LL[, setdiff(colnames(LL), "d"), drop = FALSE], 1, max)
UT <- data.table(unit = units, nG = as.numeric(Matrix::rowSums(YU)))
UT[keep, `:=`(dlike = dl, dlike_pt = dl / nG)]
UT[, `:=`(hrs = as.numeric(Matrix::colSums(XU[intersect(HRS_G, rownames(XU)), , drop = FALSE])),
          lin = as.numeric(Matrix::colSums(XU[intersect(LG, rownames(XU)), , drop = FALSE])),
          Tm = as.numeric(Matrix::colSums(XU[intersect(LIN_G$T, rownames(XU)), , drop = FALSE])))]
UT[, purity := log((hrs + 0.5) / (lin + 0.5))]
## rings
RG <- merge(RG, P[, .(node, depth0)], by = "node")
RG[, hrs := gs(HRS_G, node)]
RT <- RG[, .(ring_n = .N, ring_depth = sum(depth0, na.rm = TRUE), ring_hrs = sum(hrs)), by = unit][, ring_rate := 1000 * ring_hrs / ring_depth]
US <- merge(U[, .(n_members = .N, adopted = adopted[1], depth0 = sum(P$depth0[match(node, P$node)], na.rm = TRUE),
                  area_um2 = sum(P$poly_um2[match(node, P$node)]), n_nuc = sum(P$has_nuc[match(node, P$node)]), fov = fov[1]), by = .(unit, seed, rule, base)],
            UT, by = "unit")
US <- merge(US, RT, by = "unit", all.x = TRUE)
US <- merge(US, NU, by = "unit", all.x = TRUE)
US[is.na(n_owned), `:=`(n_owned = 0L, n_nuc_overlap = 0L)]
US <- merge(US, seeds[, .(seed, seed_id, seed_chemo, reviewed)], by = "seed", all.x = TRUE)
fwrite(sg(US), file.path(OUT, "units.csv.gz"))

## ---- merged >= 50 seeds and the per-seed comparisons
S50 <- seeds[in_band(seed_chemo), seed]
per <- function(v) {
  a <- US[seed %in% S50, .(poly = get(v)[rule == "poly"], B = get(v)[rule == "B"], rnd = mean(get(v)[base == "rand"], na.rm = TRUE),
                          nr = sum(base == "rand"), fov = fov[1]), by = seed][nr > 0]
  a[, `:=`(real_minus_rand = B - rnd, B_minus_poly = B - poly, rand_minus_poly = rnd - poly)]
  a }
cl <- US[base %in% c("control", "ctlrand")][, cseed := seed]
ctlv <- function(v) cl[, .(c0 = get(v)[rule == "control"], cr = mean(get(v)[base == "ctlrand"], na.rm = TRUE), n = sum(base == "ctlrand"), fov = fov[1]), by = cseed][n > 0][, delta := cr - c0]
boot_mean <- function(a, col) { fv <- unique(a$fov); bt <- replicate(N_BOOT, { f <- sample(fv, replace = TRUE); mean(a[data.table(fov = f), on = "fov", allow.cartesian = TRUE, nomatch = 0][[col]], na.rm = TRUE) })
  c(est = mean(a[[col]], na.rm = TRUE), lo = unname(quantile(bt, .025, na.rm = TRUE)), hi = unname(quantile(bt, .975, na.rm = TRUE)), p = pboot(bt)) }
FT <- rbindlist(lapply(list(c("F1 fit", "dlike_pt", "above"), c("F1 fit (raw loglik)", "dlike", "above"), c("F2 purity", "purity", "above"),
                            c("F3 ring", "ring_rate", "below")), function(t) {
  a <- per(t[2]); cc <- ctlv(t[2])
  r <- boot_mean(a, "real_minus_rand"); bp <- boot_mean(a, "B_minus_poly"); rp <- boot_mean(a, "rand_minus_poly")
  cd <- if (nrow(cc)) boot_mean(cc, "delta") else c(est = NA, lo = NA, hi = NA, p = NA)
  data.table(test = t[1], measure = t[2], n_seeds = nrow(a), B_minus_poly = bp[["est"]], rand_minus_poly = rp[["est"]],
             real_minus_rand = r[["est"]], lo = r[["lo"]], hi = r[["hi"]], p = r[["p"]],
             pass = if (t[3] == "above") r[["lo"]] > 0 else r[["hi"]] < 0,
             dim_seed_merge_delta = cd[["est"]], dim_lo = cd[["lo"]], dim_hi = cd[["hi"]], n_dim = nrow(cc)) }))
fwrite(sg(FT), file.path(OUT, "fit_tests.csv")); cat(sprintf("\nFIT TESTS (%s seeds whose B unit merged; real B vs its own size-matched random merges):\n", BAND)); print(sg(FT))
pre_ring <- US[seed %in% S50 & rule == "poly", median(ring_rate, na.rm = TRUE)]; ctl_ring <- US[rule == "control", median(ring_rate, na.rm = TRUE)]
cat(sprintf("ring HRS-leaning rate (per 1000 depth0), medians: around seed polygon %.2f; around B %.2f; around random merges %.2f; around dim controls %.2f\n",
            pre_ring, US[seed %in% S50 & rule == "B" & n_members > 1, median(ring_rate, na.rm = TRUE)],
            US[seed %in% S50 & base == "rand", median(ring_rate, na.rm = TRUE)], ctl_ring))

## ---- what the merge does (descriptive), F4 nucleus capture
desc <- US[(seed %in% S50 & rule %in% c("poly", "B", "A")) | rule == "control",
           .(n = .N, merged = mean(n_members > 1), members_med = median(n_members), area_med = median(area_um2), depth_med = median(depth0),
             capture_med = median(capture_main, na.rm = TRUE), whole_nucleus = mean(capture_main >= 0.8, na.rm = TRUE),
             owned_med = median(n_owned, na.rm = TRUE), solidity_med = median(solidity_main, na.rm = TRUE), no_nucleus = mean(n_nuc == 0),
             adopted = mean(adopted)), by = rule]
CAP_OK <- isTRUE(desc[rule == "control", capture_med] >= 0.5)
cat(sprintf("nucleus-capture calibration: dim-control median capture %.2f -> capture measures %s\n",
            desc[rule == "control", capture_med], if (CAP_OK) "USABLE" else "UNUSABLE (not interpreted)"))
fwrite(sg(desc), file.path(OUT, "merge_summary.csv")); cat(sprintf("\nmerge summary (%s seeds; control = area-matched dim polygon):\n", BAND)); print(sg(desc))

## ---- G1 contamination
B50 <- merge(U[rule == "B" & seed %in% S50], P[, .(node, depth0)], by = "node")[, is_seed := node == seed]
added <- B50[is_seed == FALSE]
cat(sprintf("B added members: %d, of which outside the matched tier %d (%.0f%%)\n", nrow(added),
            added[is.na(P$nCount_RNA[match(node, P$node)]), .N], 100 * added[, mean(is.na(P$nCount_RNA[match(node, P$node)]))]))
nb <- merge(RG[unit %in% B50$unit, .(unit, node)], P[, .(node, depth0, fov)], by = "node")
for (L in names(LIN_G)) { added[, (L) := gs(LIN_G[[L]], node)]; nb[, (L) := gs(LIN_G[[L]], node)] }
rate <- function(x, L) 1000 * sum(x[[L]]) / sum(x$depth0, na.rm = TRUE)
G1 <- rbindlist(lapply(names(LIN_G), function(L) {
  if (!nrow(added)) return(data.table(lineage = L))
  fv <- unique(c(added$fov, nb$fov))
  bt <- replicate(N_BOOT, { f <- data.table(fov = sample(fv, replace = TRUE))
    rate(added[f, on = "fov", allow.cartesian = TRUE, nomatch = 0], L) / rate(nb[f, on = "fov", allow.cartesian = TRUE, nomatch = 0], L) })
  data.table(lineage = L, n_added = nrow(added), n_neighbours = nrow(nb), added_rate = rate(added, L), neighbour_rate = rate(nb, L),
             ratio = rate(added, L) / rate(nb, L), lo = quantile(bt, .025, na.rm = TRUE), hi = quantile(bt, .975, na.rm = TRUE)) }), fill = TRUE)
G1[, pass := lineage != "T" | (!is.na(hi) & hi < 1)]
fwrite(sg(G1), file.path(OUT, "gate1_contamination.csv")); cat("\nG1 contamination (markers per 1000 depth0):\n"); print(sg(G1))

## ---- T1 reader (not in the dim run: no reviewed candidates among its seeds)
T1 <- data.table(model = character(), absorbs = logical())
if (!DIM) {
rv <- fread("output/40_zplane/reviewed_cells_z.csv")[samp == "IB1" & adequate == "yes" & kind == "candidate"]
R <- dcast(US[reviewed == TRUE & rule %in% c("poly", "B", "A")], seed_id ~ rule,
           value.var = c("depth0", "capture_main", "main_um2", "n_members", "solidity_main", "dlike_pt"))
setnames(R, "seed_id", "cell_id")
R <- merge(rv[, .(cell_id, hrs_confidence, depth0_rv)], R, by = "cell_id")
R[, `:=`(lpd = log(depth0_rv), lud = log(depth0_B), lad = log(depth0_A))]
cat(sprintf("\nT1: adequate IB1 candidates with units: %d of %d; B merged for %d\n", nrow(R), nrow(rv), R[n_members_B > 1, .N]))
fitm <- function(fm, lab) { d <- R[complete.cases(R[, all.vars(fm), with = FALSE])]; if (nrow(d) < 15) return(NULL)
  m0 <- summary(lm(hrs_confidence ~ lpd, d))$coefficients["lpd", 1]; s <- summary(lm(fm, d)); cf <- s$coefficients
  data.table(model = lab, n = nrow(d), r2 = s$r.squared, depth_alone = m0, depth_with = if ("lpd" %in% rownames(cf)) cf["lpd", 1] else NA_real_,
             terms = paste(sprintf("%s %.2f (p %.2g)", rownames(cf)[-1], cf[-1, 1], cf[-1, 4]), collapse = "; ")) }
T1 <- rbindlist(list(
  fitm(hrs_confidence ~ lpd, "polygon depth"), fitm(hrs_confidence ~ lud, "unit B depth"), fitm(hrs_confidence ~ lad, "unit A depth"),
  fitm(hrs_confidence ~ lpd + lud, "polygon + unit B depth"),
  fitm(hrs_confidence ~ lpd + capture_main_poly, "polygon depth + polygon capture"),
  fitm(hrs_confidence ~ lpd + capture_main_poly + log(main_um2_poly + 1), "... + polygon main-nucleus area"),
  fitm(hrs_confidence ~ lpd + capture_main_B + log(main_um2_B + 1), "polygon depth + unit B capture + area"),
  fitm(hrs_confidence ~ lpd + solidity_main_poly, "polygon depth + main-nucleus solidity"),
  fitm(hrs_confidence ~ lpd + dlike_pt_poly, "polygon depth + polygon d-likeness"),
  fitm(hrs_confidence ~ lpd + dlike_pt_B, "polygon depth + unit B d-likeness")))
if (!nrow(T1)) T1 <- data.table(model = "too few reviewed candidates (smoke?)", n = 0, r2 = NA_real_, depth_alone = NA_real_, depth_with = NA_real_, terms = "")
T1[, drop_frac := 1 - depth_with / depth_alone][, absorbs := !is.na(drop_frac) & drop_frac >= 1 / 3]
fwrite(sg(T1), file.path(OUT, "t1_reader.csv")); cat("\nT1 reader models:\n"); print(sg(T1[, .(model, n, r2, depth_alone, depth_with, drop_frac, absorbs)]))
for (i in seq_len(nrow(T1))) cat(sprintf("  %-45s %s\n", T1$model[i], T1$terms[i]))
fwrite(sg(R), file.path(OUT, "reviewed_units.csv"))
}
writeLines(c(sprintf("%s: %s", FT$test, ifelse(FT$pass, "PASS", "fail")),
             sprintf("F4 nucleus capture calibration: %s", if (CAP_OK) "usable" else "UNUSABLE"),
             sprintf("G1 contamination (T): %s", if (isTRUE(G1[lineage == "T", pass])) "PASS" else "FAIL"),
             if (DIM) "T1: not run (dim seeds)" else sprintf("T1 absorbs depth: %s", if (any(T1$absorbs)) paste(T1[absorbs == TRUE, model], collapse = "; ") else "none")),
           file.path(OUT, "verdict.txt"))
cat("\n"); cat(readLines(file.path(OUT, "verdict.txt")), sep = "\n")
