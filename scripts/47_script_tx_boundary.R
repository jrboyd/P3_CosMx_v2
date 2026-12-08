## ============================================================================
## Step 47 stage B -- WHERE inside the polygon do a deep cell's transcripts sit? (IB1 tx file, netfiles)
##
## Stage A (47_script_depth_neighbours.R): the CD3 rate does not rise with depth, no rosette measure
## carries the reader's depth link, and area and transcript density carry it EQUALLY (1.47 / 1.46).
## So "deep" is not "big", and not T contamination. Two molecule-level readings remain:
##   (1) GENERAL spill-over: a deep polygon's surplus is any-gene transcripts from all neighbours, piled
##       at its edge. Then deep cells show an EDGE EXCESS.
##   (2) RNA-rich cell: the surplus is the cell's own RNA, spread through it -- HRS cells have abundant
##       RNA-rich cytoplasm -- and the score follows CYTOPLASMIC (or nuclear) depth.
## INPUT: output/47_depth_neighbours/tx_cells.csv.gz (47_submit_tx_extract.sh; chemokines and control
## probes excluded below), focal_cells.csv.gz (stage A), step-35 polygon vertices (FOV-local px, the
## tx file's x_local_px / y_local_px frame).
## MEASURES (fixed before running), per focal polygon:
##   edge_excess  share of transcripts within 1 um of the polygon edge / that band's share of the area
##                (1 = uniform; grid of polygon points at 2 px for the area share). 2 um beside it.
##   t_edge       the same share for CD3D/E/G molecules, pooled per set (too few per cell)
##   comp shares  fraction of transcripts per CellComp label (vendor: nuclear / cytoplasm / membrane)
## TESTS
##   B1 spill-over: Spearman(log depth0, edge_excess) in candidates; partial given log area in sources
##      (FOV bootstrap). SPILL-OVER DRIVES DEPTH if both CIs are above 0. score ~ log depth + edge_excess.
##   B2 T markers at the edge: pooled CD3 edge share vs all-gene edge share, sources and dim controls
##      (FOV bootstrap of the ratio). Context for whether spill-over exists at all.
##   B3 compartment: score ~ log(nuclear depth) + log(cytoplasm depth) (+1 each); which carries; and
##      score ~ log depth + cytoplasm share.
## ============================================================================
suppressPackageStartupMessages(library(data.table))
OUT <- "output/47_depth_neighbours"; S35 <- "output/35_giant_cells"
UM <- 0.120280945; BAND1 <- 1 / UM; BAND2 <- 2 / UM; N_BOOT <- 2000L
TG <- c("CD3D", "CD3E", "CD3G"); CHEMO <- c("CCL17", "CCL22")
set.seed(471)
sg <- function(DT) DT[, lapply(.SD, function(x) if (is.double(x)) signif(x, 4) else x)]
pboot <- function(x) { x <- x[is.finite(x)]; n <- length(x); min(1, 2 * min((1 + sum(x <= 0)) / (1 + n), (1 + sum(x >= 0)) / (1 + n))) }
ci <- function(bt) c(lo = unname(quantile(bt, .025, na.rm = TRUE)), hi = unname(quantile(bt, .975, na.rm = TRUE)), p = pboot(bt))

F <- fread(file.path(OUT, "focal_cells.csv.gz"))
TX <- fread(file.path(OUT, "tx_cells.csv.gz"))[!target %in% CHEMO]
cat(sprintf("tx rows %d for %d cells; CellComp: %s\n", nrow(TX), uniqueN(TX$cell),
            paste(TX[, .N, by = CellComp][, sprintf("%s %.1f%%", CellComp, 100 * N / sum(N))], collapse = ", ")))
TX[, `:=`(fov = as.integer(tstrsplit(cell, "_")[[3]]), cell_ID = as.integer(tstrsplit(cell, "_")[[4]]))]

## distance from points to a closed polygon's boundary, and even-odd inside test
seg_dist <- function(px, py, vx, vy) {
  n <- length(vx); d <- rep(Inf, length(px))
  for (i in seq_len(n)) { j <- if (i == n) 1L else i + 1L
    ax <- vx[i]; ay <- vy[i]; bx <- vx[j]; by <- vy[j]; dx <- bx - ax; dy <- by - ay; L <- dx * dx + dy * dy
    t <- if (L > 0) pmin(pmax(((px - ax) * dx + (py - ay) * dy) / L, 0), 1) else 0
    d <- pmin(d, sqrt((px - ax - t * dx)^2 + (py - ay - t * dy)^2)) }
  d }
inside <- function(px, py, vx, vy) { n <- length(vx); r <- logical(length(px))
  for (i in seq_len(n)) { j <- if (i == n) 1L else i + 1L
    if (vy[i] == vy[j]) next
    r <- xor(r, ((py >= min(vy[i], vy[j])) & (py < max(vy[i], vy[j]))) & (px < vx[i] + (py - vy[i]) * (vx[j] - vx[i]) / (vy[j] - vy[i]))) }
  r }

fovs <- sort(unique(F$fov))
R <- rbindlist(lapply(fovs, function(f) {
  pg <- fread(file.path(S35, "polygons", sprintf("IB1_%d.csv", f)), header = FALSE, col.names = c("fov", "cell_ID", "x", "y"))[cell_ID %in% F[fov == f, cell_ID]]
  tx <- TX[fov == f]
  rbindlist(lapply(split(pg, by = "cell_ID"), function(p) {
    vx <- p$x; vy <- p$y; t <- tx[cell_ID == p$cell_ID[1]]
    gx <- seq(floor(min(vx)), ceiling(max(vx)), by = 2); gy <- seq(floor(min(vy)), ceiling(max(vy)), by = 2)
    G <- CJ(x = gx, y = gy); G <- G[inside(x, y, vx, vy)]
    if (nrow(G) < 10 || nrow(t) < 10) return(NULL)
    gd <- seg_dist(G$x, G$y, vx, vy); td <- seg_dist(t$x_local_px, t$y_local_px, vx, vy)
    tin <- inside(t$x_local_px, t$y_local_px, vx, vy)
    isT <- t$target %in% TG
    data.table(fov = f, cell_ID = p$cell_ID[1], n_tx = nrow(t), out_poly = mean(!tin),
               a1 = mean(gd <= BAND1), a2 = mean(gd <= BAND2), e1 = mean(td <= BAND1), e2 = mean(td <= BAND2),
               nT = sum(isT), nT_e1 = sum(isT & td <= BAND1),
               comp_nuc = mean(t$CellComp == "Nuclear"), comp_cyto = mean(t$CellComp == "Cytoplasm"), comp_mem = mean(t$CellComp == "Membrane"),
               n_nuc = sum(t$CellComp == "Nuclear"), n_cyto = sum(t$CellComp == "Cytoplasm")) })) }))
R[, `:=`(edge_excess = e1 / a1, edge_excess2 = e2 / a2)]
F <- merge(F, R, by = c("fov", "cell_ID"))
cat(sprintf("measured %d focal cells; tx count vs BPCells depth0 (non-chemokine): median ratio %.3f; outside own polygon median %.3f\n",
            nrow(F), F[, median(n_tx / depth0)], F[, median(out_poly)]))
fwrite(sg(F), file.path(OUT, "focal_tx.csv.gz"))
grp <- F[, .(n = .N, edge_excess = median(edge_excess), edge_excess2 = median(edge_excess2), band1_area = median(a1),
             comp_nuc = median(comp_nuc), comp_cyto = median(comp_cyto), comp_mem = median(comp_mem),
             T_edge_share = sum(nT_e1) / sum(nT), all_edge_share = sum(e1 * n_tx) / sum(n_tx)), by = set]
fwrite(sg(grp), file.path(OUT, "B_groups.csv")); cat("\nby set:\n"); print(sg(grp))

A <- F[set == "candidate" & !is.na(score)][, lpd := log(depth0_rv)]
S <- F[set == "source"][, `:=`(lpd = log(depth0), la = log(area))]
## B1
rc <- cor(A$lpd, A$edge_excess, method = "spearman"); btc <- replicate(N_BOOT, { i <- sample(nrow(A), replace = TRUE); cor(A$lpd[i], A$edge_excess[i], method = "spearman") })
pr <- function(d) { r <- function(y) resid(lm(rank(y) ~ d$la)); cor(r(d$lpd), r(d$edge_excess)) }
rs <- pr(S); fv <- unique(S$fov); bts <- replicate(N_BOOT, pr(S[data.table(fov = sample(fv, replace = TRUE)), on = "fov", allow.cartesian = TRUE, nomatch = 0]))
fB1 <- summary(lm(score ~ lpd + edge_excess, A))$coefficients
B1 <- rbind(data.table(set = "candidates", stat = "Spearman(log depth, edge excess)", est = rc, t(ci(btc))),
            data.table(set = ">= 50 sources", stat = "partial | log area", est = rs, t(ci(bts))))
SPILL <- all(B1$lo > 0)
fwrite(sg(B1), file.path(OUT, "B1_edge_excess.csv")); cat("\nB1 edge excess vs depth:\n"); print(sg(B1))
cat(sprintf("score ~ log depth + edge_excess: edge %.3f (p %.2g), depth %.2f\n", fB1["edge_excess", 1], fB1["edge_excess", 4], fB1["lpd", 1]))
## B2
B2 <- rbindlist(lapply(c("source", "dim_control", "candidate"), function(s) { d <- F[set == s]; fvv <- unique(d$fov)
  st <- function(x) (sum(x$nT_e1) / sum(x$nT)) / (sum(x$e1 * x$n_tx) / sum(x$n_tx))
  bt <- replicate(N_BOOT, st(d[data.table(fov = sample(fvv, replace = TRUE)), on = "fov", allow.cartesian = TRUE, nomatch = 0]))
  data.table(set = s, n_T_molecules = sum(d$nT), T_edge_over_all_edge = st(d), t(ci(log(bt)))) }))
fwrite(sg(B2), file.path(OUT, "B2_T_at_edge.csv")); cat("\nB2 CD3 molecules at the edge relative to all molecules (CI/p on the log ratio):\n"); print(sg(B2))
## B3
fB3 <- summary(lm(score ~ log(n_nuc + 1) + log(n_cyto + 1), A)); fB3b <- summary(lm(score ~ lpd + comp_cyto, A))
bt3 <- replicate(N_BOOT, { i <- sample(nrow(A), replace = TRUE); coef(lm(score ~ log(n_nuc + 1) + log(n_cyto + 1), A[i]))[2:3] })
B3 <- data.table(term = c("log nuclear depth", "log cytoplasm depth", "cytoplasm share | log depth"),
                 coef = c(fB3$coefficients[2:3, 1], fB3b$coefficients["comp_cyto", 1]), p = c(fB3$coefficients[2:3, 4], fB3b$coefficients["comp_cyto", 4]),
                 lo = c(apply(bt3, 1, quantile, .025), NA), hi = c(apply(bt3, 1, quantile, .975), NA), r2 = c(fB3$r.squared, fB3$r.squared, fB3b$r.squared),
                 rho_depth = c(cor(A$lpd, log(A$n_nuc + 1), method = "spearman"), cor(A$lpd, log(A$n_cyto + 1), method = "spearman"), cor(A$lpd, A$comp_cyto, method = "spearman")))
fwrite(sg(B3), file.path(OUT, "B3_compartment.csv")); cat("\nB3 compartment (adequate IB1 candidates):\n"); print(sg(B3))
cmp <- rbindlist(lapply(c("comp_nuc", "comp_cyto", "comp_mem", "edge_excess"), function(v) data.table(measure = v,
  candidate = F[set == "candidate", median(get(v))], rv_control = F[set == "rv_control", median(get(v))],
  source = F[set == "source", median(get(v))], dim_control = F[set == "dim_control", median(get(v))])))
fwrite(sg(cmp), file.path(OUT, "B_compare_sets.csv")); print(sg(cmp))

v <- readLines(file.path(OUT, "verdict.txt")); v <- v[!grepl("^B[123]", v)]
writeLines(c(v, sprintf("B1 spill-over drives depth: %s (edge excess vs depth: candidates %+.2f [%.2f, %.2f]; sources | area %+.2f [%.2f, %.2f])",
                        if (SPILL) "YES" else "no", B1$est[1], B1$lo[1], B1$hi[1], B1$est[2], B1$lo[2], B1$hi[2]),
                sprintf("B2 CD3 at the edge vs all genes: sources x%.2f, dim controls x%.2f, candidates x%.2f", B2$T_edge_over_all_edge[1], B2$T_edge_over_all_edge[2], B2$T_edge_over_all_edge[3]),
                sprintf("B3 nuclear depth %.2f [%.2f, %.2f]; cytoplasm depth %.2f [%.2f, %.2f]; cytoplasm share given depth %+.2f (p %.2g)",
                        B3$coef[1], B3$lo[1], B3$hi[1], B3$coef[2], B3$lo[2], B3$hi[2], B3$coef[3], B3$p[3])),
           file.path(OUT, "verdict.txt"))
cat("\n"); cat(readLines(file.path(OUT, "verdict.txt")), sep = "\n")
