## ============================================================================
## Step 39g -- Do the low-information source clusters sit in over-fixation-damaged tissue, and does `d`
## sit in cleaner tissue?
##
## WHY. About 40% of step-39 sources fall in clusters with no coherent markers (arm A 1/8/10, InSituType
## `g`). IB1's over-fixation defect (vendor InSituType cluster `i`, CLAUDE.md fact 9) is dropped per cell,
## but it is spatially clustered -- a rim, heavier in the hotspots -- so a defect-free cell can still sit in
## damaged tissue and carry a flattened, uninformative profile. The expectation for `d` is the reverse.
##
## DESIGN (fixed before running)
##   cells     step-39 fit set (IB1 sources >= 20 and their bin-matched dim controls; all defect-free).
##   burden    (1) defect fraction of the cell's 100 um bin (all matched-tier cells, defect included);
##             (2) defect fraction of matched-tier cells within 30 um of the cell (finer than the bin,
##             and the only measure that can differ between a source and its own bin-matched control).
##   groups    InSituType: `g` (low-information), `d` (HRS-like), other source clusters; arm A:
##             low-information 1/8/10, cluster 7, other source clusters. Controls shown for reference.
##   tests     (a) per group, median burden with an FOV-bootstrap interval;
##             (b) among sources, logistic membership (`g`, `d`, arm-A low-info, arm-A 7) on 30 um burden
##                 with log depth0, log chemo and hotspot in the model;
##             (c) within pairs: source minus its own control on 30 um burden, by the source's group --
##                 if low-information sources sit in damaged pockets of their bin, this is positive for them.
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   sbatch --mem=16G --time=0:30:00 ~/repos/.../scripts/sbatch/run_rscript.sh ~/repos/.../scripts/39g_script_source_fixation.R
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
OUT <- "output/39_source_clusters/fixation"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
R_UM <- 30; N_BOOT <- 1000L; set.seed(3907)
r3 <- function(x) round(x, 3)

cc <- fread("output/39_source_clusters/cells.csv.gz")[fit == TRUE, .(cell_id, role, pair_id, cl, depth0, chemo_ct, region)]
cc <- merge(cc, fread("output/39_source_clusters/insitutype/cells_ist.csv.gz", select = c("cell_id", "ist")), by = "cell_id")
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "fov_id", "x_slide_mm", "y_slide_mm", "is_defect", "tier_matched", "bx", "by_"))
pool <- reg[samp == "IB1" & tier_matched == TRUE][, `:=`(x = x_slide_mm * 1000, y = y_slide_mm * 1000)]
cat(sprintf("IB1 matched-tier cells: %d, defect %.1f%%\n", nrow(pool), 100 * mean(pool$is_defect)))
binD <- pool[, .(bin_defect = mean(is_defect), bin_cells = .N), by = .(bx, by_)]
cc <- merge(cc, pool[, .(cell_id, fov_id, x, y, bx, by_)], by = "cell_id")
cc <- merge(cc, binD, by = c("bx", "by_"), all.x = TRUE)
kn <- RANN::nn2(pool[, .(x, y)], cc[, .(x, y)], k = 150, searchtype = "radius", radius = R_UM)
idx <- kn$nn.idx; idx[idx == 0] <- NA
dmat <- matrix(pool$is_defect[idx], nrow = nrow(idx))
cc[, `:=`(n30 = rowSums(!is.na(dmat)) - 1L, local_defect = (rowSums(dmat, na.rm = TRUE)) / pmax(rowSums(!is.na(dmat)) - 1, 1))]
cat(sprintf("30 um neighbourhoods: median %d cells; k cap of 150 reached for %d centres\n", as.integer(median(cc$n30)), sum(rowSums(kn$nn.idx > 0) == 150)))

cc[, ist_grp := fifelse(role == "control", "dim controls", fifelse(ist == "g", "g low-information", fifelse(ist == "d", "d HRS-like", "other source clusters")))]
cc[, A_grp := fifelse(role == "control", "dim controls", fifelse(cl %in% c(1, 8, 10), "1/8/10 low-information",
                fifelse(cl == 7, "7 HRS-like activation", "other source clusters")))]

## (a) group medians, FOV bootstrap
fovs <- unique(cc$fov_id)
grp_tab <- function(gcol) {
  agg <- function(w) { x <- cc[, c(gcol, "fov_id", "bin_defect", "local_defect"), with = FALSE][, wt := w[match(fov_id, fovs)]]
    x[, .(bin = sum(wt * bin_defect) / sum(wt), local = sum(wt * local_defect) / sum(wt)), keyby = c(gcol)] }
  o <- cc[, .(cells = .N, bin_defect_med = median(bin_defect), local_defect_med = median(local_defect),
              bin_mean = mean(bin_defect), local_mean = mean(local_defect), hotspot = mean(region == "cHL_hotspot")), keyby = c(gcol)]
  B <- replicate(N_BOOT, agg(tabulate(match(sample(fovs, replace = TRUE), fovs), length(fovs)))$local)
  o[, `:=`(local_mean_lo = apply(B, 1, quantile, .025), local_mean_hi = apply(B, 1, quantile, .975))]
  setnames(o, gcol, "group"); o[, partition := gcol][] }
A <- rbind(grp_tab("ist_grp"), grp_tab("A_grp"))
fwrite(A[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "defect_by_group.csv"))
cat("\n(a) defect burden by group (fractions):\n"); print(A[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)])

## (b) among sources, membership ~ 30 um burden + covariates (per 10 percentage points)
S <- cc[role == "source"][, `:=`(ld10 = local_defect * 10, ldepth = log(depth0), lchemo = log(chemo_ct), hot = region == "cHL_hotspot")]
outs <- list(`InSituType g (low-info)` = quote(ist == "g"), `InSituType d (HRS-like)` = quote(ist == "d"),
             `arm A 1/8/10 (low-info)` = quote(cl %in% c(1, 8, 10)), `arm A 7 (HRS-like)` = quote(cl == 7))
Bt <- rbindlist(lapply(names(outs), function(nm) { S[, y := eval(outs[[nm]])]
  m0 <- summary(glm(y ~ ld10, binomial, S))$coefficients; m1 <- summary(glm(y ~ ld10 + ldepth + lchemo + hot, binomial, S))$coefficients
  data.table(outcome = nm, share = mean(S$y), OR_per_10pt_unadj = exp(m0["ld10", 1]), p_unadj = m0["ld10", 4],
             OR_per_10pt_adj = exp(m1["ld10", 1]), p_adj = m1["ld10", 4]) }))
fwrite(Bt[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "membership_vs_defect.csv"))
cat("\n(b) sources: odds of membership per +10 points of local (30 um) defect fraction:\n"); print(Bt[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])

## (c) within pairs: source minus its own control, local burden
pr <- merge(cc[role == "source", .(pair_id, ist_grp, A_grp, fov_id, ls = local_defect)], cc[role == "control", .(pair_id, lc = local_defect)], by = "pair_id")
Ct <- rbindlist(lapply(c("ist_grp", "A_grp"), function(g) pr[, { d <- ls - lc; f <- unique(fov_id)
  B <- replicate(N_BOOT, { w <- tabulate(match(sample(f, replace = TRUE), f), length(f))[match(fov_id, f)]; sum(w * d) / sum(w) })
  .(pairs = .N, source_local = mean(ls), control_local = mean(lc), diff = mean(d), lo = quantile(B, .025), hi = quantile(B, .975)) }, by = c(g)][, partition := g]))
setnames(Ct, c("ist_grp"), c("group"), skip_absent = TRUE)
Ct[is.na(group), group := A_grp][, A_grp := NULL]
fwrite(Ct[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "pairs_local_defect.csv"))
cat("\n(c) within pairs, local defect fraction, source minus own control:\n"); print(Ct[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)])

p <- ggplot(cc[, .(ist_grp, local_defect)], aes(local_defect, colour = ist_grp)) + stat_ecdf(linewidth = .7) +
  scale_colour_manual(values = c("g low-information" = "#9a9a9a", "d HRS-like" = "#0b3d7a", "other source clusters" = "#1f9e89", "dim controls" = "#c97b3c"), name = NULL) +
  labs(x = sprintf("over-fixation defect fraction within %d um", R_UM), y = "cumulative share of cells", title = "Local defect burden by InSituType group") +
  theme_minimal(base_size = 11) + theme(legend.position = "top", legend.justification = "left")
ggsave(file.path(OUT, "local_defect_ecdf.png"), p, width = 7, height = 4.5, dpi = 150, bg = "white")

## ============================================================ (d) where in the section: periphery vs core
## Added after (a)-(c), at the user's prompt: the defect is a PERIPHERAL RIM (fact 9), so ask directly
## where each group sits relative to the section edge, and whether position explains membership beyond
## the local burden of (a)-(c).
## Edge distance: 100 um lattice; a bin is TISSUE if it holds >= MIN_BIN matched-tier cells COUNTING
## defect cells (a damaged rim is still tissue -- step 21 measured on post-drop bins inside one piece,
## which moves the edge inward); edge_um = distance from the cell to the nearest non-tissue lattice
## cell's centre, minus half a bin. Internal holes (vessels, tears) count as edges too.
## Check first: the measure must reproduce the rim (bin defect fraction falling with edge distance).
MIN_BIN <- 10L
occ <- pool[, .(n = .N, defect = mean(is_defect)), by = .(bx, by_)]
tis <- occ[n >= MIN_BIN]
G <- CJ(bx = seq(min(tis$bx) - 1, max(tis$bx) + 1), by_ = seq(min(tis$by_) - 1, max(tis$by_) + 1))
EMP <- G[!tis, on = c("bx", "by_")]
## bin lattice -> um: the bins' own cell centroids fix origin and scale
lat <- pool[, .(cx = mean(x), cy = mean(y)), by = .(bx, by_)]
fx <- lm(cx ~ bx, lat); fy <- lm(cy ~ by_, lat)
stopifnot(abs(abs(coef(fx)[2]) - 100) < 2, abs(abs(coef(fy)[2]) - 100) < 2)        # 100 um bins
EMP[, `:=`(ex = predict(fx, data.table(bx = bx)), ey = predict(fy, data.table(by_ = by_)))]
edge_of <- function(x, y) pmax(RANN::nn2(EMP[, .(ex, ey)], data.table(x, y), k = 1)$nn.dists[, 1] - 50, 0)
tis[, edge_um := edge_of(predict(fx, data.table(bx = bx)), predict(fy, data.table(by_ = by_)))]
rim <- cor.test(tis$defect, tis$edge_um, method = "spearman", exact = FALSE)
rimb <- tis[, .(bins = .N, defect_mean = mean(defect)), keyby = .(edge_band = cut(edge_um, c(-1, 100, 200, 400, 800, 1600, Inf), dig.lab = 5))]
cat(sprintf("\n(d) tissue bins %d; rho(bin defect fraction, edge distance) = %.3f (step 21 found -0.578)\n", nrow(tis), rim$estimate))
print(rimb)
cc[, edge_um := edge_of(x, y)]
cc[, edge_band := cut(edge_um, c(-1, 100, 200, 400, 800, 1600, Inf), dig.lab = 5)]
D1 <- rbind(cc[, .(cells = .N, edge_med_um = median(edge_um), within_400um = mean(edge_um <= 400), beyond_800um = mean(edge_um > 800)), keyby = .(group = ist_grp)][, partition := "ist_grp"],
            cc[, .(cells = .N, edge_med_um = median(edge_um), within_400um = mean(edge_um <= 400), beyond_800um = mean(edge_um > 800)), keyby = .(group = A_grp)][, partition := "A_grp"])
fwrite(D1[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "edge_by_group.csv"))
cat("\nedge position by group:\n"); print(D1[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)])
## share of SOURCES in each group, by edge band (what a reader sees moving from rim to core)
D2 <- cc[role == "source", .(sources = .N, g_low_info = mean(ist == "g"), d_hrs_like = mean(ist == "d"),
                             A_low_info = mean(cl %in% c(1, 8, 10)), A_7 = mean(cl == 7), local_defect = mean(local_defect)), keyby = edge_band]
fwrite(D2[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "groups_by_edge_band.csv"))
cat("\nsource composition by distance from the edge:\n"); print(D2[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)])
## membership ~ log edge distance, then + local defect: does position carry anything beyond local damage?
S <- cc[role == "source"][, `:=`(ledge = log2(edge_um + 50), ld10 = local_defect * 10, ldepth = log(depth0), lchemo = log(chemo_ct), hot = region == "cHL_hotspot")]
D3 <- rbindlist(lapply(names(outs), function(nm) { S[, y := eval(outs[[nm]])]
  m1 <- summary(glm(y ~ ledge + ldepth + lchemo + hot, binomial, S))$coefficients
  m2 <- summary(glm(y ~ ledge + ld10 + ldepth + lchemo + hot, binomial, S))$coefficients
  data.table(outcome = nm, OR_per_doubling_edge = exp(m1["ledge", 1]), p = m1["ledge", 4],
             OR_per_doubling_edge_given_local_defect = exp(m2["ledge", 1]), p_given_defect = m2["ledge", 4],
             OR_local_defect_given_edge = exp(m2["ld10", 1]), p_defect_given_edge = m2["ld10", 4]) }))
fwrite(D3[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "membership_vs_edge.csv"))
cat("\nmembership vs edge distance (per doubling; adjusted for depth, brightness, hotspot; then also local defect):\n")
print(D3[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])
fwrite(cc[, .(cell_id, role, pair_id, cl, ist, ist_grp, A_grp, fov_id, region, bin_defect, local_defect = r3(local_defect), edge_um = round(edge_um))],
       file.path(OUT, "cells_fixation_edge.csv.gz"))
pe <- ggplot(D2[, .(edge_band, `g low-information` = g_low_info, `d HRS-like` = d_hrs_like)] |> melt(id.vars = "edge_band"),
             aes(edge_band, value, colour = variable, group = variable)) + geom_line(linewidth = .8) + geom_point(size = 2) +
  scale_colour_manual(values = c("g low-information" = "#9a9a9a", "d HRS-like" = "#0b3d7a"), name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "distance from the section edge (um)", y = "share of sources", title = "Where in IB1 the source groups sit, rim to core") +
  theme_minimal(base_size = 11) + theme(legend.position = "top", legend.justification = "left")
ggsave(file.path(OUT, "groups_by_edge.png"), pe, width = 7, height = 4.2, dpi = 150, bg = "white")
cat("wrote", OUT, "\n")
