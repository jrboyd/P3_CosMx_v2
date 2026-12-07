## ============================================================================
## Step 39f -- Do chemokine sources carry T-cell rosettes, and are the rosetting T cells HRS-type?
## SUPERSEDED IN PART by step 39h (39h_script_rosette_labelfree.R, 2026-12-07): the per-cell T call here is a
## sensitivity floor and the "excess over bin T share" mixed denominators. Read 39h before quoting this step.
## Also: FLAT below sits behind /netfiles/volaric_research; during the 2026-12-07 netfiles outage this fails to run.
##
## WHY. Step 39d found the T-cell cluster 2's "sources" are T cells touching chemokine sources
## (median 15 um to a >= 50 source, 71% touching a brighter polygon) holding spill-over chemokine --
## the geometry of the T-cell rosette that surrounds HRS cells. Rosetting T cells are classically
## CD4+, PD-1+, CD40L+ and CCR4+ (CCR4 is the receptor for CCL17/CCL22). This step tests that reading.
##
## DESIGN (fixed before running)
##   centres   step-39 fit set: IB1 sources >= 20 CCL17+CCL22 counts and, for each, its bin-matched,
##             depth-matched dim control (<= 9 counts). The PAIR is the unit of comparison, so local
##             tissue composition and centre depth are held fixed.
##   contact   a neighbour touches a centre if centroid distance <= r_c + r_n + 1.5 um, with r from each
##             polygon's area (r = sqrt(area / pi)); neighbours = all matched-tier, defect-free IB1
##             cells. T cell = step-16 per-cell lineage "T".
##   Q1 source side
##     (a) T contacts per centre, source vs own control (paired; FOV bootstrap of the mean difference);
##         also the EXCESS over expectation = n_T - n_neighbours * (T share of the 100 um bin's typed cells).
##     (b) among sources: T contacts vs HRS-likeness -- InSituType `d`, arm-A cluster 7, step-29 hrs_score --
##         with log depth0, log chemo, bin T share and region in the model.
##   Q2 T side
##     T cells touching a source vs T cells touching that source's control (each T cell counted once;
##     a T cell touching both is dropped), per gene obs/exp with exp from the control-touching T cells
##     in the same depth0 decile (step-28 style), FOV bootstrap. Genes: rosette-type (PDCD1, CD4,
##     CD40LG, CCR4, CXCL13, ICOS, CXCR5, CTLA4, TOX, MAF, IL21, FOXP3, IL2RA, LAG3, TIGIT), cytotoxic
##     (CD8A, CD8B, GZMB), naive (CCR7, SELL), and source genes (BATF3, IRF4, TNFRSF8, IL13, CCL17, CCL22)
##     as the LEAKAGE yardstick.
##   leakage guard  a T-cell gene raised in contacting T cells is attributable to the T cell only if the
##             sources themselves carry little of it: `source_vs_T_level` = cp10k in the sources over
##             cp10k in the control-touching T cells. Read a gene's excess as T-intrinsic only where that
##             ratio is low; where it is high, spill-over from the source could produce it.
##
## n = 1 patient; population contrasts, never per-cell calls (CLAUDE.md: leakage is unmeasurable per cell).
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   sbatch --mem=32G --cpus-per-task=2 --time=1:00:00 ~/repos/.../scripts/sbatch/run_rscript.sh \
##     ~/repos/.../scripts/39f_script_rosette.R
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
OUT <- "output/39_source_clusters/rosette"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FLAT <- "input/CosMx/export1/flatFiles/IB1"
SLACK_UM <- 1.5; N_BOOT <- 1000L; set.seed(3906)
GENES <- list(
  rosette = c("PDCD1", "CD4", "CD40LG", "CCR4", "CXCL13", "ICOS", "CXCR5", "CTLA4", "TOX", "MAF", "IL21", "FOXP3", "IL2RA", "LAG3", "TIGIT"),
  cytotoxic = c("CD8A", "CD8B", "GZMB"), naive = c("CCR7", "SELL"), T_core = c("CD3E", "CD3D"),
  source = c("BATF3", "IRF4", "TNFRSF8", "IL13", "CCL17", "CCL22"))
GALL <- unlist(GENES, use.names = FALSE); GSET <- setNames(rep(names(GENES), lengths(GENES)), GALL)
r3 <- function(x) round(x, 3)
pboot <- function(x) { x <- x[is.finite(x)]; n <- length(x); min(1, 2 * min((1 + sum(x <= 0)) / (1 + n), (1 + sum(x >= 0)) / (1 + n))) }

## ============================================================ centres and neighbours
cc <- fread("output/39_source_clusters/cells.csv.gz")[fit == TRUE, .(cell_id, role, pair_id, cl, depth0, chemo_ct, region, f_T)]
ist <- fread("output/39_source_clusters/insitutype/cells_ist.csv.gz", select = c("cell_id", "ist"))
hs <- fread("output/29_bright_cells/source_cells.csv.gz", select = c("cell_id", "hrs_score"))
cc <- merge(merge(cc, ist, by = "cell_id", all.x = TRUE), hs, by = "cell_id", all.x = TRUE)
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "fov_id", "x_slide_mm", "y_slide_mm", "Area.um2", "lineage", "is_defect", "tier_matched",
                        "nCount_RNA", "chemo_ct", "bx", "by_"))
nb <- reg[samp == "IB1" & tier_matched == TRUE & is_defect == FALSE]
nb[, `:=`(x = x_slide_mm * 1000, y = y_slide_mm * 1000, r = sqrt(Area.um2 / pi), isT = lineage == "T", depth0 = nCount_RNA - chemo_ct)]
## bin T share among typed cells (the expectation for a random neighbour)
nb[, typed := !lineage %in% c("ambiguous", "below_background", "all_markers_0")]
binT <- nb[, .(binT = sum(isT) / max(sum(typed), 1)), by = .(bx, by_)]
nb <- merge(nb, binT, by = c("bx", "by_"), all.x = TRUE)
cen <- merge(cc, nb[, .(cell_id, fov_id, x, y, r, binT)], by = "cell_id")
stopifnot(nrow(cen) == nrow(cc))
cat(sprintf("centres: %d sources, %d controls; neighbour pool %d cells (%d T)\n",
            cen[role == "source", .N], cen[role == "control", .N], nrow(nb), nb[, sum(isT)]))

RMAX <- max(cen$r) + max(nb$r) + SLACK_UM
kn <- RANN::nn2(nb[, .(x, y)], cen[, .(x, y)], k = 40, searchtype = "radius", radius = RMAX)
E <- rbindlist(lapply(seq_len(nrow(cen)), function(i) { j <- kn$nn.idx[i, ]; d <- kn$nn.dists[i, ]; ok <- j > 0
  data.table(centre = cen$cell_id[i], nbr = nb$cell_id[j[ok]], d = d[ok]) }))
E <- E[centre != nbr]
E <- merge(E, nb[, .(nbr = cell_id, r_n = r, isT)], by = "nbr")
E <- merge(E, cen[, .(centre = cell_id, r_c = r)], by = "centre")
E <- E[d <= r_c + r_n + SLACK_UM]
cat(sprintf("contacts: %d (max k = 40 never binding: %s)\n", nrow(E), all(rowSums(kn$nn.idx > 0) < 40)))
ct <- E[, .(n_nb = .N, n_T = sum(isT)), by = centre]
cen <- merge(cen, ct, by.x = "cell_id", by.y = "centre", all.x = TRUE)
cen[is.na(n_nb), `:=`(n_nb = 0L, n_T = 0L)]
cen[, `:=`(exp_T = n_nb * binT, excess_T = n_T - n_nb * binT)]

## ============================================================ Q1a source vs own control
pr <- merge(cen[role == "source", .(pair_id, fov_id, nT_s = n_T, nnb_s = n_nb, ex_s = excess_T)],
            cen[role == "control", .(pair_id, nT_c = n_T, nnb_c = n_nb, ex_c = excess_T)], by = "pair_id")
fovs <- unique(pr$fov_id)
bt <- function(f) { w <- tabulate(match(sample(fovs, replace = TRUE), fovs), length(fovs))[match(pr$fov_id, fovs)]
  c(dT = sum(w * (pr$nT_s - pr$nT_c)) / sum(w), dnb = sum(w * (pr$nnb_s - pr$nnb_c)) / sum(w), dex = sum(w * (pr$ex_s - pr$ex_c)) / sum(w)) }
B <- replicate(N_BOOT, bt())
Q1a <- data.table(measure = c("T-cell contacts per centre", "all contacts per centre", "T contacts above the bin's T share"),
                  source_mean = c(mean(pr$nT_s), mean(pr$nnb_s), mean(pr$ex_s)), control_mean = c(mean(pr$nT_c), mean(pr$nnb_c), mean(pr$ex_c)),
                  diff = c(mean(pr$nT_s - pr$nT_c), mean(pr$nnb_s - pr$nnb_c), mean(pr$ex_s - pr$ex_c)),
                  lo = apply(B, 1, quantile, .025), hi = apply(B, 1, quantile, .975), p_boot = apply(B, 1, pboot), pairs = nrow(pr))
Q1a[, share_with_3plus_T := c(sprintf("%.1f%% vs %.1f%%", 100 * mean(pr$nT_s >= 3), 100 * mean(pr$nT_c >= 3)), "", "")]
fwrite(Q1a[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "q1a_source_vs_control_contacts.csv"))
cat("\nQ1a. contacts, source vs its own bin-matched control:\n"); print(Q1a)
## by brightness tier, the same paired difference
pr <- merge(pr, cen[role == "source", .(pair_id, chemo_ct)], by = "pair_id")
pr[, tier := cut(chemo_ct, c(19.5, 49.5, 99.5, Inf), labels = c("20-49", "50-99", "100+"))]
Q1t <- pr[, .(pairs = .N, T_source = mean(nT_s), T_control = mean(nT_c), excess_diff = mean(ex_s - ex_c),
              share3_source = mean(nT_s >= 3), share3_control = mean(nT_c >= 3)), keyby = tier]
fwrite(Q1t[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "q1a_by_tier.csv")); print(Q1t)

## ============================================================ Q1b among sources: T contacts vs HRS-likeness
S <- cen[role == "source"]
S[, `:=`(in_d = ist == "d", in_c7 = cl == 7L, ldepth = log(depth0), lchemo = log(chemo_ct), hot = region == "cHL_hotspot")]
q1b <- rbindlist(lapply(c("in_d", "in_c7"), function(v) {
  m <- glm(as.formula(sprintf("%s ~ n_T + n_nb + ldepth + lchemo + binT + hot", v)), binomial, S); s <- summary(m)$coefficients
  data.table(outcome = v, term = "n_T (per T contact)", odds_ratio = exp(s["n_T", 1]), p = s["n_T", 4], n = nobs(m)) }))
m3 <- summary(lm(hrs_score ~ n_T + n_nb + ldepth + lchemo + binT + hot, S))$coefficients
q1b <- rbind(q1b, data.table(outcome = "hrs_score (step 29)", term = "n_T (per T contact)", odds_ratio = NA_real_, p = m3["n_T", 4], n = nrow(S)), fill = TRUE)
q1b[outcome == "hrs_score (step 29)", estimate := m3["n_T", 1]]
q1b <- rbind(q1b, S[, .(outcome = "share of sources in d", term = c("0 T contacts", "1-2", "3+"),
                        estimate = c(mean(in_d[n_T == 0]), mean(in_d[n_T %in% 1:2]), mean(in_d[n_T >= 3])),
                        n = c(sum(n_T == 0), sum(n_T %in% 1:2), sum(n_T >= 3)))], fill = TRUE)
fwrite(q1b[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "q1b_contacts_vs_hrs_likeness.csv"))
cat("\nQ1b. among sources, T contacts vs HRS-likeness (adjusted for all contacts, depth, brightness, bin T share, hotspot):\n"); print(q1b)

## ============================================================ Q2 T side
Ts <- E[isT == TRUE]
Ts <- merge(Ts, cen[, .(centre = cell_id, role, pair_id)], by = "centre")
side <- Ts[, .(touches_source = any(role == "source"), touches_control = any(role == "control")), by = nbr]
side <- side[xor(touches_source, touches_control)][, grp := fifelse(touches_source, "touches source", "touches control")]
cat(sprintf("\nQ2. T cells touching a source only: %d; a control only: %d\n", side[grp == "touches source", .N], side[grp == "touches control", .N]))
need <- unique(c(side$nbr, cc[role == "source", cell_id]))
k <- tstrsplit(need, "_", keep = 3:4); kf <- file.path(OUT, "keys.txt"); writeLines(paste(k[[1]], k[[2]], sep = ","), kf)
f <- file.path(FLAT, "IB1_exprMat_file.csv.gz")
hdr <- names(fread(cmd = sprintf("zcat %s | head -1", f))); stopifnot(all(GALL %in% hdr))
ex <- fread(cmd = sprintf("zcat %s | awk -F, 'NR==FNR{k[$1\",\"$2]; next} FNR==1 || (($1\",\"$2) in k)' %s - | cut -d, -f%s",
                          f, kf, paste(match(c("fov", "cell_ID", GALL), hdr), collapse = ","))); unlink(kf)
ex[, cell_id := sprintf("c_2_%d_%d", fov, cell_ID)]
ex <- merge(ex, nb[, .(cell_id, depth0, fov_id)], by = "cell_id")
Tx <- merge(side[, .(cell_id = nbr, grp)], ex, by = "cell_id")
Tx[, dq := cut(depth0, unique(quantile(depth0, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)]
ref <- Tx[grp == "touches control", c(list(dep = sum(as.numeric(depth0))), lapply(.SD, function(z) sum(as.numeric(z)))), by = dq, .SDcols = GALL]
rate <- as.matrix(ref[, ..GALL]) / ref$dep; rownames(rate) <- ref$dq
tg <- Tx[grp == "touches source"]
tfov <- unique(tg$fov_id)
oe <- function(w) { o <- colSums(as.matrix(tg[, ..GALL]) * w); e <- colSums(rate[as.character(tg$dq), , drop = FALSE] * tg$depth0 * w); log2((o + 0.5) / (e + 0.5)) }
o0 <- oe(rep(1, nrow(tg)))
BB <- replicate(N_BOOT, oe(tabulate(match(sample(tfov, replace = TRUE), tfov), length(tfov))[match(tg$fov_id, tfov)]))
## leakage yardstick: how much of each gene the SOURCES carry, relative to control-touching T cells
sx <- ex[cell_id %in% cc[role == "source", cell_id]]
cp <- function(d) 1e4 * colSums(as.matrix(d[, ..GALL])) / sum(as.numeric(d$depth0))
lv <- cp(sx) / pmax(cp(Tx[grp == "touches control"]), 1e-3)
Q2 <- data.table(gene = GALL, set = GSET[GALL], T_touching_source = nrow(tg), T_touching_control = Tx[grp == "touches control", .N],
                 ratio = 2^o0, lo = 2^apply(BB, 1, quantile, .025), hi = 2^apply(BB, 1, quantile, .975), p_boot = apply(BB, 1, pboot),
                 source_vs_T_level = lv[GALL])
Q2[, q := p.adjust(p_boot, "BH")]
Q2[, reading := fifelse(q >= 0.05, "no difference",
                 fifelse(source_vs_T_level >= 0.5, "raised, but sources carry it: spill-over possible",
                 fifelse(ratio > 1, "raised, T-intrinsic", "lowered")))]
fwrite(Q2[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "q2_contacting_T_cells.csv"))
cat("\nQ2. T cells touching a source vs T cells touching its control (depth-matched obs/exp):\n")
print(Q2[, .(gene, set, ratio = r3(ratio), lo = r3(lo), hi = r3(hi), q = signif(q, 2), source_vs_T_level = r3(source_vs_T_level), reading)])
## CD4 vs CD8 balance among contacting T cells
bal <- Tx[, .(cells = .N, CD4_pos = mean(CD4 > 0), CD8_pos = mean(CD8A + CD8B > 0), PD1_pos = mean(PDCD1 > 0), CD40LG_pos = mean(CD40LG > 0),
              CCR4_pos = mean(CCR4 > 0), depth_med = as.numeric(median(depth0))), by = grp]
fwrite(bal[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "q2_detection_shares.csv")); print(bal)

## ============================================================ figure
pf <- Q2[set != "T_core"][, gene := factor(gene, levels = rev(GALL))]
p <- ggplot(pf, aes(ratio, gene, colour = reading)) + geom_vline(xintercept = 1, colour = "#c3c2b7") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = .3) + facet_grid(set ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(trans = "log2", breaks = c(0.5, 0.71, 1, 1.41, 2, 4, 8)) +
  scale_colour_manual(values = c("no difference" = "#9a9a9a", "raised, T-intrinsic" = "#d6402a",
                                 "raised, but sources carry it: spill-over possible" = "#b8a03a", "lowered" = "#2a78d6"), name = NULL) +
  labs(x = "T cells touching a source ÷ T cells touching its matched control (depth-matched, log2 axis)", y = NULL,
       title = "Are the T cells touching chemokine sources rosette-type?", subtitle = "95% FOV-bootstrap intervals") +
  theme_minimal(base_size = 10) + theme(legend.position = "top", legend.justification = "left", strip.text.y = element_text(angle = 0, hjust = 0))
ggsave(file.path(OUT, "contacting_T_genes.png"), p, width = 8.5, height = 8, dpi = 150, bg = "white")
cat("wrote", OUT, "\n")
