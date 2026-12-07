## ============================================================================
## Step 39h -- Sensitivity reruns of step 39f (T-cell rosettes around chemokine sources).
##
## WHY. 39f called a neighbour "T" with the step-16 argmax lineage (CD3D/CD3E/CD3G/TRAC, margin 1.5).
## That call is weak in IB1: 52.6% of the neighbour pool is untyped and only 5.9% is T; of IB1 step-19
## T cells only 35% are argmax T (48% get no marker call), and pooled over both slides only 44.7% of
## argmax-T cells are step-19 T. So 39f's absolute rosette numbers (>= 3 T contacts in 1.4% of sources)
## are a sensitivity floor, and its "excess over the bin's T share" multiplied a share among TYPED cells
## by ALL neighbours, which inflates the expectation (both arms came out negative).
##
## DESIGN (fixed before running). Same centres (step-39 fit set: IB1 sources >= 20 CCL17+CCL22 counts,
## each with its bin-matched, depth-matched dim control), same neighbour pool (IB1 matched-tier,
## defect-free), same contact rule (centroid distance <= r_c + r_n + 1.5 um, r = sqrt(area / pi)).
##   Fix A, label-free (primary). Per centre, sum the step-01 coarse lineage marker counts
##     (scripts/lib/lineage.R LINEAGE_SETS_COARSE) over ALL touching polygons, typed or not:
##     marker MASS (counts) and marker cp10k (mass / summed neighbour depth0, depth0 = nCount - CCL17 - CCL22).
##     Paired source minus own control, FOV bootstrap, (1 + count) / (1 + n) p, overall and by
##     brightness tier (20-49 / 50-99 / 100+). Leakage yardstick: the same quantities for the non-T
##     lineages (B, myeloid primary; fibro/endo/NK/PC reported). A rosette needs T mass to rise MORE
##     than the other lineages' mass: the test is log2(source/control) for T minus the same for B
##     and for myeloid. Secondary: count of touching polygons with >= 2 T-marker counts (a label-free
##     "T-marker-positive neighbour"), and the share of centres with 3+ of them.
##   Fix B, step-19 labels (sensitivity arm). Q1a / Q1b / Q2 of 39f rerun with T = step-19
##     `celltype_cluster == "T cell"`; "Hodgkin chemokine niche" is in no cell-type role (neither T nor
##     typed). Expectation fixed in both arms: exp_typed = n_typed_neighbours * (T / typed in the 100 um
##     bin) and exp_all = n_all_neighbours * (T / all cells in the bin) -- consistent denominators. The
##     step-16 arm is recomputed with the same fixed expectation, so the two arms differ only in the label.
##
## COUNTS come from the step-01 BPCells matrix (output/01_import_v1/seuratObject_IB1_BPCells_count_matrix),
## not the vendor flat file 39f read: input/CosMx is a symlink into /netfiles/volaric_research, which is
## unreadable during a netfiles service disruption (2026-12-07, expected to be temporary); the BPCells copy
## is on gpfs1 and does not depend on netfiles. The script checks the matrix's column sums
## against nCount_RNA and its CCL17+CCL22 against chemo_ct before using it.
##
## n = 1 patient; population contrasts, never per-cell calls (CLAUDE.md: leakage is unmeasurable per cell).
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   sbatch --mem=32G --cpus-per-task=2 --time=1:00:00 --job-name=39h --output=logs/39h_%j.out --error=logs/39h_%j.err \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/39h_script_rosette_labelfree.R [smoke]
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(BPCells) })
SMOKE <- "smoke" %in% commandArgs(TRUE)
REPO <- Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
source(file.path(REPO, "scripts/lib/lineage.R"))          # LINEAGE_SETS_COARSE
OUT <- "output/39_source_clusters/rosette"; if (SMOKE) OUT <- file.path(OUT, "smoke")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
MAT <- "output/01_import_v1/seuratObject_IB1_BPCells_count_matrix"
SLACK_UM <- 1.5; N_BOOT <- if (SMOKE) 30L else 1000L; set.seed(3908)
NICHE <- "Hodgkin chemokine niche"; T_POS_MIN <- 2L
LIN <- LINEAGE_SETS_COARSE; LNAMES <- names(LIN)
GENES <- list(
  rosette = c("PDCD1", "CD4", "CD40LG", "CCR4", "CXCL13", "ICOS", "CXCR5", "CTLA4", "TOX", "MAF", "IL21", "FOXP3", "IL2RA", "LAG3", "TIGIT"),
  cytotoxic = c("CD8A", "CD8B", "GZMB"), naive = c("CCR7", "SELL"), T_core = c("CD3E", "CD3D"),
  source = c("BATF3", "IRF4", "TNFRSF8", "IL13", "CCL17", "CCL22"))
GALL <- unlist(GENES, use.names = FALSE); GSET <- setNames(rep(names(GENES), lengths(GENES)), GALL)
GREAD <- unique(c(GALL, unlist(LIN, use.names = FALSE)))
r3 <- function(x) round(x, 3); sg <- function(d) d[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 4) else z)]
pboot <- function(x) { x <- x[is.finite(x)]; n <- length(x); min(1, 2 * min((1 + sum(x <= 0)) / (1 + n), (1 + sum(x >= 0)) / (1 + n))) }
wr <- function(d, f) { fwrite(sg(d), file.path(OUT, f)); cat("wrote", file.path(OUT, f), "\n") }

## ============================================================ centres, neighbours, labels
cc <- fread("output/39_source_clusters/cells.csv.gz")[fit == TRUE, .(cell_id, role, pair_id, cl, depth0, chemo_ct, region)]
ist <- fread("output/39_source_clusters/insitutype/cells_ist.csv.gz", select = c("cell_id", "ist"))
hs <- fread("output/29_bright_cells/source_cells.csv.gz", select = c("cell_id", "hrs_score"))
cc <- merge(merge(cc, ist, by = "cell_id", all.x = TRUE), hs, by = "cell_id", all.x = TRUE)
if (SMOKE) { keep <- sample(unique(cc$pair_id), 300); cc <- cc[pair_id %in% keep] }
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "fov_id", "x_slide_mm", "y_slide_mm", "Area.um2", "lineage", "is_defect", "tier_matched",
                        "nCount_RNA", "chemo_ct", "bx", "by_"))
nb <- reg[samp == "IB1" & tier_matched == TRUE & is_defect == FALSE]; rm(reg)
l19 <- fread("output/19_celltypes/all_cells_celltypes.csv.gz", select = c("cell_id", "samp", "celltype_cluster"))[samp == "IB1"]
nb <- merge(nb, l19[, .(cell_id, ct19 = celltype_cluster)], by = "cell_id", all.x = TRUE)
nb[, `:=`(x = x_slide_mm * 1000, y = y_slide_mm * 1000, r = sqrt(Area.um2 / pi), depth0 = nCount_RNA - chemo_ct,
          T16 = lineage == "T", typed16 = !lineage %in% c("ambiguous", "below_background", "all_markers_0"),
          T19 = !is.na(ct19) & ct19 == "T cell", typed19 = !is.na(ct19) & ct19 != "" & ct19 != NICHE,
          niche19 = !is.na(ct19) & ct19 == NICHE)]
## per 100 um bin: T share among typed cells and among all cells, both label sources
bins <- nb[, .(binT16_typed = sum(T16) / max(sum(typed16), 1), binT16_all = sum(T16) / .N,
               binT19_typed = sum(T19) / max(sum(typed19), 1), binT19_all = sum(T19) / .N), by = .(bx, by_)]
nb <- merge(nb, bins, by = c("bx", "by_"), all.x = TRUE)
cov <- nb[, .(cells = .N, T16 = mean(T16), typed16 = mean(typed16), T19 = mean(T19), typed19 = mean(typed19),
              niche19 = mean(ct19 %in% NICHE), unlabelled19 = mean(is.na(ct19) | ct19 == ""),
              T19_given_T16 = sum(T16 & T19) / sum(T16), T16_given_T19 = sum(T16 & T19) / sum(T19))]
cat("neighbour pool label coverage:\n"); print(cov)
wr(cov, "labelfree_pool_label_coverage.csv")

cen <- merge(cc, nb[, .(cell_id, fov_id, x, y, r, binT16_typed, binT16_all, binT19_typed, binT19_all)], by = "cell_id")
stopifnot(nrow(cen) == nrow(cc))
cat(sprintf("centres: %d sources, %d controls; neighbour pool %d cells\n", cen[role == "source", .N], cen[role == "control", .N], nrow(nb)))

## ============================================================ contacts (as 39f)
RMAX <- max(cen$r) + max(nb$r) + SLACK_UM
kn <- RANN::nn2(nb[, .(x, y)], cen[, .(x, y)], k = 100, searchtype = "radius", radius = RMAX)
stopifnot(all(rowSums(kn$nn.idx > 0) < 100))   # 39f used k = 40, which binds for a few dense centres
E <- rbindlist(lapply(seq_len(nrow(cen)), function(i) { j <- kn$nn.idx[i, ]; ok <- j > 0
  data.table(centre = cen$cell_id[i], nbr = nb$cell_id[j[ok]], d = kn$nn.dists[i, ok]) }))
E <- E[centre != nbr]
E <- merge(E, nb[, .(nbr = cell_id, r_n = r, T16, typed16, T19, typed19, niche19, depth0_n = depth0, fov_n = fov_id)], by = "nbr")
E <- merge(E, cen[, .(centre = cell_id, r_c = r, role, pair_id)], by = "centre")
E <- E[d <= r_c + r_n + SLACK_UM]
cat(sprintf("contacts: %d over %d distinct neighbours\n", nrow(E), uniqueN(E$nbr)))

## ============================================================ counts from the step-01 BPCells matrix
M <- open_matrix_dir(MAT)
need <- unique(c(E$nbr, cen$cell_id)); stopifnot(all(need %in% colnames(M)), all(GREAD %in% rownames(M)))
chk <- sample(need, min(300, length(need)))
cs <- colSums(as.matrix(M[, chk])); ref <- nb[match(chk, cell_id)]
cm <- colSums(as.matrix(M[c("CCL17", "CCL22"), chk]))
stopifnot(all(cs == ref$nCount_RNA), all(cm == ref$chemo_ct))
cat("BPCells counts match nCount_RNA and chemo_ct on", length(chk), "cells\n")
X <- as.matrix(M[GREAD, need]); X <- data.table(cell_id = colnames(X), t(X)); rm(M)
for (L in LNAMES) X[, (paste0("m_", L)) := rowSums(.SD), .SDcols = LIN[[L]]]
MCOL <- paste0("m_", LNAMES)

## ============================================================ Fix A: label-free marker mass
EN <- merge(E, X[, c("cell_id", MCOL), with = FALSE], by.x = "nbr", by.y = "cell_id")
stopifnot(nrow(EN) == nrow(E))
EN[, Tpos := m_T >= T_POS_MIN]; EN[, Bpos := m_B >= T_POS_MIN]
pc <- EN[, c(list(n_nb = .N, dep_nb = sum(as.numeric(depth0_n)), n_Tpos = sum(Tpos), n_Bpos = sum(Bpos), n_niche = sum(niche19)),
             lapply(.SD, function(z) sum(as.numeric(z)))), by = centre, .SDcols = MCOL]
cen <- merge(cen, pc, by.x = "cell_id", by.y = "centre", all.x = TRUE)
for (v in c("n_nb", "dep_nb", "n_Tpos", "n_Bpos", "n_niche", MCOL)) set(cen, which(is.na(cen[[v]])), v, 0)
for (L in LNAMES) cen[, (paste0("cp_", L)) := fifelse(dep_nb > 0, 1e4 * get(paste0("m_", L)) / dep_nb, NA_real_)]
fwrite(cen[, c("cell_id", "role", "pair_id", "fov_id", "chemo_ct", "n_nb", "dep_nb", "n_Tpos", "n_Bpos", "n_niche", MCOL), with = FALSE],
       file.path(OUT, "labelfree_centres.csv.gz"))

## paired table
sv <- c("n_nb", "dep_nb", "n_Tpos", "n_Bpos", "n_niche", MCOL)
P <- merge(cen[role == "source", c("pair_id", "fov_id", "chemo_ct", sv), with = FALSE],
           cen[role == "control", c("pair_id", sv), with = FALSE], by = "pair_id", suffixes = c("_s", "_c"))
P[, tier := cut(chemo_ct, c(19.5, 49.5, 99.5, Inf), labels = c("20-49", "50-99", "100+"))]
cat(sprintf("pairs: %d (%s)\n", nrow(P), paste(P[, .N, keyby = tier][, sprintf("%s %d", tier, N)], collapse = ", ")))

## all statistics of one weighted pair set; weights from the FOV bootstrap
statA <- function(D, w) {
  W <- sum(w); o <- c()
  for (L in LNAMES) {
    ms <- sum(w * D[[paste0("m_", L, "_s")]]); mc <- sum(w * D[[paste0("m_", L, "_c")]])
    ds <- sum(w * D$dep_nb_s); dc <- sum(w * D$dep_nb_c)
    o[paste0(L, "|mass_diff")] <- (ms - mc) / W
    o[paste0(L, "|mass_l2r")] <- log2(ms / mc)
    o[paste0(L, "|cp_l2r")] <- log2((ms / ds) / (mc / dc))
    o[paste0(L, "|cp_s")] <- 1e4 * ms / ds; o[paste0(L, "|cp_c")] <- 1e4 * mc / dc
    o[paste0(L, "|mass_s")] <- ms / W; o[paste0(L, "|mass_c")] <- mc / W
  }
  for (L in setdiff(LNAMES, "T")) {
    o[paste0("T_minus_", L, "|mass_l2r")] <- o[["T|mass_l2r"]] - o[[paste0(L, "|mass_l2r")]]
    o[paste0("T_minus_", L, "|cp_l2r")] <- o[["T|cp_l2r"]] - o[[paste0(L, "|cp_l2r")]]
  }
  o["contacts|diff"] <- sum(w * (D$n_nb_s - D$n_nb_c)) / W
  o["Tpos|diff"] <- sum(w * (D$n_Tpos_s - D$n_Tpos_c)) / W
  o["Bpos|diff"] <- sum(w * (D$n_Bpos_s - D$n_Bpos_c)) / W
  ## step-19 "Hodgkin chemokine niche" contacts: the cells step 19 declines to type, by construction near sources
  o["niche19|mean_s"] <- sum(w * D$n_niche_s) / W; o["niche19|mean_c"] <- sum(w * D$n_niche_c) / W
  o["niche19|diff"] <- o[["niche19|mean_s"]] - o[["niche19|mean_c"]]
  o["Tpos3|share_s"] <- sum(w * (D$n_Tpos_s >= 3)) / W; o["Tpos3|share_c"] <- sum(w * (D$n_Tpos_c >= 3)) / W
  o["Tpos3|diff"] <- o[["Tpos3|share_s"]] - o[["Tpos3|share_c"]]
  o
}
bootA <- function(D) {
  f <- unique(D$fov_id); o0 <- statA(D, rep(1, nrow(D)))
  B <- replicate(N_BOOT, statA(D, tabulate(match(sample(f, replace = TRUE), f), length(f))[match(D$fov_id, f)]))
  data.table(statkey = names(o0), est = o0, lo = apply(B, 1, quantile, .025, na.rm = TRUE), hi = apply(B, 1, quantile, .975, na.rm = TRUE),
             p_boot = apply(B, 1, pboot), pairs = nrow(D), fovs = length(f))
}
A <- rbindlist(c(list(cbind(tier = "all", bootA(P))), lapply(levels(P$tier), function(t) cbind(tier = t, bootA(P[tier == t])))))
A[, c("what", "stat") := tstrsplit(statkey, "|", fixed = TRUE)][, statkey := NULL]
## a p only means something for a contrast whose null is 0
A[!stat %in% c("mass_diff", "mass_l2r", "cp_l2r", "diff"), p_boot := NA_real_]
setcolorder(A, c("tier", "what", "stat"))
wr(A, "labelfree_mass_paired.csv")

## control-identity check. The pair holds the bin fixed, not the centre's lineage: a dim myeloid or B control
## sits among its own kind (homotypic clustering), which would make a source's neighbourhood look T-rich by
## comparison. Stratify the label-free contrast by the CONTROL's own step-16 lineage; a source-driven T excess
## should persist where the control is untyped or is itself T.
cl16 <- nb[, .(cell_id, lin = fcase(lineage %in% c("ambiguous", "below_background", "all_markers_0"), "untyped",
                                    lineage %in% c("T", "B", "myeloid", "fibro"), lineage, default = "other typed"))]
P <- merge(P, merge(cen[role == "control", .(pair_id, cell_id)], cl16, by = "cell_id")[, .(pair_id, ctrl_lin = lin)], by = "pair_id")
P <- merge(P, merge(cen[role == "source", .(pair_id, cell_id)], cl16, by = "cell_id")[, .(pair_id, src_lin = lin)], by = "pair_id")
AC <- rbindlist(lapply(c("untyped", "T", "B", "myeloid", "fibro", "other typed"), function(g) {
  D <- P[ctrl_lin == g]; if (nrow(D) < 30) return(NULL); cbind(control_lineage = g, bootA(D)) }))
AC[, c("what", "stat") := tstrsplit(statkey, "|", fixed = TRUE)][, statkey := NULL]
AC <- AC[stat == "cp_l2r" & what %in% c("T", "B", "myeloid", "fibro", "T_minus_B", "T_minus_myeloid")]
setcolorder(AC, c("control_lineage", "what", "stat"))
wr(AC, "labelfree_by_control_lineage.csv")
wr(P[, .N, by = .(src_lin, ctrl_lin)][order(-N)], "labelfree_pair_lineages.csv")
cat("\nlabel-free T cp10k log2(source/control) by the CONTROL's own lineage:\n")
print(AC[what %in% c("T", "T_minus_B"), .(control_lineage, what, pairs, est = r3(est), lo = r3(lo), hi = r3(hi), p_boot)])

## the verdict table: per tier, T's log2 ratio, each yardstick's, and T minus yardstick
V <- A[stat == "cp_l2r" & what %in% c("T", "B", "myeloid", "T_minus_B", "T_minus_myeloid")]
V <- dcast(V, tier ~ what, value.var = c("est", "lo", "hi", "p_boot"))
## Wording is deliberate: a shift in marker SHARE says T cells are over-represented in contact, not that a
## ring exists. The yardsticks can also FALL for a reason unrelated to the source -- a control is an ordinary
## lineage cell and leaks its own markers into its neighbours -- so T's own interval is the primary read and
## "T minus yardstick" is an upper-side contrast.
V[, verdict := fifelse(lo_T > 0 & lo_T_minus_B > 0 & lo_T_minus_myeloid > 0, "T-marker share rises, yardsticks do not: T enrichment in contact, not leakage",
               fifelse(lo_T > 0, "T-marker share rises, but no more than the yardsticks: not distinguishable from leakage",
                       "T-marker excess not resolved at this number of pairs"))]
wr(V, "labelfree_verdict.csv"); print(V[, .(tier, est_T = r3(est_T), est_B = r3(est_B), est_myeloid = r3(est_myeloid),
                                          T_minus_B = r3(est_T_minus_B), T_minus_myeloid = r3(est_T_minus_myeloid), verdict)])
print(A[what %in% c("contacts", "Tpos", "Bpos", "Tpos3", "niche19"), .(tier, what, stat, est = r3(est), lo = r3(lo), hi = r3(hi), p_boot = signif(p_boot, 2))])

## ============================================================ Fix B: label arms with consistent expectations
## (39f arm re-done with the fixed expectation, then the step-19 arm)
cen_arm <- function(arm) {
  Tc <- paste0("T", arm); Yc <- paste0("typed", arm)
  ct <- E[, .(n_T = sum(get(Tc)), n_typed = sum(get(Yc)), n_all = .N), by = centre]
  d <- merge(cen[, .(cell_id, role, pair_id, fov_id, chemo_ct, depth0, cl, ist, hrs_score, region,
                     bT_typed = get(paste0("binT", arm, "_typed")), bT_all = get(paste0("binT", arm, "_all")))],
             ct, by.x = "cell_id", by.y = "centre", all.x = TRUE)
  for (v in c("n_T", "n_typed", "n_all")) set(d, which(is.na(d[[v]])), v, 0L)
  d[, `:=`(ex_typed = n_T - n_typed * bT_typed, ex_all = n_T - n_all * bT_all)]
  d
}
ARMS <- c(argmax16 = "16", step19 = "19")
q1a_all <- q1t_all <- q1b_all <- q2_all <- bal_all <- list()
for (an in names(ARMS)) {
  arm <- ARMS[[an]]; d <- cen_arm(arm)
  pr <- merge(d[role == "source", .(pair_id, fov_id, chemo_ct, T_s = n_T, ty_s = n_typed, al_s = n_all, et_s = ex_typed, ea_s = ex_all)],
              d[role == "control", .(pair_id, T_c = n_T, ty_c = n_typed, al_c = n_all, et_c = ex_typed, ea_c = ex_all)], by = "pair_id")
  pr[, tier := cut(chemo_ct, c(19.5, 49.5, 99.5, Inf), labels = c("20-49", "50-99", "100+"))]
  ms <- list(T = c("T_s", "T_c"), typed = c("ty_s", "ty_c"), all = c("al_s", "al_c"), ex_typed = c("et_s", "et_c"), ex_all = c("ea_s", "ea_c"))
  lab <- c(T = "T contacts per centre", typed = "typed contacts per centre", all = "all contacts per centre",
           ex_typed = "T contacts above expectation (typed x bin T/typed)", ex_all = "T contacts above expectation (all x bin T/all)")
  st <- function(D, w) unlist(lapply(ms, function(m) sum(w * (D[[m[1]]] - D[[m[2]]])) / sum(w)))
  bt <- function(D) { f <- unique(D$fov_id)
    replicate(N_BOOT, st(D, tabulate(match(sample(f, replace = TRUE), f), length(f))[match(D$fov_id, f)])) }
  B <- bt(pr)
  q1a <- data.table(arm = an, measure = lab[names(ms)],
                    source_mean = sapply(ms, function(m) mean(pr[[m[1]]])), control_mean = sapply(ms, function(m) mean(pr[[m[2]]])),
                    diff = st(pr, rep(1, nrow(pr))), lo = apply(B, 1, quantile, .025), hi = apply(B, 1, quantile, .975),
                    p_boot = apply(B, 1, pboot), pairs = nrow(pr),
                    share_3plus_T_source = mean(pr$T_s >= 3), share_3plus_T_control = mean(pr$T_c >= 3))
  q1t <- pr[, .(arm = an, pairs = .N, T_source = mean(T_s), T_control = mean(T_c), T_diff = mean(T_s - T_c),
                ex_typed_source = mean(et_s), ex_typed_control = mean(et_c), ex_typed_diff = mean(et_s - et_c),
                ex_all_diff = mean(ea_s - ea_c), share3_source = mean(T_s >= 3), share3_control = mean(T_c >= 3)), keyby = tier]
  ## Q1b among sources
  S <- d[role == "source"]
  S[, `:=`(in_d = ist == "d", in_c7 = cl == 7L, ldepth = log(depth0), lchemo = log(chemo_ct), hot = region == "cHL_hotspot")]
  q1b <- rbindlist(lapply(c("in_d", "in_c7"), function(v) {
    m <- glm(as.formula(sprintf("%s ~ n_T + n_all + ldepth + lchemo + bT_typed + hot", v)), binomial, S); s <- summary(m)$coefficients
    data.table(arm = an, outcome = v, term = "n_T (per T contact)", odds_ratio = exp(s["n_T", 1]), p = s["n_T", 4], n = nobs(m)) }))
  m3 <- summary(lm(hrs_score ~ n_T + n_all + ldepth + lchemo + bT_typed + hot, S))$coefficients
  q1b <- rbind(q1b, data.table(arm = an, outcome = "hrs_score (step 29)", term = "n_T (per T contact)", estimate = m3["n_T", 1],
                               p = m3["n_T", 4], n = S[!is.na(hrs_score), .N]), fill = TRUE)
  q1b <- rbind(q1b, S[, .(arm = an, outcome = "share of sources in d", term = c("0 T contacts", "1-2", "3+"),
                          estimate = c(mean(in_d[n_T == 0]), mean(in_d[n_T %in% 1:2]), mean(in_d[n_T >= 3])),
                          n = c(sum(n_T == 0), sum(n_T %in% 1:2), sum(n_T >= 3)))], fill = TRUE)
  ## Q2: T cells (this arm's call) touching a source only vs a control only
  Ts <- E[get(paste0("T", arm)) == TRUE]
  side <- Ts[, .(touches_source = any(role == "source"), touches_control = any(role == "control"), fov_id = fov_n[1], depth0 = depth0_n[1]), by = nbr]
  side <- side[xor(touches_source, touches_control)][, grp := fifelse(touches_source, "touches source", "touches control")]
  Tx <- merge(side[, .(cell_id = nbr, grp, fov_id, depth0)], X[, c("cell_id", GALL), with = FALSE], by = "cell_id")
  Tx[, dq := cut(depth0, unique(quantile(depth0, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)]
  rf <- Tx[grp == "touches control", c(list(dep = sum(as.numeric(depth0))), lapply(.SD, function(z) sum(as.numeric(z)))), by = dq, .SDcols = GALL]
  rate <- as.matrix(rf[, ..GALL]) / rf$dep; rownames(rate) <- rf$dq
  tg <- Tx[grp == "touches source" & as.character(dq) %in% rownames(rate)]; tf <- unique(tg$fov_id)
  oe <- function(w) { o <- colSums(as.matrix(tg[, ..GALL]) * w); e <- colSums(rate[as.character(tg$dq), , drop = FALSE] * tg$depth0 * w)
    log2((o + 0.5) / (e + 0.5)) }
  o0 <- oe(rep(1, nrow(tg)))
  BB <- replicate(N_BOOT, oe(tabulate(match(sample(tf, replace = TRUE), tf), length(tf))[match(tg$fov_id, tf)]))
  sx <- merge(cen[role == "source", .(cell_id, depth0)], X[, c("cell_id", GALL), with = FALSE], by = "cell_id")
  cp <- function(dd) 1e4 * colSums(as.matrix(dd[, ..GALL])) / sum(as.numeric(dd$depth0))
  lv <- cp(sx) / pmax(cp(Tx[grp == "touches control"]), 1e-3)
  q2 <- data.table(arm = an, gene = GALL, set = GSET[GALL], T_touching_source = nrow(tg), T_touching_control = Tx[grp == "touches control", .N],
                   ratio = 2^o0, lo = 2^apply(BB, 1, quantile, .025), hi = 2^apply(BB, 1, quantile, .975), p_boot = apply(BB, 1, pboot),
                   source_vs_T_level = lv[GALL])
  q2[, q := p.adjust(p_boot, "BH")]
  q2[, reading := fifelse(q >= 0.05, "no difference",
                  fifelse(source_vs_T_level >= 0.5, "raised, but sources carry it: spill-over possible",
                  fifelse(ratio > 1, "raised, T-intrinsic", "lowered")))]
  bal <- Tx[, .(arm = an, cells = .N, CD3_any = mean(CD3D + CD3E > 0), CD4_pos = mean(CD4 > 0), CD8_pos = mean(CD8A + CD8B > 0),
                PD1_pos = mean(PDCD1 > 0), CD40LG_pos = mean(CD40LG > 0), CCR4_pos = mean(CCR4 > 0), depth_med = as.numeric(median(depth0))), by = grp]
  q1a_all[[an]] <- q1a; q1t_all[[an]] <- q1t; q1b_all[[an]] <- q1b; q2_all[[an]] <- q2; bal_all[[an]] <- bal
  cat(sprintf("\n==== arm %s\n", an)); print(q1a[, .(measure, source_mean = r3(source_mean), control_mean = r3(control_mean),
                                                   diff = r3(diff), lo = r3(lo), hi = r3(hi))]); print(q1t); print(q1b); print(bal)
  print(q2[, .(gene, set, ratio = r3(ratio), lo = r3(lo), hi = r3(hi), q = signif(q, 2), source_vs_T_level = r3(source_vs_T_level), reading)])
}
wr(rbindlist(q1a_all), "arms_q1a_source_vs_control.csv"); wr(rbindlist(q1t_all), "arms_q1a_by_tier.csv")
wr(rbindlist(q1b_all, fill = TRUE), "arms_q1b_contacts_vs_hrs_likeness.csv"); wr(rbindlist(q2_all), "arms_q2_contacting_T_cells.csv")
wr(rbindlist(bal_all), "arms_q2_detection_shares.csv")

## ============================================================ figure: label-free log2(source / control) per lineage
pf <- A[stat == "cp_l2r" & what %in% LNAMES][, `:=`(what = factor(what, levels = rev(LNAMES)), tier = factor(tier, levels = c("all", "20-49", "50-99", "100+")))]
p <- ggplot(pf, aes(est, what, colour = what == "T")) + geom_vline(xintercept = 0, colour = "#c3c2b7") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = .3) + facet_wrap(~ tier, nrow = 1) +
  scale_colour_manual(values = c(`TRUE` = "#d6402a", `FALSE` = "#5a5a5a"), guide = "none") +
  labs(x = "log2( marker cp10k over all touching polygons: source ÷ its matched control )", y = "lineage marker set (step-01 coarse)",
       title = "Label-free contact test: do sources' neighbours carry more T-marker RNA than other lineages' RNA?",
       subtitle = "Every touching polygon counted, typed or not. 95% FOV-bootstrap intervals. Brightness tier = source CCL17+CCL22 counts.") +
  theme_minimal(base_size = 10)
ggsave(file.path(OUT, "labelfree_lineage_mass.png"), p, width = 10, height = 3.8, dpi = 150, bg = "white")
cat("wrote", OUT, "\n")
