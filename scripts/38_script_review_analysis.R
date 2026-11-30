## Step 38: what the pathologist review (round 1, full217 bundle) says.
##
##   run from the DATA folder (cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2):
##   sbatch scripts/sbatch/... -- see scripts/sbatch/38_submit.sh, which runs the ingest,
##   this script and the report render as one chain.
##
## Inputs
##   $REVIEW_OUT/answers_latest.csv, records_all.csv   ingest_reviews.R (unblinded answers)
##   output/35_giant_cells/cells_{IB1,RB1}.csv.gz      per-cell vendor nuclear metrics + genes,
##                                                     whole population (controls included)
##   output/29_bright_cells/source_cells.csv.gz        region / hotspot for sources (>= 10)
##   output/35_giant_cells/polygon_assignments.csv.gz  composite membership (step 35)
##   output/36_molecule_dip/composite_class.csv        one-cloud / separate (step 36)
##   output/31_radial_cd45/cell_order.csv              CD45 shape cluster (step 31)
##   output/34_nuclear_size/nuclei_in_polygon.csv      image DNA in polygon (step 34)
##   pathology_review_app/output/full/tiles/           the tiles the reader saw (gallery)
##
## Writes output/38_pathology_review/*.csv and output/38_summary/fig_small/*.png.
## The questions are the four pre-declared in step 35's report (section 8): brightness trend,
## RNA score beyond brightness, candidates vs matched controls, IB1 vs RB1 -- plus the depth
## confound found on first reading (2026-11-28) and the links to steps 31-36.
## Inadequate tiles are missing NOT at random (they are the brighter cells), so every rate is
## also given as the two bounds that inadequate-as-never / inadequate-as-always would produce.
suppressPackageStartupMessages({ library(data.table); library(MASS); library(jpeg); library(png) })
setDTthreads(1)
args  <- commandArgs(TRUE)
RV    <- Sys.getenv("REVIEW_OUT", "output/38_pathology_review/ingest")
OUT   <- "output/38_pathology_review"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FIG   <- "output/38_summary/fig_small"; dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
TILES <- "pathology_review_app/output/full/tiles"
set.seed(38)
NB <- 2000
med <- function(x) as.numeric(stats::median(x, na.rm = TRUE))
qn  <- function(x, p) as.numeric(stats::quantile(x, p, na.rm = TRUE))
w  <- function(d, f) { fwrite(d, file.path(OUT, f)); invisible(d) }
wilson <- function(k, n, z = 1.96) { if (!n) return(c(NA_real_, NA_real_)); p <- k / n; d <- 1 + z^2 / n
  c((p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d,
    (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d) }
## FOV cluster bootstrap of a difference in a statistic between two groups
fov_boot <- function(d, stat, grp, val, a, b) {
  f <- unique(d$fov_id)
  bs <- replicate(NB, { s <- sample(f, replace = TRUE)
    dd <- d[data.table(fov_id = s), on = "fov_id", allow.cartesian = TRUE]
    x <- dd[get(grp) == a][[val]]; y <- dd[get(grp) == b][[val]]
    if (length(x) && length(y)) stat(x) - stat(y) else NA_real_ })
  quantile(bs, c(0.025, 0.975), na.rm = TRUE)
}
CHK <- c("single_cell", "large_cell", "multinuc", "nucleolus", "pale_chrom", "cd45_dim", "rosette")
MID <- c("large_cell", "multinuc", "nucleolus", "pale_chrom", "cd45_dim")

## ---- answers --------------------------------------------------------------------------
CC <- list(character = c("item_id", "session_started", "adequate", CHK, "repeat_of", "matched_to", "flag", "notes"))
lat <- fread(file.path(RV, "answers_latest.csv"), colClasses = CC)
rec <- fread(file.path(RV, "records_all.csv"), colClasses = CC)
for (k in c("adequate", CHK, "repeat_of", "matched_to", "flag", "notes"))
  for (d in list(lat, rec)) if (k %in% names(d)) set(d, which(is.na(d[[k]])), k, "")
stopifnot(uniqueN(lat$reader) == 1)          # one reader so far; the report is written for one
lat[, sess := factor(substr(session_started, 1, 10))]
lat[, tier := fcase(kind == "control", "control",
                    stratum %like% "high", ">= 100", stratum %like% "medium|50-99", "50-99",
                    default = "10-49")]
lat[, sel := fcase(kind == "control", "control", stratum %like% "hrs", "top score", default = "random")]
lat[, ade := adequate == "yes"]
lat[, hi := hrs_confidence >= 4]
o <- lat[repeat_of == ""]                    # originals; repeats only feed agreement
cat(sprintf("%d items, %d originals, %d adequate\n", nrow(lat), nrow(o), o[ade == TRUE, .N]))

## ---- 1. verification of the return ---------------------------------------------------
ver <- data.table(check = c(
  "items answered", "records per item (latest revision only)", "revisions > 1",
  "inadequate items with any checklist answer", "adequate items with a blank checklist item",
  "adequate items without a score", "flags raised", "notes written", "sessions",
  "median seconds per item", "items under 5 s that were not inadequate"),
  value = c(
    sprintf("%d of %d", uniqueN(rec$item_id), nrow(lat)),
    as.character(max(rec[, .N, by = item_id]$N)),
    as.character(rec[revision > 1, .N]),
    as.character(sum(!lat$ade & rowSums(as.matrix(lat[, ..CHK]) != "") > 0)),
    as.character(sum(lat$ade & rowSums(as.matrix(lat[, ..CHK]) == "") > 0)),
    as.character(lat[ade == TRUE & is.na(hrs_confidence), .N]),
    as.character(lat[flag != "no" & flag != "", .N]),
    as.character(lat[notes != "", .N]),
    paste(sprintf("%s (%d items)", levels(lat$sess), as.integer(table(lat$sess))), collapse = "; "),
    as.character(med(lat$view_seconds)),
    as.character(lat[view_seconds < 5 & ade == TRUE, .N])))
w(ver, "verification.csv")

## ---- 2. per-cell covariates: vendor nuclear metrics, genes, defect, composites ---------
GENES <- c("IL13", "BATF3", "TNFRSF8", "IRF4", "LTA", "CCR7", "CD40", "CD83", "LAMP3", "IDO1", "CD274",
           "PDCD1LG2", "CD3E", "CD3D", "CD79A", "MS4A1", "LYZ", "CD68", "FUT4")
ids <- unique(lat$cell_id)
pc <- rbindlist(lapply(c("IB1", "RB1"), function(s) {
  f <- sprintf("output/35_giant_cells/cells_%s.csv.gz", s)
  h <- names(fread(f, nrows = 0))
  d <- fread(f, select = intersect(c("cell_id", "Area", "NucArea", "Mean.DAPI", "is_defect", "nCount_RNA", GENES), h))
  ## within-sample DAPI percentile: IB1 and RB1 stain differently (CLAUDE.md step 34)
  d[, dapi_pct := frank(Mean.DAPI, na.last = "keep") / sum(!is.na(Mean.DAPI))]
  d[cell_id %in% ids]
}), fill = TRUE)
cat("per-cell rows matched:", nrow(pc), "of", length(ids), "\n")
src <- fread("output/29_bright_cells/source_cells.csv.gz", select = c("cell_id", "region", "hot"))[cell_id %in% ids]
pa <- fread("output/35_giant_cells/polygon_assignments.csv.gz")
pa <- pa[thr == 10 & cell_id %in% ids]
csize <- fread("output/35_giant_cells/polygon_assignments.csv.gz")[thr == 10, .(comp_n = .N), by = .(samp, fov, comp)]
pa <- merge(pa, csize, by = c("samp", "fov", "comp"), all.x = TRUE)
## step 36 ran on IB1 only (its molecules come from step 29's IB1 transcript file), and its table
## carries no sample column, so the join is IB1-only to avoid colliding RB1 fov/composite ids
cc <- fread("output/36_molecule_dip/composite_class.csv")[thr == 10 & partition == "comp", .(samp = "IB1", fov, comp = cid, cloud = class)]
pa <- merge(pa, cc, by = c("samp", "fov", "comp"), all.x = TRUE)
pa[, cloud := fifelse(comp_n == 1, "single polygon", fifelse(is.na(cloud), "unclassified", cloud))]
pa[samp == "RB1" & comp_n > 1, cloud := NA_character_]
s31 <- fread("output/31_radial_cd45/cell_order.csv")[, .(cell_id, cd45_cls = cls)]
s34 <- fread("output/34_nuclear_size/nuclei_in_polygon.csv")[ok == "True" | ok == TRUE,
         .(cell_id, pale_frac, pale_cv, has_nucleus, dna_centroid)]
cov <- Reduce(function(a, b) merge(a, b, by = "cell_id", all.x = TRUE),
              list(data.table(cell_id = ids), pc, src, pa[, .(cell_id, comp_n, cloud, orphan)], s31, s34))
lat <- merge(lat, cov, by = "cell_id", all.x = TRUE)
o <- lat[repeat_of == ""]
a <- o[ade == TRUE]
w(lat[, c("item_id", "cell_id", "samp", "kind", "stratum", "tier", "sel", "sess", "seq", "adequate", CHK,
          "hrs_confidence", "view_seconds", "chemo", "hrs_score", "depth0", "Area.um2", "fov_id", "matched_to",
          "repeat_of", setdiff(names(cov), "cell_id")), with = FALSE], "review_cells.csv")
cat("overlap: step-31 cls", a[!is.na(cd45_cls), .N], "| step-34 polygon", a[!is.na(pale_frac), .N],
    "| step-35 composite", a[!is.na(comp_n), .N], "\n")

## ---- 3. adequacy -------------------------------------------------------------------------
ad_tab <- o[, { ci <- wilson(sum(ade), .N); .(n = .N, adequate = sum(ade), rate = mean(ade), lo = ci[1], hi = ci[2],
              median_chemo = med(chemo), median_depth = med(depth0)) }, by = .(samp, kind, tier, sel, stratum)]
setorder(ad_tab, samp, kind, tier, sel)
w(ad_tab, "adequacy_by_stratum.csv")
## what predicts an inadequate tile; candidates only, both samples (controls are ~all adequate)
cm <- o[kind == "candidate"]
cm[, defect_known := !is.na(is_defect)]
fit_ad <- glm(!ade ~ samp + log(chemo) + log(depth0) + log(Area.um2), data = cm, family = binomial)
ad_mod <- data.table(term = names(coef(fit_ad)), odds_ratio = exp(coef(fit_ad)),
                     lo = exp(confint.default(fit_ad)[, 1]), hi = exp(confint.default(fit_ad)[, 2]),
                     p = summary(fit_ad)$coefficients[, 4])[term != "(Intercept)"]
w(ad_mod, "adequacy_model.csv")
w(o[, .(n = .N, inadequate = sum(!ade)), by = .(samp, defect = is_defect)], "adequacy_by_defect.csv")

## ---- 4. scores by stratum, with bounds for the missing tiles ------------------------------
sc_tab <- o[, { k <- sum(hi & ade, na.rm = TRUE); m <- sum(ade); ci <- wilson(k, m)
  .(n = .N, adequate = m, ge4 = k, rate_ge4 = if (m) k / m else NA_real_, lo = ci[1], hi = ci[2],
    mean_score = mean(hrs_confidence, na.rm = TRUE),
    bound_low = k / .N, bound_high = (k + sum(!ade)) / .N) }, by = .(samp, kind, tier, sel, stratum)]
setorder(sc_tab, samp, kind, tier, sel)
w(sc_tab, "score_by_stratum.csv")
w(a[, .N, by = .(samp, kind, hrs_confidence)][order(samp, kind, hrs_confidence)], "score_distribution.csv")

## ---- 5. the four pre-declared comparisons ---------------------------------------------
cmp <- list()
add <- function(...) cmp[[length(cmp) + 1]] <<- data.table(...)
## (1) brightness, random draws only (the top-score strata describe tails, not tiers)
r <- a[samp == "IB1" & sel == "random"]
r[, tier_n := match(tier, c("10-49", "50-99", ">= 100"))]
ct <- cor.test(r$hrs_confidence, r$tier_n, method = "spearman", exact = FALSE)
add(question = "1. brightness (IB1 random draws)", contrast = "score vs tier (10-49 < 50-99 < >= 100)",
    n = nrow(r), estimate = unname(ct$estimate), lo = NA, hi = NA, p = ct$p.value, unit = "Spearman rho")
## (2) top RNA score vs random within tier, tier as stratum; then with depth
t2 <- a[samp == "IB1" & kind == "candidate"]
f2 <- lm(hrs_confidence ~ (sel == "top score") + tier, t2)
f2d <- lm(hrs_confidence ~ (sel == "top score") + tier + log(depth0), t2)
for (ff in list(list(f2, "top score vs random, within tier"), list(f2d, "top score vs random, within tier, + depth"))) {
  cf <- summary(ff[[1]])$coefficients[2, ]; ci <- confint(ff[[1]])[2, ]
  add(question = "2. RNA score beyond brightness (IB1)", contrast = ff[[2]], n = nrow(t2),
      estimate = cf[1], lo = ci[1], hi = ci[2], p = cf[4], unit = "score points") }
## (3) candidates vs matched controls
for (s in c("IB1", "RB1")) {
  d <- a[samp == s]
  if (d[kind == "candidate", .N] < 3) next
  wt <- wilcox.test(hrs_confidence ~ kind, d, exact = FALSE)
  ci <- fov_boot(d, mean, "kind", "hrs_confidence", "candidate", "control")
  add(question = sprintf("3. candidates vs controls (%s)", s), contrast = "mean score, unpaired (FOV bootstrap CI)",
      n = nrow(d), estimate = d[kind == "candidate", mean(hrs_confidence)] - d[kind == "control", mean(hrs_confidence)],
      lo = ci[1], hi = ci[2], p = wt$p.value, unit = "score points")
  ci <- fov_boot(d, function(x) mean(x >= 4), "kind", "hrs_confidence", "candidate", "control")
  ft <- fisher.test(table(d$kind, d$hi))
  add(question = sprintf("3. candidates vs controls (%s)", s), contrast = "share scored >= 4 (FOV bootstrap CI)",
      n = nrow(d), estimate = d[kind == "candidate", mean(hi)] - d[kind == "control", mean(hi)],
      lo = ci[1], hi = ci[2], p = ft$p.value, unit = "difference in proportion")
}
ctl <- o[kind == "control" & matched_to != "", .(samp, cand = matched_to, ctl = cell_id, ade_c = ade, s_c = hrs_confidence,
                                                 depth_c = depth0, area_c = Area.um2)]
cnd <- o[kind == "candidate", .(cand = cell_id, stratum, tier, sel, ade_k = ade, s_k = hrs_confidence, depth_k = depth0,
                                area_k = Area.um2)]
pairs <- merge(ctl, cnd, by = "cand")
w(pairs, "matched_pairs.csv")
pb <- pairs[ade_c & ade_k]
for (s in unique(pb$samp)) { d <- pb[samp == s]
  if (nrow(d) < 4) next
  wt <- wilcox.test(d$s_k, d$s_c, paired = TRUE, exact = FALSE)
  bs <- replicate(NB, { i <- sample(nrow(d), replace = TRUE); mean(d$s_k[i] - d$s_c[i]) })
  add(question = sprintf("3. candidates vs controls (%s)", s),
      contrast = sprintf("matched pairs, both adequate (cand higher %d / tie %d / ctl higher %d)",
                         sum(d$s_k > d$s_c), sum(d$s_k == d$s_c), sum(d$s_k < d$s_c)),
      n = nrow(d), estimate = mean(d$s_k - d$s_c), lo = quantile(bs, .025), hi = quantile(bs, .975),
      p = wt$p.value, unit = "score points") }
f3 <- lm(hrs_confidence ~ kind + log(depth0) + log(Area.um2), a[samp == "IB1"])
cf <- summary(f3)$coefficients["kindcontrol", ]; ci <- confint(f3)["kindcontrol", ]
add(question = "3. candidates vs controls (IB1)", contrast = "control minus candidate, + depth + area (lm)",
    n = nrow(a[samp == "IB1"]), estimate = cf[1], lo = ci[1], hi = ci[2], p = cf[4], unit = "score points")
## ordinal check of the same model: the 1-5 scale is not interval
f3o <- polr(factor(hrs_confidence, ordered = TRUE) ~ kind + log(depth0) + log(Area.um2), a[samp == "IB1"], Hess = TRUE)
z <- coef(summary(f3o))["kindcontrol", ]
add(question = "3. candidates vs controls (IB1)", contrast = "control vs candidate, + depth + area (proportional odds)",
    n = nrow(a[samp == "IB1"]), estimate = exp(z[1]), lo = exp(z[1] - 1.96 * z[2]), hi = exp(z[1] + 1.96 * z[2]),
    p = 2 * pnorm(-abs(z[3])), unit = "odds ratio")
## (4) IB1 vs RB1: candidates (RB1 nearly all inadequate) and controls
for (k in c("candidate", "control")) { d <- a[kind == k]
  ft <- fisher.test(table(d$samp, d$hi))
  add(question = "4. IB1 vs RB1", contrast = sprintf("%ss, share scored >= 4 (IB1 %d/%d, RB1 %d/%d)", k,
      d[samp == "IB1", sum(hi)], d[samp == "IB1", .N], d[samp == "RB1", sum(hi)], d[samp == "RB1", .N]),
      n = nrow(d), estimate = d[samp == "IB1", mean(hi)] - d[samp == "RB1", mean(hi)], lo = NA, hi = NA,
      p = ft$p.value, unit = "difference in proportion") }
cmp <- rbindlist(cmp, fill = TRUE)
w(cmp, "comparisons.csv")

## ---- 6. depth ------------------------------------------------------------------------
dep <- a[samp == "IB1"]
dep[, depth_tertile := cut(depth0, quantile(depth0, 0:3 / 3), include.lowest = TRUE, dig.lab = 5)]
w(dep[, .(n = .N, mean_score = mean(hrs_confidence), ge4 = mean(hi)), by = .(depth_tertile, kind)][order(depth_tertile, kind)],
  "score_by_depth_tertile.csv")
dc <- a[samp == "IB1" & kind == "candidate"]
uni <- rbindlist(lapply(c("depth0", "chemo", "hrs_score", "Area.um2", "NucArea", "dapi_pct", "nCount_RNA"), function(v) {
  x <- dc[[v]]; ok <- !is.na(x)
  ct <- cor.test(dc$hrs_confidence[ok], x[ok], method = "spearman", exact = FALSE)
  data.table(variable = v, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value) }))
w(uni, "candidate_score_correlates.csv")
mods <- list(
  "score ~ depth" = hrs_confidence ~ log(depth0),
  "score ~ depth + hrs_score + chemo" = hrs_confidence ~ log(depth0) + hrs_score + log(chemo),
  "score ~ depth + hrs_score + chemo + area" = hrs_confidence ~ log(depth0) + hrs_score + log(chemo) + log(Area.um2),
  "score ~ hrs_score + chemo (no depth)" = hrs_confidence ~ hrs_score + log(chemo))
dm <- rbindlist(lapply(names(mods), function(m) { f <- lm(mods[[m]], dc); cf <- summary(f)$coefficients
  data.table(model = m, n = nobs(f), r2 = summary(f)$r.squared, term = rownames(cf), estimate = cf[, 1], se = cf[, 2], p = cf[, 4]) }))
w(dm, "candidate_depth_models.csv")
## Is depth just cell size? If so it should raise the score in controls too. Test the
## depth x kind interaction, and set depth beside vendor nuclear area within each group.
fi <- lm(hrs_confidence ~ kind * log(depth0) + log(Area.um2), a[samp == "IB1"])
cf <- summary(fi)$coefficients
w(data.table(term = rownames(cf), estimate = cf[, 1], se = cf[, 2], p = cf[, 4]), "depth_interaction.csv")
w(rbindlist(lapply(c("candidate", "control"), function(k) { x <- a[samp == "IB1" & kind == k]
  sp <- function(v) { ok <- !is.na(x[[v]]); ct <- cor.test(x$hrs_confidence[ok], x[[v]][ok], method = "spearman", exact = FALSE)
    c(unname(ct$estimate), ct$p.value, sum(ok)) }
  rbindlist(lapply(c("depth0", "NucArea", "Area.um2", "dapi_pct"), function(v) { r <- sp(v)
    data.table(kind = k, variable = v, n = r[3], rho = r[1], p = r[2]) }))[,
    slope_per_log_depth := coef(lm(hrs_confidence ~ log(depth0), x))[2]] })), "depth_vs_size_by_kind.csv")
## How much rests on the shallowest candidates? The fitted line on log depth is visually
## anchored by the few candidates under ~600 counts, all scored 1. Refit every depth result
## with the k shallowest IB1 candidates removed (their controls stay: they are not shallow).
dsens <- rbindlist(lapply(c(0L, 2L, 3L, 5L), function(k) {
  drop <- head(dc[order(depth0)]$cell_id, k)
  cc <- dc[!cell_id %in% drop]; aa <- a[samp == "IB1" & !cell_id %in% drop]
  ct <- cor.test(cc$hrs_confidence, log(cc$depth0), method = "spearman", exact = FALSE)
  m3 <- summary(lm(mods[["score ~ depth + hrs_score + chemo"]], cc))$coefficients
  mi <- summary(lm(hrs_confidence ~ kind * log(depth0) + log(Area.um2), aa))$coefficients
  mk <- summary(lm(hrs_confidence ~ kind + log(depth0) + log(Area.um2), aa))$coefficients
  data.table(dropped = k, max_depth_dropped = if (k) max(dc[cell_id %in% drop]$depth0) else NA_real_,
             n_candidates = nrow(cc), rho = unname(ct$estimate), rho_p = ct$p.value,
             slope = unname(coef(lm(hrs_confidence ~ log(depth0), cc))[2]),
             p_depth_m3 = m3["log(depth0)", 4], p_hrs_score_m3 = m3["hrs_score", 4], p_chemo_m3 = m3["log(chemo)", 4],
             interaction = mi["kindcontrol:log(depth0)", 1], interaction_p = mi["kindcontrol:log(depth0)", 4],
             control_effect = mk["kindcontrol", 1], control_p = mk["kindcontrol", 4]) }))
w(dsens, "depth_sensitivity.csv")
w(a[samp == "IB1", .(n = .N, mean_score = mean(hrs_confidence), ge4 = mean(hi), median_area = med(Area.um2)),
    by = .(kind, depth_bin = cut(depth0, c(0, 600, 1000, 1500, 2500, Inf), dig.lab = 6))][order(kind, depth_bin)],
  "score_by_depth_bin.csv")
## How unusual are the reviewed cells? Controls were matched to candidates on area (+/-10%) and
## depth0 (+/-15%), so they inherit the candidates' size: set both against the population they
## were drawn from (matched tier, defect-free, chemo < 10). Quoted in the reader summary.
popr <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
              select = c("samp", "is_defect", "tier_matched", "Area.um2", "nCount_RNA", "chemo_ct"))[
  tier_matched == TRUE & is_defect == FALSE & chemo_ct < 10][, depth0 := nCount_RNA - chemo_ct]
w(rbindlist(lapply(unique(o$samp), function(s) { P <- popr[samp == s]; ea <- ecdf(P$Area.um2); ed <- ecdf(P$depth0)
  rbind(data.table(samp = s, group = "typical cell (chemo < 10)", n = nrow(P), area_med = med(P$Area.um2), depth0_med = med(P$depth0),
                   area_pctl_med = 0.5, depth0_pctl_med = 0.5),
        o[samp == s, .(samp = s, group = kind[1], n = .N, area_med = med(Area.um2), depth0_med = med(depth0),
                       area_pctl_med = median(ea(Area.um2)), depth0_pctl_med = median(ed(depth0))), by = kind][, kind := NULL]) })),
  "size_reference.csv")
## A control's partner may be a candidate that never reached the bundle (dropped at build time,
## e.g. overlapping windows): count only partners that were reviewed.
cand_ids <- o[kind == "candidate", cell_id]
w(o[kind == "control" & matched_to != "", .(controls = .N, controls_partner_reviewed = sum(matched_to %in% cand_ids),
                                            candidates_matched = uniqueN(matched_to[matched_to %in% cand_ids])), by = samp][
  o[kind == "candidate", .(candidates = .N), by = samp], on = "samp"], "control_coverage.csv")
rm(popr)
## does selection on the RNA score pick deeper cells? (the mechanism behind question 2)
w(o[samp == "IB1", .(n = .N, median_depth = med(depth0), median_chemo = med(chemo), median_area = med(Area.um2)),
    by = .(kind, tier, sel)][order(kind, tier, sel)], "selection_depth.csv")

## ---- 7. checklist structure ----------------------------------------------------------
a[, block := { m <- as.matrix(.SD); fifelse(rowSums(m == "yes") == ncol(m), "all yes",
                 fifelse(rowSums(m == "no") == ncol(m), "all no", "mixed")) }, .SDcols = MID]
w(a[, .N, by = .(block, hrs_confidence)][order(block, hrs_confidence)], "checklist_block_by_score.csv")
items <- rbindlist(lapply(CHK, function(k) a[, .(item = k, n = .N, yes = mean(get(k) == "yes"), unsure = mean(get(k) == "unsure")),
                                                by = .(samp, kind)]))
w(items, "checklist_item_rates.csv")
## pairwise agreement between items (share of cells where both answered the same)
pm <- CJ(i = MID, j = MID)[i < j]
pm[, agree := mapply(function(x, y) mean(a[[x]] == a[[y]]), i, j)]
w(pm, "checklist_item_agreement.csv")
## items in the score: each item's yes-rate at each score
w(rbindlist(lapply(CHK, function(k) a[, .(item = k, yes = mean(get(k) == "yes"), n = .N), by = hrs_confidence])),
  "checklist_by_score.csv")

## ---- 8. computational morphology readouts against the reader ---------------------------
mr <- rbindlist(lapply(list(
  list("NucArea", "vendor nuclear area (um2)", "IB1"), list("dapi_pct", "vendor Mean.DAPI, within-sample percentile", "IB1"),
  list("Area", "vendor cell area (px)", "IB1"), list("pale_frac", "step 34: pale fraction in polygon", "IB1"),
  list("pale_cv", "step 34: DNA CV in polygon", "IB1"), list("comp_n", "step 35: composite size (polygons, >= 10)", "IB1")),
  function(v) { d <- a[samp == v[[3]] & !is.na(get(v[[1]]))]
    rbindlist(lapply(c("candidate", "all adequate IB1"), function(g) {
      dd <- if (g == "candidate") d[kind == "candidate"] else d
      if (nrow(dd) < 8) return(NULL)
      ct <- cor.test(dd$hrs_confidence, dd[[v[[1]]]], method = "spearman", exact = FALSE)
      data.table(readout = v[[2]], group = g, n = nrow(dd), rho = unname(ct$estimate), p = ct$p.value,
                 median_hi = med(dd[hi == TRUE][[v[[1]]]]), median_lo = med(dd[hrs_confidence <= 2][[v[[1]]]])) })) }))
w(mr, "morphology_readouts.csv")
w(a[samp == "IB1" & kind == "candidate" & !is.na(cloud), .(n = .N, mean_score = mean(hrs_confidence), ge4 = mean(hi),
                                                            single_cell_no = mean(single_cell != "yes")), by = cloud],
  "composite_class_vs_score.csv")
w(a[!is.na(cd45_cls), .(n = .N, mean_score = mean(hrs_confidence), ge4 = mean(hi)), by = .(kind, cd45_cls)][order(kind, cd45_cls)],
  "cd45_shape_vs_score.csv")
w(a[samp == "IB1" & kind == "candidate", .(n = .N, mean_score = mean(hrs_confidence), ge4 = mean(hi)), by = .(region, hot)],
  "region_vs_score.csv")

## ---- 9. RNA of HRS-like vs not, among IB1 candidates -------------------------------------
## Quasi-Poisson, offset log(depth0), adjusted for log(chemo): score >= 4 vs <= 2. Reported on
## all candidates and on the RANDOM draws only -- the top-score strata were selected on
## IL13/BATF3/TNFRSF8, so their genes are circular there (project convention: report twice).
rna <- rbindlist(lapply(c("all candidates", "random draws only"), function(g) {
  d <- a[samp == "IB1" & kind == "candidate" & hrs_confidence != 3 & !is.na(IL13)]
  if (g != "all candidates") d <- d[sel == "random"]
  rbindlist(lapply(intersect(GENES, names(d)), function(gn) {
    ## a group with no counts at all gives an unbounded ratio; skip rather than report it
    if (sum(d[hi == TRUE][[gn]]) < 3 || sum(d[hi == FALSE][[gn]]) < 3) return(NULL)
    f <- tryCatch(glm(as.formula(paste(gn, "~ hi + log(chemo) + offset(log(depth0))")), data = d, family = quasipoisson),
                  error = function(e) NULL)
    if (is.null(f) || !"hiTRUE" %in% names(coef(f))) return(NULL)
    cf <- summary(f)$coefficients["hiTRUE", ]
    data.table(set = g, gene = gn, n_hi = d[hi == TRUE, .N], n_lo = d[hi == FALSE, .N],
               mean_hi = d[hi == TRUE, mean(get(gn))], mean_lo = d[hi == FALSE, mean(get(gn))],
               ratio = exp(cf[1]), lo = exp(cf[1] - 1.96 * cf[2]), hi = exp(cf[1] + 1.96 * cf[2]), p = cf[4]) })) }))
rna[, q := p.adjust(p, "BH"), by = set]
w(rna, "rna_hrs_like_vs_not.csv")

## ---- 10. reader consistency ------------------------------------------------------------
rp <- lat[repeat_of != ""]
ag <- merge(rp, lat[repeat_of == ""], by.x = "repeat_of", by.y = "item_id", suffixes = c("_rep", "_orig"))
w(ag[, c("repeat_of", "item_id", "cell_id_rep", "samp_rep", "kind_rep", "seq_orig", "seq_rep", "adequate_orig", "adequate_rep",
         paste0(rep(CHK, each = 2), c("_orig", "_rep")), "hrs_confidence_orig", "hrs_confidence_rep"), with = FALSE], "repeats.csv")
b2 <- ag[adequate_orig == "yes" & adequate_rep == "yes"]
qwk <- function(x, y, K = 5) { O <- table(factor(x, 1:K), factor(y, 1:K)); W <- outer(1:K, 1:K, function(i, j) (i - j)^2) / (K - 1)^2
  E <- outer(rowSums(O), colSums(O)) / sum(O); 1 - sum(W * O) / sum(W * E) }
kb <- replicate(NB, { i <- sample(nrow(b2), replace = TRUE); qwk(b2$hrs_confidence_orig[i], b2$hrs_confidence_rep[i]) })
item_ag <- sapply(MID, function(k) mean(b2[[paste0(k, "_orig")]] == b2[[paste0(k, "_rep")]]))
rel <- data.table(measure = c("repeats shown", "same adequacy call", "both adequate", "score exact", "score within 1",
                              "score >= 4 call same", "quadratic weighted kappa", paste("item agreement:", MID)),
                  value = c(nrow(ag), mean(ag$adequate_orig == ag$adequate_rep), nrow(b2),
                            mean(b2$hrs_confidence_orig == b2$hrs_confidence_rep),
                            mean(abs(b2$hrs_confidence_orig - b2$hrs_confidence_rep) <= 1),
                            mean((b2$hrs_confidence_orig >= 4) == (b2$hrs_confidence_rep >= 4)),
                            qwk(b2$hrs_confidence_orig, b2$hrs_confidence_rep), item_ag),
                  lo = c(rep(NA, 6), quantile(kb, .025, na.rm = TRUE), rep(NA, length(MID))),
                  hi = c(rep(NA, 6), quantile(kb, .975, na.rm = TRUE), rep(NA, length(MID))))
w(rel, "reliability.csv")
## drift across sessions, and a model check that the gap widened
dr <- o[, .(n = .N, adequate = mean(ade), mean_score = mean(hrs_confidence, na.rm = TRUE),
            ge4 = mean(hrs_confidence >= 4, na.rm = TRUE)), by = .(sess, samp, kind)][order(samp, kind, sess)]
w(dr, "session_drift.csv")
di <- a[samp == "IB1"]; di[, s3 := sess == max(levels(sess))]
f_dr <- lm(hrs_confidence ~ kind * s3 + log(depth0), di)
w(data.table(term = rownames(summary(f_dr)$coefficients), summary(f_dr)$coefficients), "session_drift_model.csv")
## stratum mix per session: drift could be a composition shift if order were not stratified
w(o[, .N, by = .(sess, samp, kind, tier)][, share := N / sum(N), by = sess][order(sess, samp, kind, tier)], "session_mix.csv")
w(o[, .(n = .N, median_s = med(view_seconds), q1 = qn(view_seconds, .25), q3 = qn(view_seconds, .75)),
    by = .(adequate, hrs_confidence)][order(adequate, hrs_confidence)], "timing.csv")

## ---- 11. gallery: centre crops of the tiles the reader saw ------------------------------
## 60 um centre crop, 2x decimated, DNA | CD45 | Membrane in grey with the same display range
## the reader had (tiles are already windowed), crosshair ticks at the centre.
crop_panel <- function(cell, ch, half = 250, step = 2) {
  f <- file.path(TILES, cell, paste0(ch, ".jpg")); if (!file.exists(f)) return(NULL)
  im <- readJPEG(f); if (length(dim(im)) == 3) im <- im[, , 1]
  c0 <- ceiling(nrow(im) / 2); r <- (c0 - half):(c0 + half - 1)
  m <- im[r, r][seq(1, 2 * half, step), seq(1, 2 * half, step)]
  k <- half / step; tk <- c((k - 14):(k - 6), (k + 6):(k + 14))        # crosshair, gap in the middle
  m[k + (-1:0), tk] <- 1; m[tk, k + (-1:0)] <- 1
  m }
strip <- function(cell, out) {
  ps <- lapply(c("DNA", "CD45", "Membrane"), crop_panel, cell = cell); if (any(vapply(ps, is.null, TRUE))) return(FALSE)
  g <- matrix(1, nrow(ps[[1]]), 6)
  writePNG(do.call(cbind, list(ps[[1]], g, ps[[2]], g, ps[[3]])), out); TRUE }
gal <- rbindlist(list(
  a[samp == "IB1" & kind == "candidate" & hrs_confidence == 5][order(-depth0)][1:6][, set := "IB1 candidates scored 5"],
  a[samp == "IB1" & kind == "candidate" & hrs_confidence == 1][order(-chemo)][1:6][, set := "IB1 candidates scored 1 (brightest)"],
  a[kind == "control" & hrs_confidence >= 4][order(-hrs_confidence, samp)][1:6][, set := "controls scored >= 4"],
  a[samp == "RB1" & kind == "candidate"][1:5][, set := "RB1 candidates judged adequate"],
  o[ade == FALSE][order(-chemo)][1:6][, set := "inadequate tiles (brightest)"]), fill = TRUE)[!is.na(cell_id)]
ex <- ag[abs(hrs_confidence_orig - hrs_confidence_rep) >= 2]
if (nrow(ex)) gal <- rbind(gal, o[cell_id %in% ex$cell_id_rep][, set := "repeat with a >= 2-point change"], fill = TRUE)
gal[, png := file.path(FIG, paste0("gal_", cell_id, ".png"))]
gal[, ok := mapply(strip, cell_id, png)]
w(gal[, .(set, cell_id, item_id, samp, kind, stratum, chemo, depth0, Area.um2, hrs_confidence, adequate,
          large_cell, multinuc, nucleolus, pale_chrom, cd45_dim, rosette, png, ok)], "gallery.csv")
cat("gallery strips:", gal[ok == TRUE, .N], "of", nrow(gal), "\n")
cat("done ->", OUT, "\n")
