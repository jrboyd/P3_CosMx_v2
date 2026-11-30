## ============================================================================
## Step 41 -- Can we tell, BEFORE review, which tiles the reader will call unscoreable?
##
## WHY. Round 1 lost 43 of 197 tiles to "not adequate", and not at random (step 38: bright,
## shallow, large cells, and most of RB1's candidates). A pre-filter that removes cells that are
## ALMOST CERTAINLY unscoreable would spend reader time on cells that can be read, and let a round-2
## design fill its strata with usable tiles instead of oversampling blind.
##
## DESIGN (fixed before running)
##   outcome   adequate == "no", originals only (repeats excluded).
##   features  only things computable for ANY cell before review:
##               computational: transcript density (depth0 / area), depth0, area, chemo, step-35
##                 composite size; step-40 z metrics (spread, offset, planes50) when present.
##               image: step-41 part 1 (41_tile_features.py) -- focus (normalised Laplacian
##                 variance), centre and whole-tile intensities, saturated / empty fractions,
##                 per channel, from the tiles the reader saw.
##   population IB1 is primary (160 cells, of which 28 inadequate). RB1 (37, 15 inadequate)
##             is reported with the IB1 rule applied: its inadequacy is mostly a slide property.
##   models    pre-declared, few terms (28 events): M1 log density; M2 + log chemo; M3 log density +
##             DNA focus + DNA centre mean; M4 = M3 + z spread (if step 40 is present).
##             Leave-one-FOV-out predictions; AUC on those.
##   the rule  "almost definitely unscoreable" = the lowest cut on the cross-validated probability
##             whose excluded set is >= 90% inadequate with >= 5 cells. Report how many cells it
##             removes, its precision (Wilson CI), what share of the inadequate it catches, and
##             what it would have cost: adequate cells removed and how many of those scored >= 4.
##             The cut is chosen on the same out-of-fold predictions it is scored on, so precision
##             is mildly optimistic; round 2 must audit it (show a random few filtered cells).
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   ~/miniforge3/envs/cosmx-img/bin/python ~/repos/.../scripts/41_tile_features.py
##   Rscript --vanilla ~/repos/.../scripts/41_script_adequacy_filter.R      (small: 197 rows)
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
OUT <- "output/41_adequacy"; FIG <- file.path(OUT, "figures"); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
PPV_MIN <- 0.90; N_MIN <- 5L
r3 <- function(x) round(x, 3)
wilson <- function(k, n) { if (!n) return(c(NA, NA)); z <- 1.96; p <- k / n
  c((p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n),
    (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n)) }
auc <- function(score, y) { ok <- !is.na(score) & !is.na(y); s <- score[ok]; y <- y[ok]
  if (sum(y) == 0 || sum(!y) == 0) return(NA_real_)
  r <- rank(s); (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y)) }

d <- fread("output/38_pathology_review/review_cells.csv", colClasses = list(character = c("adequate", "repeat_of")))[repeat_of == ""]
d <- d[, .(cell_id, samp, kind, stratum, fov_id, adequate, hrs_confidence, chemo, depth0, Area.um2, comp_n, orphan)]
d[, `:=`(inad = adequate == "no", density = depth0 / Area.um2, comp_n = fifelse(is.na(comp_n), 1L, as.integer(comp_n)))]
tf <- fread(file.path(OUT, "tile_features.csv"))
d <- merge(d, tf, by = "cell_id", all.x = TRUE)
stopifnot(!anyNA(d$DNA_sharp_norm))
ZF <- "output/40_zplane/reviewed_cells_z.csv"
HAS_Z <- file.exists(ZF)
if (HAS_Z) d <- merge(d, fread(ZF)[, .(cell_id, spread, offset, planes50)], by = "cell_id", all.x = TRUE)
cat(sprintf("cells %d (IB1 %d, %d inadequate; RB1 %d, %d inadequate); z metrics %s\n", nrow(d),
            d[samp == "IB1", .N], d[samp == "IB1", sum(inad)], d[samp == "RB1", .N], d[samp == "RB1", sum(inad)],
            if (HAS_Z) "present" else "absent (step 40 not finished)"))

## ---- univariate: which single features separate unscoreable tiles?
FEAT <- c("density", "depth0", "Area.um2", "chemo", "comp_n", if (HAS_Z) c("spread", "offset", "planes50"),
          setdiff(names(tf), "cell_id"))
uni <- rbindlist(lapply(c("IB1", "RB1"), function(s) { x <- d[samp == s]
  rbindlist(lapply(FEAT, function(f) { a <- auc(x[[f]], x$inad)
    data.table(samp = s, feature = f, auc = a, direction = ifelse(a >= 0.5, "higher = unscoreable", "lower = unscoreable"),
               auc_folded = pmax(a, 1 - a), med_inadequate = median(x[inad == TRUE][[f]], na.rm = TRUE),
               med_adequate = median(x[inad == FALSE][[f]], na.rm = TRUE)) })) }))
setorder(uni, samp, -auc_folded)
fwrite(uni[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "univariate_auc.csv"))
cat("\ntop single features (IB1), AUC folded to >= 0.5:\n"); print(head(uni[samp == "IB1", .(feature, auc_folded = r3(auc_folded), direction, med_inadequate = signif(med_inadequate, 3), med_adequate = signif(med_adequate, 3))], 15))

## ---- pre-declared models, leave-one-FOV-out
ib <- d[samp == "IB1"]
ib[, `:=`(l_density = log(density), l_chemo = log(chemo + 1), l_dna_focus = log(DNA_sharp_norm), dna_centre = DNA_centre_mean / 255)]
MODELS <- list(M1 = inad ~ l_density, M2 = inad ~ l_density + l_chemo, M3 = inad ~ l_density + l_dna_focus + dna_centre)
if (HAS_Z) MODELS$M4 <- inad ~ l_density + l_dna_focus + dna_centre + spread
lofo <- function(f, x) {
  p <- rep(NA_real_, nrow(x))
  for (g in unique(x$fov_id)) { tr <- x$fov_id != g
    m <- suppressWarnings(glm(f, binomial, x[tr])); p[!tr] <- predict(m, x[!tr], type = "response") }
  p }
rule_at <- function(p, x) {
  cuts <- sort(unique(p), decreasing = TRUE)
  best <- NULL
  for (t in cuts) { ex <- p >= t
    if (sum(ex) >= N_MIN && mean(x$inad[ex]) >= PPV_MIN) best <- t }   # lowest cut that still holds
  if (is.null(best)) return(data.table(cut = NA_real_, excluded = 0L))
  ex <- p >= best; k <- sum(x$inad[ex]); n <- sum(ex); w <- wilson(k, n)
  data.table(cut = best, excluded = n, inadequate_in_excluded = k, precision = k / n, prec_lo = w[1], prec_hi = w[2],
             share_of_inadequate_caught = k / sum(x$inad), adequate_lost = n - k,
             adequate_lost_scored_ge4 = sum(!x$inad[ex] & x$hrs_confidence[ex] >= 4, na.rm = TRUE),
             candidates_excluded = sum(x$kind[ex] == "candidate"), controls_excluded = sum(x$kind[ex] == "control"))
}
mres <- rbindlist(lapply(names(MODELS), function(mn) { x <- ib[complete.cases(ib[, all.vars(MODELS[[mn]]), with = FALSE])]
  p <- lofo(MODELS[[mn]], x); ib[match(x$cell_id, cell_id), (paste0("p_", mn)) := p]
  full <- summary(glm(MODELS[[mn]], binomial, x))$coefficients
  cbind(data.table(model = mn, formula = deparse(MODELS[[mn]][[3]]), n = nrow(x), events = sum(x$inad), cv_auc = auc(p, x$inad),
                   terms = paste(sprintf("%s %.2f (p %.2g)", rownames(full)[-1], full[-1, 1], full[-1, 4]), collapse = "; ")),
        rule_at(p, x)) }), fill = TRUE)
fwrite(mres[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "models.csv"))
cat("\nmodels (IB1, leave-one-FOV-out):\n"); print(mres[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])

## ---- the simplest usable rule: one density threshold, and what it costs at each cut
dens <- rbindlist(lapply(sort(unique(signif(ib$density, 3))), function(cu) { ex <- ib$density <= cu
  data.table(density_max = cu, excluded = sum(ex), inadequate = sum(ib$inad[ex]), precision = mean(ib$inad[ex]),
             caught = sum(ib$inad[ex]) / sum(ib$inad), adequate_lost = sum(!ib$inad[ex]),
             lost_scored_ge4 = sum(!ib$inad[ex] & ib$hrs_confidence[ex] >= 4, na.rm = TRUE)) }))
fwrite(dens[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)], file.path(OUT, "density_cuts.csv"))
cat("\ndensity cut-offs (IB1): exclude cells with density <= cut\n")
print(dens[excluded >= 5 & excluded <= 70][seq(1, .N, by = 3)][, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])

## ---- RB1 under the IB1 density rule
best_d <- dens[precision >= PPV_MIN & excluded >= N_MIN]$density_max        # empty if density alone never qualifies
best_d <- if (length(best_d)) max(best_d) else numeric(0)
## RB1 under the best IB1 model: fitted on all IB1, cut taken from its out-of-fold rule. The tiles'
## display range is set PER SLIDE (pathology_review_app/README.md), so image features may not
## transfer between slides -- this is a check, not a validation.
bm <- mres[!is.na(cut)][which.max(share_of_inadequate_caught)]
rb <- d[samp == "RB1"][, `:=`(l_density = log(density), l_chemo = log(chemo + 1), l_dna_focus = log(DNA_sharp_norm), dna_centre = DNA_centre_mean / 255)]
if (nrow(bm)) {
  fm <- suppressWarnings(glm(MODELS[[bm$model]], binomial, ib)); pr <- predict(fm, rb, type = "response"); ex <- pr >= bm$cut
  rbt <- data.table(rule = sprintf("%s, cut %.3f (IB1)", bm$model, bm$cut), rb_cells = nrow(rb), rb_inadequate = sum(rb$inad),
                    excluded = sum(ex), inadequate_in_excluded = sum(rb$inad & ex), adequate_excluded = sum(!rb$inad & ex),
                    inadequate_not_caught = sum(rb$inad & !ex))
} else rbt <- data.table(rule = "no IB1 model reached the precision target")
fwrite(rbt, file.path(OUT, "rb1_under_ib1_rule.csv")); cat("\nRB1 under the best IB1 model:\n"); print(rbt)

fwrite(ib[, c("cell_id", "kind", "stratum", "fov_id", "inad", "hrs_confidence", "density", "chemo", "DNA_sharp_norm",
              "DNA_centre_mean", grep("^p_M", names(ib), value = TRUE)), with = FALSE], file.path(OUT, "ib1_predictions.csv"))

## ---- figure
ib[, status := fifelse(inad, "not adequate", fifelse(hrs_confidence >= 4, "adequate, scored 4-5", "adequate, scored 1-3"))]
p <- ggplot(ib, aes(density, DNA_sharp_norm, colour = status, shape = kind)) + geom_point(size = 2.1, alpha = .85) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c("not adequate" = "#b23b3b", "adequate, scored 1-3" = "#9a9a9a", "adequate, scored 4-5" = "#2a78d6"), name = NULL) +

  labs(x = "transcript density (non-chemokine transcripts per um^2, log)", y = "DNA pixel noise (Laplacian var / var, log)",
       title = "IB1 review tiles: what predicts 'not adequate'", subtitle = "high y = noisy, low-signal DNA relative to its contrast") +
  theme_minimal(base_size = 11) + theme(legend.position = "top", legend.justification = "left", panel.grid.minor = element_blank())
ggsave(file.path(FIG, "density_vs_focus.png"), p, width = 7.5, height = 5, dpi = 150, bg = "white")
cat("wrote", OUT, "\n")
