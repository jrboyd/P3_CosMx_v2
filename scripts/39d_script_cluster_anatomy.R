## ============================================================================
## Step 39d -- What are the step-39 (arm A, Leiden r = 1.6) clusters, and which are leakage or hybrids?
##
## QUESTIONS (from reading the step-39 UMAP)
##   A. Cell type of each cluster.
##   B. The SOURCES that land in the control-dominated (lineage) clusters on the left of the UMAP:
##      are they cells that received chemokine spill-over from a neighbouring source?
##   C. The source-rich clusters on the right: is part of their signal lineage transcripts from
##      neighbours riding on the HRS-like programme?
##   D. Cluster 2 (T cells with 40% sources): any evidence they are hybrids, i.e. a T cell and a
##      chemokine source merged by segmentation, akin to an scRNA-seq multiplet?
##
## DESIGN (fixed before running)
##   A  marker-set cp10k per cluster (T, B, PC, myeloid, DC, NK, fibro, endo, HRS-like activation,
##      proliferation), the step-16 per-cell `lineage` call, and a per-cluster highlight UMAP.
##   B  spill-over predicts, for sources in lineage clusters (source share < 0.5) against sources in
##      source clusters AT MATCHED BRIGHTNESS (20-29 / 30-49 / >= 50 strata): (i) closer to a bright
##      (>= 50) source; (ii) more often touching a BRIGHTER chemokine-positive polygon (step 35,
##      threshold 10 components, step-35 FOVs only); (iii) more often ONE molecule cloud with it
##      (step 36 pair_class, as the dimmer member); (iv) CCL22 rather than CCL17 in myeloid clusters
##      is the exception that could be genuine (macrophages/DCs make CCL22; T and B cells make neither).
##   C+D mixture fit: each cell's counts over the 200 genes that best separate a reference pair, as
##      Multinomial((1 - h) * L + h * H), h on a 0.01 grid by maximum likelihood. H = HRS-core: the
##      pooled profile of cluster-7 SOURCES (the BATF3/IRF4 cluster; InSituType `d` is 64% this);
##      L = a lineage reference: pooled profile of the CONTROLS whose step-16 lineage is T / B /
##      myeloid / fibro (dim cells, no chemokine). Positive control: synthetic doublets, one random
##      L control + one random H source summed. Hybrids predict intermediate h like the doublets,
##      larger polygons than either parent, and a bright neighbour.
##
## n = 1 patient; descriptive. Leakage is real at population level but not measurable per cell
## (CLAUDE.md, closed avenues): read B-D as population contrasts, never as per-cell calls.
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   sbatch --mem=32G --cpus-per-task=2 --time=1:00:00 ~/repos/.../scripts/sbatch/run_rscript.sh \
##     ~/repos/.../scripts/39d_script_cluster_anatomy.R
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(ggplot2); library(patchwork) })
OUT <- "output/39_source_clusters/cluster_anatomy"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
FLAT <- "input/CosMx/export1/flatFiles/IB1"
REPO <- Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
LABELS <- file.path(REPO, "scripts/lib/39_cluster_labels.csv")        # optional: final names for the figure
H_CL <- 7L; N_GENES <- 200L; N_DOUBLET <- 2000L; HGRID <- seq(0, 1, by = 0.01)
set.seed(3904)
r3 <- function(x) round(x, 3)
SETS <- list(
  T = c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD2", "CD7"),
  B = c("MS4A1", "CD79A", "CD79B", "CD19", "CD22", "FCER2", "BANK1"),
  PC = c("JCHAIN", "MZB1", "XBP1", "PRDM1"),
  myeloid = c("LYZ", "CD68", "CD163", "C1QA", "C1QC", "ITGAX", "APOE", "CD14"),
  DC = c("LAMP3", "CCR7", "IDO1", "CD1C", "CLEC9A", "XCR1", "FCER1A"),
  NK = c("NKG7", "GNLY", "KLRD1", "PRF1"),
  fibro = c("COL1A1", "COL1A2", "COL3A1", "FN1", "COL6A1", "DCN"),
  endo = c("PECAM1", "VWF", "CLDN5", "AQP1", "EGFL7"),
  HRS_act = c("BATF3", "IRF4", "IL13", "TNFRSF8", "LTA", "CD40", "CD83", "BIRC3", "BCL2L1", "STAT5A"),
  prolif = c("MKI67", "TOP2A", "H3C2", "H4C3", "H2BC5", "HMGB2"))

## ============================================================ cells, counts, coordinates
cc <- fread("output/39_source_clusters/cells.csv.gz")[fit == TRUE]
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "x_slide_mm", "y_slide_mm", "chemo_ct", "tier_matched", "is_defect"))
cc <- merge(cc, reg[, .(cell_id, x_mm = x_slide_mm, y_mm = y_slide_mm)], by = "cell_id")
stopifnot(all(cc$samp == "IB1"))
ids <- cc$cell_id
k <- tstrsplit(ids, "_", keep = 3:4); kf <- file.path(OUT, "keys.txt"); writeLines(paste(k[[1]], k[[2]], sep = ","), kf)
f <- file.path(FLAT, "IB1_exprMat_file.csv.gz")
ex <- fread(cmd = sprintf("zcat %s | awk -F, 'NR==FNR{k[$1\",\"$2]; next} FNR==1 || (($1\",\"$2) in k)' %s -", f, kf)); unlink(kf)
ex[, cell_id := sprintf("c_2_%d_%d", fov, cell_ID)]
stopifnot(setequal(ex$cell_id, ids))
G <- setdiff(names(ex), c("fov", "cell_ID", "cell_id")); G <- G[!grepl("^Negative|^SystemControl", G)]
X <- as(as.matrix(ex[, ..G]), "CsparseMatrix"); rownames(X) <- ex$cell_id; X <- X[ids, ]
chem17 <- X[, "CCL17"]; chem22 <- X[, "CCL22"]
G0 <- setdiff(G, c("CCL17", "CCL22")); X0 <- X[, G0]; tc <- Matrix::rowSums(X0)
rm(ex); invisible(gc())
md <- fread(file.path(FLAT, "IB1_metadata_file.csv.gz"), select = c("fov", "cell_ID", "Area", "NucArea"))
md[, cell_id := sprintf("c_2_%d_%d", fov, cell_ID)]
cc <- merge(cc, md[, .(cell_id, NucArea_px = NucArea, Area_px = Area)], by = "cell_id", all.x = TRUE)
cc <- cc[match(ids, cell_id)]
cc[, `:=`(CCL17 = as.numeric(chem17), CCL22 = as.numeric(chem22))]
lin_cl <- cc[, .(src_share = mean(role == "source")), by = cl][src_share < 0.5]$cl
cc[, side := fifelse(cl %in% lin_cl, "lineage cluster", "source cluster")]
cat(sprintf("fit cells %d; lineage clusters (source share < 0.5): %s\n", nrow(cc), paste(sort(lin_cl), collapse = ",")))

## ============================================================ A. cell type per cluster
setcp <- sapply(SETS, function(g) { g <- intersect(g, G0); 1e4 * Matrix::rowSums(X0[, g, drop = FALSE]) / pmax(tc, 1) })
A <- cbind(cc[, .(cl, role)], setcp)[, lapply(.SD, mean), by = cl, .SDcols = names(SETS)]
glob <- colMeans(setcp)
Ae <- copy(A); for (s in names(SETS)) set(Ae, j = s, value = A[[s]] / glob[s])
prop <- Ae[, .(cl, proposed = names(SETS)[apply(as.matrix(.SD), 1, which.max)], top_fold = apply(as.matrix(.SD), 1, max)), .SDcols = names(SETS)]
lin <- cc[, .(n = .N, sources = sum(role == "source"), src_share = r3(mean(role == "source")),
              ctl_lineage = { t <- table(lineage[role == "control" & !lineage %in% c("ambiguous", "below_background", "all_markers_0")])
                if (length(t)) sprintf("%s (%d%%)", names(t)[which.max(t)], round(100 * max(t) / sum(role == "control"))) else "-" },
              assigned_lineage_share = r3(mean(!lineage %in% c("ambiguous", "below_background", "all_markers_0"))),
              depth_med = as.numeric(median(depth0)), area_med = r3(median(Area.um2)),
              u1 = r3(median(umap1)), u2 = r3(median(umap2))), keyby = cl]
mk <- fread("output/39_source_clusters/cluster_markers.csv")[, .(top_markers = paste(head(gene, 8), collapse = " ")), by = cl]
AT <- Reduce(function(a, b) merge(a, b, by = "cl"), list(lin, prop, mk, Ae[, c("cl", names(SETS)), with = FALSE][, lapply(.SD, r3), by = cl]))
fwrite(AT, file.path(OUT, "cluster_identity.csv"))
cat("\nA. cluster identity (set columns = fold over all fit cells):\n"); print(AT[, .(cl, n, src_share, u1, u2, ctl_lineage, proposed, top_fold = r3(top_fold), top_markers)])

## ============================================================ B. leakage into lineage-cluster sources
S <- cc[role == "source"]
S[, cbin := cut(chemo_ct, c(19.5, 29.5, 49.5, Inf), labels = c("20-29", "30-49", ">=50"))]
br <- reg[samp == "IB1" & tier_matched == TRUE & is_defect == FALSE & chemo_ct >= 50, .(cell_id, x = x_slide_mm * 1000, y = y_slide_mm * 1000)]
nn <- RANN::nn2(br[, .(x, y)], S[, .(x_mm * 1000, y_mm * 1000)], k = 2)
self <- br$cell_id[nn$nn.idx[, 1]] == S$cell_id                     # a >= 50 source is its own nearest
S[, d_bright_um := fifelse(self, nn$nn.dists[, 2], nn$nn.dists[, 1])]
## step 35 contact (threshold-10 components) and step 36 cloud class, both IB1, step-35 FOVs only
pa <- fread("output/35_giant_cells/polygon_assignments.csv.gz")[samp == "IB1" & thr == 10]
pa[, `:=`(comp_n = .N, comp_max = max(chemo)), by = .(fov, comp)]
S <- merge(S, pa[, .(cell_id, in35 = TRUE, comp_n, touches_brighter = comp_n >= 2 & chemo < comp_max)], by = "cell_id", all.x = TRUE)
pc <- fread("output/36_molecule_dip/pair_class.csv")[thr == 10 & partition == "comp"]
dim_side <- rbind(pc[chemo_a < chemo_b, .(fov, cell_ID = a, class)], pc[chemo_b < chemo_a, .(fov, cell_ID = b, class)])
dim_side[, cell_id := sprintf("c_2_%d_%d", fov, cell_ID)]
oc <- dim_side[, .(dimmer_pairs = .N, one_cloud_as_dimmer = mean(class == "one_cloud")), by = cell_id]
S <- merge(S, oc, by = "cell_id", all.x = TRUE)
S[, ccl22_share := CCL22 / pmax(CCL17 + CCL22, 1)]
B <- S[, .(sources = .N, chemo_med = as.numeric(median(chemo_ct)), d_bright_med_um = r3(median(d_bright_um)),
           within_20um = r3(mean(d_bright_um <= 20)), in_step35 = sum(!is.na(in35)),
           touches_brighter = r3(mean(touches_brighter, na.rm = TRUE)),
           one_cloud_as_dimmer = r3(sum(one_cloud_as_dimmer * dimmer_pairs, na.rm = TRUE) / pmax(sum(dimmer_pairs, na.rm = TRUE), 1)),
           ccl22_share = r3(mean(ccl22_share))), keyby = .(side, cbin)]
## within brightness stratum: lineage-cluster vs source-cluster sources
Bt <- rbindlist(lapply(levels(S$cbin), function(b) { x <- S[cbin == b]
  if (x[side == "lineage cluster", .N] < 10) return(NULL)
  w <- wilcox.test(d_bright_um ~ side, x)$p.value
  tb <- x[!is.na(touches_brighter)]; ft <- if (uniqueN(tb$side) == 2) fisher.test(table(tb$side, tb$touches_brighter))$p.value else NA
  data.table(cbin = b, p_distance = w, p_touches_brighter = ft) }))
fwrite(B, file.path(OUT, "leakage_lineage_sources.csv")); fwrite(Bt, file.path(OUT, "leakage_tests.csv"))
Bcl <- S[cl %in% lin_cl, .(sources = .N, chemo_med = as.numeric(median(chemo_ct)), d_bright_med_um = r3(median(d_bright_um)),
                           touches_brighter = r3(mean(touches_brighter, na.rm = TRUE)), ccl22_share = r3(mean(ccl22_share))), keyby = cl]
Bref <- S[!cl %in% lin_cl, .(cl = "source clusters", sources = .N, chemo_med = as.numeric(median(chemo_ct)), d_bright_med_um = r3(median(d_bright_um)),
                             touches_brighter = r3(mean(touches_brighter, na.rm = TRUE)), ccl22_share = r3(mean(ccl22_share)))]
Bcl <- rbind(Bcl[, cl := as.character(cl)], Bref)
fwrite(Bcl, file.path(OUT, "leakage_by_cluster.csv"))
cat("\nB. sources in lineage vs source clusters, by brightness:\n"); print(B); print(Bt); print(Bcl)

## ============================================================ C+D. mixture with an HRS-core profile
pool <- function(rows) { v <- Matrix::colSums(X0[rows, , drop = FALSE]); v / sum(v) }
Hp <- pool(which(cc$cl == H_CL & cc$role == "source"))
LREF <- c("T", "B", "myeloid", "fibro")
Lp <- lapply(setNames(LREF, LREF), function(l) pool(which(cc$role == "control" & cc$lineage == l)))
mixfit <- function(Xs, L, H) {                       # h-hat per row by multinomial ML on a grid
  sc <- abs(log2((H + 1e-6) / (L + 1e-6))) * ((H + L) > 2e-5)
  gs <- names(sort(sc, decreasing = TRUE))[seq_len(N_GENES)]
  P  <- outer(L[gs], 1 - HGRID) + outer(H[gs], HGRID); P <- sweep(P, 2, colSums(P), "/")
  ll <- as.matrix(Xs[, gs, drop = FALSE] %*% log(P + 1e-12))
  HGRID[max.col(ll, ties.method = "first")]
}
## positive control: synthetic doublets (one L control + one cluster-7 source, counts summed)
dbl <- function(l) { li <- which(cc$role == "control" & cc$lineage == l); hi <- which(cc$cl == H_CL & cc$role == "source")
  X0[sample(li, N_DOUBLET, TRUE), ] + X0[sample(hi, N_DOUBLET, TRUE), ] }
CD <- rbindlist(lapply(LREF, function(l) {
  grp <- list(
    `reference: dim cells of this lineage` = which(cc$role == "control" & cc$lineage == l),
    `HRS-core: cluster-7 sources` = which(cc$cl == H_CL & cc$role == "source"),
    `cluster 2 sources` = which(cc$cl == 2 & cc$role == "source"),
    `cluster 2 controls` = which(cc$cl == 2 & cc$role == "control"),
    `source-cluster sources` = which(!cc$cl %in% lin_cl & cc$role == "source"))
  out <- rbindlist(lapply(names(grp), function(g) data.table(lineage = l, group = g, h = mixfit(X0[grp[[g]], , drop = FALSE], Lp[[l]], Hp))))
  rbind(out, data.table(lineage = l, group = "synthetic doublet (lineage + HRS-core)", h = mixfit(dbl(l), Lp[[l]], Hp)))
}))
CDs <- CD[, .(n = .N, h_median = r3(median(h)), h_q25 = r3(quantile(h, .25)), h_q75 = r3(quantile(h, .75)),
              intermediate_0.2_0.8 = r3(mean(h > 0.2 & h < 0.8))), keyby = .(lineage, group)]
fwrite(CDs, file.path(OUT, "mixture_summary.csv"))
cat("\nC/D. HRS-core fraction h (0 = pure lineage, 1 = pure HRS-core):\n"); print(CDs)

## C. per source cluster: how much lineage admixture, against what its own neighbourhood supplies
src_cl <- setdiff(sort(unique(cc$cl)), lin_cl)
Cc <- rbindlist(lapply(src_cl, function(k) rbindlist(lapply(LREF, function(l) {
  s <- which(cc$cl == k & cc$role == "source"); if (length(s) < 20) return(NULL)
  ctl <- cc[role == "control" & pair_id %in% cc$pair_id[s]]$cell_id
  data.table(cl = k, lineage = l, sources = length(s), source_h_med = median(mixfit(X0[s, , drop = FALSE], Lp[[l]], Hp)),
             own_controls_lineage_share = mean(cc[cell_id %in% ctl, lineage == l]),
             source_set_fold_vs_own_controls = mean(setcp[s, l]) / max(mean(setcp[match(ctl, ids), l]), 1e-6)) }))))
fwrite(Cc[, lapply(.SD, function(z) if (is.numeric(z)) r3(z) else z)], file.path(OUT, "source_cluster_admixture.csv"))
cat("\nC. source clusters: lineage marker content of sources relative to their own bin-matched controls:\n")
print(dcast(Cc, cl + sources ~ lineage, value.var = "source_set_fold_vs_own_controls")[, lapply(.SD, r3)])

## D. cluster 2: hybrid cues
D <- cc[cl %in% c(2, H_CL) | (role == "control" & lineage == "T"),
        .(group = fifelse(cl == 2 & role == "source", "cluster 2 sources", fifelse(cl == 2, "cluster 2 controls",
                  fifelse(cl == H_CL & role == "source", "cluster 7 sources", "T-lineage dim cells (all clusters)"))),
          Area.um2, NucArea_px, depth0, chemo_ct, cell_id)]
D <- merge(D, S[, .(cell_id, d_bright_um, touches_brighter)], by = "cell_id", all.x = TRUE)
Dsum <- D[, .(n = .N, area_med = r3(median(Area.um2)), nuc_area_px_med = as.numeric(median(NucArea_px, na.rm = TRUE)),
              depth_med = as.numeric(median(depth0)), chemo_med = as.numeric(median(chemo_ct)),
              d_bright_med_um = r3(median(d_bright_um, na.rm = TRUE)), touches_brighter = r3(mean(touches_brighter, na.rm = TRUE))), by = group]
fwrite(Dsum, file.path(OUT, "cluster2_hybrid_cues.csv")); cat("\nD. cluster 2 physical cues:\n"); print(Dsum)
## within cluster-2 sources: does HRS-core fraction rise with area (a merged polygon should be bigger)?
s2 <- which(cc$cl == 2 & cc$role == "source")
h2 <- mixfit(X0[s2, , drop = FALSE], Lp[["T"]], Hp)
D2 <- data.table(cell_id = ids[s2], h = h2, area = cc$Area.um2[s2], chemo = cc$chemo_ct[s2], depth = cc$depth0[s2])
D2t <- data.table(rho_h_area = cor(D2$h, D2$area, method = "spearman"), rho_h_chemo = cor(D2$h, D2$chemo, method = "spearman"),
                  rho_h_depth = cor(D2$h, D2$depth, method = "spearman"),
                  share_h_above_0.2 = mean(D2$h > 0.2), area_ratio_h_above_vs_below_0.2 = median(D2[h > 0.2]$area) / median(D2[h <= 0.2]$area))
fwrite(D2t[, lapply(.SD, r3)], file.path(OUT, "cluster2_within.csv")); print(D2t)

## ============================================================ figures
SURF <- "#fcfcfb"; INK2 <- "#52514e"; MUTED <- "#898781"
lab <- if (file.exists(LABELS)) fread(LABELS) else AT[, .(cl, label = paste0(cl, " ", proposed))]
cent <- merge(cc[, .(u1 = median(umap1), u2 = median(umap2)), by = cl], lab, by = "cl")
bg <- cc[, .(umap1, umap2)]
hl <- ggplot(cc[sample(.N)], aes(umap1, umap2)) +
  geom_point(data = bg, colour = "#e4e3dd", size = .15) +
  geom_point(aes(colour = role), size = .25, alpha = .7) +
  facet_wrap(~ factor(cl, levels = sort(unique(cc$cl)), labels = setNames(lab$label, lab$cl)[as.character(sort(unique(cc$cl)))]), ncol = 6) +
  scale_colour_manual(values = c(source = "#0b3d7a", control = "#c97b3c"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3))) + coord_equal() +
  labs(title = "Step-39 clusters, one per panel", subtitle = "grey: all fit cells; blue: chemokine sources; orange: their bin-matched dim controls") +
  theme_minimal(base_size = 10) + theme(axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank(),
                                        strip.text = element_text(face = "bold", hjust = 0, size = 8), legend.position = "top",
                                        plot.background = element_rect(fill = SURF, colour = NA))
ggsave(file.path(OUT, "umap_by_cluster.png"), hl, width = 13, height = 7.5, dpi = 150, bg = SURF)
ov <- ggplot(cc[sample(.N)], aes(umap1, umap2)) + geom_point(aes(colour = role), size = .2, alpha = .5) +
  geom_label(data = cent, aes(u1, u2, label = label), size = 2.6, label.size = .15, alpha = .85) +
  scale_colour_manual(values = c(source = "#0b3d7a", control = "#c97b3c"), name = NULL) + coord_equal() +
  guides(colour = guide_legend(override.aes = list(size = 3))) + labs(title = "Step-39 clusters, labelled at their medians") +
  theme_minimal(base_size = 10) + theme(axis.text = element_blank(), axis.title = element_blank(), legend.position = "top",
                                        plot.background = element_rect(fill = SURF, colour = NA))
ggsave(file.path(OUT, "umap_labelled.png"), ov, width = 9, height = 7, dpi = 150, bg = SURF)
mx <- ggplot(CD[lineage == "T"], aes(h, after_stat(density), fill = group)) + geom_histogram(binwidth = .05, boundary = 0, colour = NA) +
  facet_wrap(~ group, ncol = 1, scales = "free_y") + guides(fill = "none") +
  labs(x = "HRS-core fraction h (0 = pure T, 1 = pure cluster-7 source)", y = NULL,
       title = "Cluster 2 against a T + HRS-core mixture", subtitle = "synthetic doublets mark where merged cells would fall") +
  theme_minimal(base_size = 10) + theme(strip.text = element_text(hjust = 0, face = "bold"), plot.background = element_rect(fill = SURF, colour = NA))
ggsave(file.path(OUT, "cluster2_mixture.png"), mx, width = 6.5, height = 8, dpi = 150, bg = SURF)
cat("wrote", OUT, "\n")
