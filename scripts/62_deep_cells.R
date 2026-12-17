## Step 62: what kinds of DEEP cells are there? (depth0 = nCount_RNA - CCL17/CCL22 counts)
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2 && sbatch --mem=48G --time=2:00:00 \
##     --output=logs/62_%j.out --error=logs/62_%j.err \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/62_deep_cells.R [smoke]
##
## The round-1 reader's score follows depth (steps 38-47), and round 2 needs deep dim controls (open items 6, 8), but
## the deep tail itself was never described. Per slide, on the step-16 matched-tier table (all cells, defect ones
## included and flagged):
## A. Depth by step-16 lineage, by InSituType cluster (marker-verified labels, scripts/lib/cluster_labels.R), by
##    defect status and by region; each group's share of the top 1% / top 5% of depth0 and of depth0 >= 1,500 /
##    >= 2,500 (round-1 reference points), as enrichment over its share of all cells.
## B. Why deep: area vs transcripts per um^2 (depth0 / Area.um2) in the top 1%.
## C. Types from the cells' own RNA: the top 1% per slide (smoke: 1,500), log1p(cp10k) of genes detected in >= 2%,
##    1,500 most variable, PCA 30, kNN 20 (RANN), Leiden (igraph; resolution chosen for ~8-16 clusters). Per type:
##    size, depth, area, density, defect / chemo >= 50 / lineage / InSituType / region mix, and top markers by
##    cp10k fold over the other deep cells AND over 20,000 random cells of the slide (detection >= 20% in the type).
##    Labels and both callers are neighbourhood-contaminated (facts 6, 10): types are read from markers, and every
##    call is descriptive.
## Writes output/62_deep_cells[_smoke]/: depth_by_group.csv, why_deep.csv, deep_types.csv, deep_type_markers.csv,
## deep_cells.csv.gz, qa/umap_<samp>.png, verdict.txt.
suppressPackageStartupMessages({ library(data.table); library(BPCells); library(igraph); library(RANN); library(irlba); library(uwot) })
setDTthreads(1)
source(file.path(Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2"), "scripts/lib/cluster_labels.R"))
SMOKE <- "smoke" %in% commandArgs(TRUE)
OUT <- paste0("output/62_deep_cells", if (SMOKE) "_smoke" else "")
dir.create(file.path(OUT, "qa"), recursive = TRUE, showWarnings = FALSE)
LOG <- character()
say <- function(...) { s <- sprintf(...); cat(s, "\n"); LOG <<- c(LOG, s) }
set.seed(62)
MAT <- c(IB1 = "output/01_import_v1/seuratObject_IB1_BPCells_count_matrix", RB1 = "output/01_import_v1/seuratObject_RB1_BPCells_count_matrix")

reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "x_slide_mm", "y_slide_mm", "region", "lineage", "inSitu_clusters", "is_defect",
                        "Area.um2", "nCount_RNA", "chemo_ct", "d_hot_um"))
reg[, depth0 := nCount_RNA - chemo_ct]
reg[, density := depth0 / Area.um2]
lab <- rbindlist(lapply(c("IB1", "RB1"), function(s) cluster_labels(s, "inSitu_clusters")[, .(samp = s, inSitu_clusters = as.character(cluster_id), insitu_label = paste0(cluster_id, ": ", label))]))
reg <- merge(reg, lab, by = c("samp", "inSitu_clusters"), all.x = TRUE)
reg[is.na(insitu_label), insitu_label := paste0(inSitu_clusters, ": (unlabelled)")]
reg[, `:=`(q99 = quantile(depth0, 0.99), q95 = quantile(depth0, 0.95)), by = samp]
reg[, `:=`(top1 = depth0 >= q99, top5 = depth0 >= q95, ge1500 = depth0 >= 1500, ge2500 = depth0 >= 2500)]
for (s in c("IB1", "RB1")) { d <- reg[samp == s]
  say("%s: %d cells; depth0 median %d, q90 %d, q95 %d, q99 %d, max %d; >= 1500: %d (%.2f%%), >= 2500: %d (%.2f%%)",
      s, nrow(d), as.integer(median(d$depth0)), as.integer(quantile(d$depth0, .9)), as.integer(d$q95[1]), as.integer(d$q99[1]), as.integer(max(d$depth0)),
      sum(d$ge1500), 100 * mean(d$ge1500), sum(d$ge2500), 100 * mean(d$ge2500)) }

## ---- A. depth by group --------------------------------------------------------------------------------------
reg[, defect := fifelse(is_defect, "defect (cluster i)", "not defect")]
reg[, bright := fcase(chemo_ct >= 50, "chemo >= 50", chemo_ct >= 10, "chemo 10-49", default = "chemo < 10")]
A <- rbindlist(lapply(c("lineage", "insitu_label", "defect", "region", "bright"), function(v) {
  reg[, .(cells = .N, share_all = NA_real_, median_depth0 = as.numeric(median(depth0)), q90_depth0 = as.numeric(quantile(depth0, .9)),
          n_top1 = sum(top1), n_top5 = sum(top5), n_ge1500 = sum(ge1500), n_ge2500 = sum(ge2500),
          median_area = median(Area.um2), median_density = median(density)), by = .(samp, level = get(v))][, grouping := v]
}))
A[, share_all := cells / sum(cells), by = .(samp, grouping)]
for (k in c("top1", "top5", "ge1500", "ge2500")) {
  A[, (paste0("share_", k)) := get(paste0("n_", k)) / sum(get(paste0("n_", k))), by = .(samp, grouping)]
  A[, (paste0("enrich_", k)) := get(paste0("share_", k)) / share_all]
}
setorder(A, samp, grouping, -share_top1)
fwrite(A, file.path(OUT, "depth_by_group.csv"))
for (s in c("IB1", "RB1")) for (g in c("insitu_label", "lineage", "defect", "bright", "region")) {
  x <- A[samp == s & grouping == g][order(-share_top1)]
  say("%s top 1%% by %s: %s", s, g, paste(sprintf("%s %.0f%% (x%.1f)", x$level, 100 * x$share_top1, x$enrich_top1)[x$share_top1 >= 0.02 | x$enrich_top1 >= 3], collapse = "; "))
}

## ---- B. why deep: size or density --------------------------------------------------------------------------------
reg[, `:=`(area_q = frank(Area.um2) / .N, dens_q = frank(density) / .N), by = samp]
B <- reg[top1 == TRUE, .(cells = .N, median_area = median(Area.um2), median_density = median(density),
                         area_pctile = median(area_q), density_pctile = median(dens_q),
                         big_only = mean(area_q >= .9 & dens_q < .9), dense_only = mean(area_q < .9 & dens_q >= .9),
                         both = mean(area_q >= .9 & dens_q >= .9), neither = mean(area_q < .9 & dens_q < .9)), by = samp]
B <- merge(B, reg[, .(all_median_area = median(Area.um2), all_median_density = median(density)), by = samp], by = "samp")
fwrite(B, file.path(OUT, "why_deep.csv"))
for (r in seq_len(nrow(B))) with(B[r], say("%s top 1%%: median area %.0f um2 (all %.0f; %.0fth pctile), density %.1f tx/um2 (all %.1f; %.0fth pctile); area >= q90 only %.0f%%, density >= q90 only %.0f%%, both %.0f%%, neither %.0f%%",
  samp, median_area, all_median_area, 100 * area_pctile, median_density, all_median_density, 100 * density_pctile, 100 * big_only, 100 * dense_only, 100 * both, 100 * neither))

## ---- C. types from the deep cells' own RNA ---------------------------------------------------------------------
types <- list(); marks <- list(); cells <- list()
for (s in c("IB1", "RB1")) {
  M <- open_matrix_dir(MAT[[s]])
  deep <- reg[samp == s & top1 == TRUE & cell_id %in% colnames(M)]
  if (SMOKE) deep <- deep[sample(.N, min(.N, 1500))]
  ref <- reg[samp == s & cell_id %in% colnames(M)][sample(.N, if (SMOKE) 2000 else 20000)]
  say("%s: %d deep cells (of %d in the top 1%%) and %d random reference cells in the matrix", s, nrow(deep), reg[samp == s, sum(top1)], nrow(ref))
  X <- as(M[, deep$cell_id], "dgCMatrix"); R <- as(M[, ref$cell_id], "dgCMatrix"); rm(M); gc()
  stopifnot(all(abs(Matrix::colSums(X) - deep$nCount_RNA) < 0.5))
  neg <- grepl("^Neg|^NegPrb|^SystemControl|^FalseCode", rownames(X))
  X <- X[!neg, ]; R <- R[!neg, ]
  cpX <- t(t(X) / Matrix::colSums(X)) * 1e4; cpR <- t(t(R) / pmax(Matrix::colSums(R), 1)) * 1e4
  det <- Matrix::rowMeans(X > 0)
  L1 <- log1p(cpX[det >= 0.02, ])
  mu <- Matrix::rowMeans(L1); v <- Matrix::rowMeans(L1^2) - mu^2
  hv <- names(sort(v, decreasing = TRUE))[seq_len(min(1500, length(v)))]
  Z <- t(as.matrix(L1[hv, ])); Z <- scale(Z, center = TRUE, scale = FALSE)
  pc <- prcomp_irlba(Z, n = 30, center = FALSE)$x
  nn <- nn2(pc, k = 21)$nn.idx
  ed <- cbind(rep(seq_len(nrow(pc)), 20), as.vector(nn[, -1]))
  G <- simplify(graph_from_edgelist(ed, directed = FALSE))
  best <- NULL
  for (res in c(0.3, 0.5, 0.8, 1.2, 1.6)) {
    cl <- cluster_leiden(G, objective_function = "modularity", resolution = res, n_iterations = 5)$membership
    nk <- length(unique(cl)); say("%s Leiden resolution %.1f: %d clusters", s, res, nk)
    if (is.null(best) || (abs(nk - 12) < abs(best$nk - 12))) best <- list(res = res, nk = nk, cl = cl)
  }
  sz <- sort(table(best$cl), decreasing = TRUE); rk <- setNames(seq_along(sz), names(sz))
  deep[, type := sprintf("%s_D%02d", s, rk[as.character(best$cl)])]
  say("%s: resolution %.1f -> %d types", s, best$res, best$nk)
  um <- umap(pc, n_neighbors = 20, min_dist = 0.3, seed = 62, n_threads = 1)
  deep[, `:=`(umap1 = um[, 1], umap2 = um[, 2])]
  ## markers per type: fold over other deep cells and over random cells, on mean cp10k, detection >= 20% in type
  mR <- Matrix::rowMeans(cpR)
  for (t in sort(unique(deep$type))) {
    w <- deep$type == t
    mi <- Matrix::rowMeans(cpX[, w, drop = FALSE]); mo <- Matrix::rowMeans(cpX[, !w, drop = FALSE]); di <- Matrix::rowMeans(X[, w, drop = FALSE] > 0)
    f_deep <- log2((mi + 0.5) / (mo + 0.5)); f_ref <- log2((mi + 0.5) / (mR + 0.5))
    ok <- di >= 0.2 & f_deep > 0.5 & f_ref > 0.5
    sc <- pmin(f_deep, f_ref); sc[!ok] <- -Inf
    top <- head(order(-sc), 25); top <- top[is.finite(sc[top])]
    marks[[t]] <- data.table(samp = s, type = t, rank = seq_along(top), gene = rownames(cpX)[top], cp10k_type = mi[top], cp10k_other_deep = mo[top],
                             cp10k_random = mR[top], log2fc_vs_deep = f_deep[top], log2fc_vs_random = f_ref[top], detection = di[top])
    ## top share genes (what fills the cell), whatever their specificity
    tg <- head(order(-mi), 5)
    types[[t]] <- deep[w, .(samp = s, type = t, cells = .N, share_of_deep = .N / nrow(deep), median_depth0 = as.numeric(median(depth0)),
                            median_area = median(Area.um2), median_density = median(density), defect = mean(is_defect),
                            chemo50 = mean(chemo_ct >= 50), chemo10 = mean(chemo_ct >= 10),
                            lineage_top = paste(head(names(sort(table(lineage), decreasing = TRUE)), 3), sprintf("%.0f%%", 100 * head(sort(prop.table(table(lineage)), decreasing = TRUE), 3)), collapse = ", "),
                            insitu_top = paste(head(names(sort(table(insitu_label), decreasing = TRUE)), 2), sprintf("%.0f%%", 100 * head(sort(prop.table(table(insitu_label)), decreasing = TRUE), 2)), collapse = ", "),
                            region_top = paste(head(names(sort(table(region), decreasing = TRUE)), 2), sprintf("%.0f%%", 100 * head(sort(prop.table(table(region)), decreasing = TRUE), 2)), collapse = ", "),
                            median_d_hot_um = median(d_hot_um, na.rm = TRUE),
                            top_markers = paste(head(marks[[t]]$gene, 10), collapse = " "),
                            top_content = paste(sprintf("%s %.0f", rownames(cpX)[tg], mi[tg]), collapse = ", "))]
  }
  cells[[s]] <- deep[, .(cell_id, samp, type, depth0, Area.um2, density, is_defect, chemo_ct, lineage, insitu_label, region, x_slide_mm, y_slide_mm, umap1, umap2)]
  png(file.path(OUT, "qa", sprintf("umap_%s.png", s)), 1400, 700, res = 110)
  par(mfrow = c(1, 2), mar = c(3, 3, 2, 1))
  pal <- grDevices::hcl.colors(length(unique(deep$type)), "Dark 3")
  ti <- as.integer(factor(deep$type))
  plot(deep$umap1, deep$umap2, col = pal[ti], pch = 16, cex = 0.3, xlab = "", ylab = "", main = sprintf("%s top 1%% depth0: types", s))
  ct <- deep[, .(x = median(umap1), y = median(umap2)), by = type]; text(ct$x, ct$y, sub(".*_", "", ct$type), font = 2)
  plot(deep$umap1, deep$umap2, col = ifelse(deep$chemo_ct >= 50, "#b03a2e", ifelse(deep$is_defect, "#2f9e8f", "grey75")), pch = 16, cex = 0.3,
       xlab = "", ylab = "", main = "red chemo >= 50, teal defect (cluster i)")
  dev.off()
  rm(X, R, cpX, cpR, L1, Z); gc()
}
TY <- rbindlist(types); MK <- rbindlist(marks)
fwrite(TY, file.path(OUT, "deep_types.csv")); fwrite(MK, file.path(OUT, "deep_type_markers.csv"))
fwrite(rbindlist(cells), file.path(OUT, "deep_cells.csv.gz"))
for (r in seq_len(nrow(TY))) with(TY[r], say("%s %4d (%4.1f%%) depth %5.0f area %4.0f dens %4.1f defect %3.0f%% chemo>=50 %3.0f%% | %s | %s | %s | markers: %s | content: %s",
  type, cells, 100 * share_of_deep, median_depth0, median_area, median_density, 100 * defect, 100 * chemo50, lineage_top, insitu_top, region_top, top_markers, top_content))
writeLines(LOG, file.path(OUT, "verdict.txt"))
