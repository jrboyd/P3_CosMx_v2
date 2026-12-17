## Plasma-cell review bundle, stage 1 of 3: choose the cells.
##
##   run by plasma_review_app/build/submit_build.sh <test|full>, from the DATA folder
##   (/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2), with P3_CODE pointing at the ~/repos clone.
##
## Writes $PC_APP_OUT/<size>/selection.csv: every cell the renderer may use, in priority order
## within its stratum, with `need` = how many of that stratum the bundle wants. Strata carry
## BACKUPS (the renderer drops windows that are off-canvas, blank, or overlap a window already
## taken; plasma cells cluster, so overlap rejections are common), so `need` is a target.
##
## Population: defect-free, matched-tier cells with a step-19 cluster label (confidence ==
## "high", i.e. clustered, not rescued by projection). The callers:
##   argmax  output/19_celltypes celltype_argmax == "PC" (step 16's narrow marker set, no light chains)
##   cluster output/19_celltypes celltype_cluster == "Plasma cell" (whole-transcriptome clustering)
##   own Ig  the cell's own count of the seven plasma genes of the Ben Lee demo figure
##           (IGKC, IGLC1/2, IGHG1/2, IGHA1, IGHM, JCHAIN, MZB1), from the step-01 BPCells matrix.
##
## Strata, per slide (IB1 and RB1):
##   both_ig       argmax PC AND cluster PC AND own Ig >= 20 (the demo figure's centre-cell rule)
##   argmax_only   argmax PC, cluster not PC
##   cluster_only  cluster PC, argmax not PC -- the tier most exposed to light-chain leakage
##                 (CLAUDE.md facts 6-7; output/19_celltypes/pc_halo_test.csv)
##   control       neither caller PC, matched to a random PC-stratum cell of the same slide on
##                 area (+/-10%) and depth (nCount, +/-15%); nearest cell if the box is empty.
## Within each stratum the order is random (seeded), NOT ranked by Ig: the score is read
## against own Ig afterwards, as a continuous covariate, from the key.
##
## Range cells: 256 random matched-tier cells per slide on their own seed (the HRS app's rule),
## so the display range does not depend on which cells are reviewed or the bundle size.
suppressPackageStartupMessages({ library(data.table); library(BPCells) })
REPO <- Sys.getenv("P3_CODE", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
source(file.path(REPO, "scripts/lib/cosmx_tiff.R"))

SIZE <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "test"
NEED <- c(test = 6L, full = 20L)[[SIZE]]
stopifnot(!is.na(NEED))
OUT <- file.path(Sys.getenv("PC_APP_OUT", "plasma_review_app/output"), SIZE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
BACKUP <- 8L                                   # candidates drawn per needed slot
IG_MIN <- 20L
SLIDE <- c(IB1 = 2L, RB1 = 1L)                 # c_2_ = IB1, c_1_ = RB1 (CLAUDE.md)
FLAT <- "input/CosMx/export1/flatFiles"
PC_GENES <- c("IGKC", "IGLC1/2", "IGHG1/2", "IGHA1", "IGHM", "JCHAIN", "MZB1")

## ---- population ----------------------------------------------------------------------
lab <- fread("output/19_celltypes/all_cells_celltypes.csv.gz",
             select = c("cell_id", "samp", "celltype_argmax", "confidence", "celltype_cluster",
                        "cluster_status", "halo_suspect"))
reg <- fread(cmd = "zcat output/16_regions/matched/cell_regions.csv.gz",
             select = c("cell_id", "samp", "fov_id", "is_defect", "tier_matched",
                        "Area.um2", "nCount_RNA"))
pop <- merge(reg[tier_matched == TRUE & is_defect == FALSE], lab[confidence == "high"],
             by = c("cell_id", "samp"))
pop[, `:=`(arg_pc = celltype_argmax == "PC", clu_pc = celltype_cluster == "Plasma cell")]
cat("population (defect-free, matched tier, clustered):\n")
print(pop[, .N, by = .(samp, arg_pc, clu_pc)][order(samp, -arg_pc, -clu_pc)])

## ---- own plasma-gene counts (only the cells that can be drawn, to keep the read small) --
set.seed(2612)
pc_pool <- pop[arg_pc | clu_pc]
ctrl_pool <- pop[!arg_pc & !clu_pc & nCount_RNA > 0]
counts <- rbindlist(lapply(names(SLIDE), function(s) {
  M <- open_matrix_dir(sprintf("output/01_import_v1/seuratObject_%s_BPCells_count_matrix", s))
  stopifnot(all(PC_GENES %in% rownames(M)))
  ids <- intersect(pc_pool[samp == s]$cell_id, colnames(M))
  stopifnot(length(ids) == nrow(pc_pool[samp == s]))
  X <- as.matrix(M[PC_GENES, ids])
  chk <- sample(ids, min(300L, length(ids)))     # the matrix must be the one nCount came from
  stopifnot(all(colSums(as.matrix(M[, chk])) == pop[match(chk, cell_id)]$nCount_RNA))
  d <- data.table(cell_id = ids, t(X))
  setnames(d, PC_GENES, c("IGKC", "IGLC", "IGHG", "IGHA1", "IGHM", "JCHAIN", "MZB1"))
  d
}))
counts[, pc_tx := IGKC + IGLC + IGHG + IGHA1 + IGHM + JCHAIN + MZB1]
pc_pool <- merge(pc_pool, counts, by = "cell_id")

pc_pool[, stratum_kind := fifelse(arg_pc & clu_pc, fifelse(pc_tx >= IG_MIN, "both_ig", "both_lowig"),
                           fifelse(arg_pc, "argmax_only", "cluster_only"))]
cat("\nPC-called cells by evidence (both_lowig is NOT reviewed; listed for the record):\n")
print(pc_pool[, .(cells = .N, med_pc_tx = median(pc_tx), med_area = median(Area.um2),
                  med_depth = median(nCount_RNA)), by = .(samp, stratum_kind)][order(samp, stratum_kind)])

draw <- function(d, n) {
  d <- d[sample(.N)][seq_len(min(.N, n * BACKUP))]
  d[, priority := seq_len(.N)]
}
cand <- pc_pool[stratum_kind != "both_lowig",
                draw(.SD, NEED), by = .(samp, stratum_kind)]
cand[, `:=`(kind = "plasma_call", stratum = paste0(samp, "_", stratum_kind), need = NEED,
            matched_to = NA_character_, match_dist = NA_real_)]
short <- cand[, .N, by = stratum][N < NEED * 2]
if (nrow(short)) { cat("\nthin strata (fewer than 2x need):\n"); print(short) }

## ---- matched controls ----------------------------------------------------------------
match_controls <- function(s) {
  ref <- cand[samp == s & priority <= need]     # the PC cells the bundle shows first
  pool <- ctrl_pool[samp == s]
  got <- character(0)
  out <- vector("list", NEED * BACKUP)
  for (i in seq_along(out)) {
    r <- ref[sample(.N, 1)]
    free <- pool[!cell_id %chin% got]
    la <- log(free$Area.um2 / r$Area.um2); ld <- log(free$nCount_RNA / r$nCount_RNA)
    inbox <- which(abs(la) < 0.10 & abs(ld) < 0.15)
    j <- if (length(inbox)) inbox[sample.int(length(inbox), 1)] else which.min((la / 0.10)^2 + (ld / 0.15)^2)
    c1 <- free[j]
    got <- c(got, c1$cell_id)
    out[[i]] <- c1[, .(cell_id, samp, fov_id, Area.um2, nCount_RNA, celltype_argmax, celltype_cluster,
                       cluster_status, halo_suspect, arg_pc, clu_pc, matched_to = r$cell_id,
                       match_dist = round(sqrt((la[j] / 0.10)^2 + (ld[j] / 0.15)^2), 2),
                       in_box = length(inbox) > 0)]
  }
  d <- rbindlist(out)
  d[, `:=`(kind = "control", stratum_kind = "control", stratum = paste0(s, "_control"),
           need = NEED, priority = seq_len(.N))]
}
ctrl <- rbind(match_controls("IB1"), match_controls("RB1"))
cat(sprintf("\ncontrols outside the +/-10%% area, +/-15%% depth box (nearest used): %d of %d\n",
            sum(!ctrl$in_box), nrow(ctrl)))
ctrl[, in_box := NULL]
## controls' own Ig, for the key (a control with high Ig is worth knowing about)
cc <- rbindlist(lapply(names(SLIDE), function(s) {
  M <- open_matrix_dir(sprintf("output/01_import_v1/seuratObject_%s_BPCells_count_matrix", s))
  ids <- ctrl[samp == s]$cell_id
  d <- data.table(cell_id = ids, t(as.matrix(M[PC_GENES, ids])))
  setnames(d, PC_GENES, c("IGKC", "IGLC", "IGHG", "IGHA1", "IGHM", "JCHAIN", "MZB1"))
  d
}))
cc[, pc_tx := IGKC + IGLC + IGHG + IGHA1 + IGHM + JCHAIN + MZB1]
ctrl <- merge(ctrl, cc, by = "cell_id")

## ---- range cells (own seed; identical in every bundle) ---------------------------------
N_RANGE <- 256L
set.seed(2613)
setorder(reg, samp, cell_id)
rng <- reg[tier_matched == TRUE & is_defect == FALSE][, .SD[sample(.N, N_RANGE)], by = samp]
rng <- rng[, .(cell_id, samp, fov_id, Area.um2, nCount_RNA)]
rng[, `:=`(kind = "range", stratum_kind = "range", stratum = paste0(samp, "_range"),
           need = N_RANGE, priority = seq_len(.N)), by = samp]

## ---- canvas px from FOV-local centroids (analytic transform; CLAUDE.md "Images") -------
sel <- rbind(cand, ctrl, rng, fill = TRUE)
xy <- rbindlist(lapply(names(SLIDE), function(s) {
  m <- fread(file.path(FLAT, s, paste0(s, "_metadata_file.csv.gz")),
             select = c("fov", "cell_ID", "CenterX_local_px", "CenterY_local_px"))
  m[, cell_id := sprintf("c_%d_%d_%d", SLIDE[[s]], fov, cell_ID)]
  m <- m[cell_id %chin% sel[samp == s]$cell_id]
  p <- cosmx_local_to_px(s, m$fov, m$CenterX_local_px, m$CenterY_local_px)
  m[, .(cell_id, X_px = p$X_px, Y_px = p$Y_px)]
}))
n0 <- nrow(sel)
sel <- merge(sel, xy, by = "cell_id")
stopifnot(nrow(sel) == n0, !anyNA(sel$X_px))

keep <- c("cell_id", "samp", "fov_id", "kind", "stratum_kind", "stratum", "need", "priority",
          "X_px", "Y_px", "Area.um2", "nCount_RNA", "celltype_argmax", "celltype_cluster",
          "cluster_status", "halo_suspect", "pc_tx", "IGKC", "IGLC", "IGHG", "IGHA1", "IGHM",
          "JCHAIN", "MZB1", "matched_to", "match_dist")
sel <- sel[, ..keep]
setorder(sel, samp, kind, stratum, priority)
fwrite(sel, file.path(OUT, "selection.csv"))

cat(sprintf("\n%s: wrote %d rows to %s\n", SIZE, nrow(sel), OUT))
print(sel[, .(rows = .N, need = need[1], med_area = median(Area.um2), med_depth = median(nCount_RNA),
              med_pc_tx = median(pc_tx)), by = .(samp, kind, stratum)])
