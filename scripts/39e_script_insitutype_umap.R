## ============================================================================
## Step 39e -- InSituType (39b) clusters drawn in the step-39 arm-A UMAP space. Plotting only.
##
## The UMAP is arm A's embedding (Pearson-residual PCA); InSituType never saw it, so where its
## clusters fall shows how the two methods' partitions relate. Names come from
## scripts/lib/39b_cluster_labels.csv (from each cluster's most specific genes, 39b clusters.csv,
## and its overlap with arm A, insitutype/crosstab_vs_armA.csv).
##
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
##   Rscript --vanilla ~/repos/.../scripts/39e_script_insitutype_umap.R      (small: ~14k rows, inline)
## ============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
REPO <- Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
OUT  <- "output/39_source_clusters/insitutype/figures"
cc <- fread("output/39_source_clusters/cells.csv.gz", select = c("cell_id", "role", "fit", "umap1", "umap2", "cl"))[fit == TRUE]
ci <- fread("output/39_source_clusters/insitutype/cells_ist.csv.gz", select = c("cell_id", "ist"))
lab <- fread(file.path(REPO, "scripts/lib/39b_cluster_labels.csv"))
d <- merge(cc, ci, by = "cell_id"); stopifnot(nrow(d) == nrow(cc), !anyNA(d$ist), all(d$ist %in% lab$ist))
d[, label := factor(lab$label[match(ist, lab$ist)], levels = lab$label)]
SURF <- "#fcfcfb"
th <- theme_minimal(base_size = 10) + theme(axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank(),
  strip.text = element_text(face = "bold", hjust = 0, size = 9), legend.position = "top", legend.justification = "left",
  plot.background = element_rect(fill = SURF, colour = NA))
bg <- d[, .(umap1, umap2)]
p1 <- ggplot(d[sample(.N)], aes(umap1, umap2)) + geom_point(data = bg, colour = "#e4e3dd", size = .15) +
  geom_point(aes(colour = role), size = .25, alpha = .7) + facet_wrap(~ label, ncol = 4) +
  scale_colour_manual(values = c(source = "#0b3d7a", control = "#c97b3c"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3))) + coord_equal() +
  labs(title = "InSituType clusters (step 39b) in the step-39 UMAP, one per panel",
       subtitle = "grey: all fit cells; blue: chemokine sources; orange: their bin-matched dim controls") + th
ggsave(file.path(OUT, "umap_insitutype_by_cluster.png"), p1, width = 11, height = 6.2, dpi = 150, bg = SURF)
cent <- d[, .(umap1 = median(umap1), umap2 = median(umap2)), by = label]
## seven categorical hues, fixed order (validated palette family used across the project's figures)
PAL <- c("#2a78d6", "#eb6834", "#1f9e89", "#0b3d7a", "#b8a03a", "#8a6bd1", "#9a9a9a")
p2 <- ggplot(d[sample(.N)], aes(umap1, umap2, colour = label)) + geom_point(size = .25, alpha = .6) +
  geom_label(data = cent, aes(label = sub(" .*", "", label)), colour = "black", size = 3.2, label.size = .15, fill = "white", alpha = .9) +
  scale_colour_manual(values = setNames(PAL, levels(d$label)), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 2)) + coord_equal() +
  labs(title = "InSituType clusters in the step-39 UMAP", subtitle = "letters at each cluster's median position") + th
ggsave(file.path(OUT, "umap_insitutype_labelled.png"), p2, width = 8, height = 7, dpi = 150, bg = SURF)
cat("wrote", file.path(OUT, c("umap_insitutype_by_cluster.png", "umap_insitutype_labelled.png")), sep = "\n")
