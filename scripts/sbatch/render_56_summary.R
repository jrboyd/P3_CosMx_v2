## Render scripts/56_summary_report.Rmd -> output/56_summary/step56_hoptimus.html
## (step 56: H-optimus-0 embeddings of the H&Es vs CosMx and across stain batches). cwd = the data folder:
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2 && sbatch --mem=8G --time=0:20:00 \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/render_56_summary.R
REPO <- Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
dir.create("output/56_summary", recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(REPO, "scripts/56_summary_report.Rmd"),
                  output_file = "step56_hoptimus.html",
                  output_dir = normalizePath("output/56_summary"), intermediates_dir = normalizePath("output/56_summary"),
                  knit_root_dir = normalizePath("."), quiet = FALSE)
cat("rendered output/56_summary/step56_hoptimus.html\n")
