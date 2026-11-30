## Render only the reader-facing step-38 summary (small; cwd = the data folder).
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2 && sbatch --mem=4G --time=0:15:00 \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/render_38_reader.R
REPO <- Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
rmarkdown::render(file.path(REPO, "scripts/38_reader_summary.Rmd"),
                  output_file = "pathology_review_round1_reader.html",
                  output_dir = normalizePath("output/38_summary"), intermediates_dir = normalizePath("output/38_summary"),
                  knit_root_dir = normalizePath("."), quiet = FALSE)
