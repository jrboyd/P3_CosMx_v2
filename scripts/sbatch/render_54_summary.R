## Render scripts/54_summary_report.Rmd -> output/54_summary/step54_55_sample_levels.html
## (steps 54-55: IHC marker levels and H&E nucleus classes per sample, beside CosMx). cwd = the data folder:
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2 && sbatch --mem=8G --time=0:20:00 \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/render_54_summary.R
REPO <- Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
dir.create("output/54_summary", recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(REPO, "scripts/54_summary_report.Rmd"),
                  output_file = "step54_55_sample_levels.html",
                  output_dir = normalizePath("output/54_summary"), intermediates_dir = normalizePath("output/54_summary"),
                  knit_root_dir = normalizePath("."), quiet = FALSE)
cat("rendered output/54_summary/step54_55_sample_levels.html\n")
