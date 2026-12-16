## Render scripts/59_summary_report.Rmd -> output/59_summary/step59_he_niche.html
## (step 59: H&E neighbourhoods of round-1 pass / rejected / control seeds; INTERNAL, not for the reviewer). cwd = the data folder:
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2 && sbatch --mem=8G --time=0:20:00 \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/render_59_summary.R
REPO <- Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
dir.create("output/59_summary", recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(REPO, "scripts/59_summary_report.Rmd"),
                  output_file = "step59_he_niche.html",
                  output_dir = normalizePath("output/59_summary"), intermediates_dir = normalizePath("output/59_summary"),
                  knit_root_dir = normalizePath("."), quiet = FALSE)
cat("rendered output/59_summary/step59_he_niche.html\n")
