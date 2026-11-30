## Render scripts/42_summary_report.Rmd -> output/42_summary/pathology_review_followup.html
## (steps 39-41 pathology-review follow-up; INTERNAL, not for the reviewer). cwd = the data folder:
##   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2 && sbatch --mem=8G --time=0:20:00 \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/run_rscript.sh \
##     ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/render_42_summary.R
REPO <- Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
dir.create("output/42_summary", recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(REPO, "scripts/42_summary_report.Rmd"),
                  output_file = "pathology_review_followup.html",
                  output_dir = normalizePath("output/42_summary"), intermediates_dir = normalizePath("output/42_summary"),
                  knit_root_dir = normalizePath("."), quiet = FALSE)
cat("rendered output/42_summary/pathology_review_followup.html\n")
