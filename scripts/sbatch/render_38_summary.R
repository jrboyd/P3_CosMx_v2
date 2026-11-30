## Render scripts/38_summary_report.Rmd -> output/38_summary/pathology_review_round1.html
## Run by scripts/sbatch/38_submit.sh after the ingest and the analysis; cwd = the data folder.
REPO <- Sys.getenv("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
dir.create("output/38_summary", recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(REPO, "scripts/38_summary_report.Rmd"),
                  output_file = "pathology_review_round1.html",
                  output_dir  = normalizePath("output/38_summary"),
                  intermediates_dir = normalizePath("output/38_summary"),
                  knit_root_dir = normalizePath("."),
                  quiet = FALSE)
cat("rendered output/38_summary/pathology_review_round1.html\n")
## Reader-facing short version (for the reviewing pathologist): same tables, detail withheld.
rmarkdown::render(file.path(REPO, "scripts/38_reader_summary.Rmd"),
                  output_file = "pathology_review_round1_reader.html",
                  output_dir  = normalizePath("output/38_summary"),
                  intermediates_dir = normalizePath("output/38_summary"),
                  knit_root_dir = normalizePath("."),
                  quiet = FALSE)
cat("rendered output/38_summary/pathology_review_round1_reader.html\n")
