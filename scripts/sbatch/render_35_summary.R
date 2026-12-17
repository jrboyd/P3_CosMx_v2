## Render scripts/35_summary_report.Rmd -> output/35_summary/hrs_candidates.html
## Run scripts/35_report_figures.py first (downscaled figure copies the Rmd embeds).
## Run from the data folder ($P3_ROOT); the Rmd and its methods child are read from $P3_CODE.
REPO <- Sys.getenv("P3_CODE", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")  # code clone; data paths are relative to the cwd, $P3_ROOT
dir.create("output/35_summary", recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(REPO, "scripts/35_summary_report.Rmd"),
                  output_file = "hrs_candidates.html",
                  output_dir  = normalizePath("output/35_summary"), intermediates_dir = normalizePath("output/35_summary"),
                  knit_root_dir = normalizePath("."),
                  quiet = FALSE)
cat("rendered output/35_summary/hrs_candidates.html\n")
