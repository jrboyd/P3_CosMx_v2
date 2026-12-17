## Render scripts/16_summary_report.Rmd -> output/16_summary/step16_FL_comparison.html
## root.dir is the project root so every rd()/img() path in the Rmd is project-relative.
REPO <- Sys.getenv("P3_CODE", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")  # code clone; data paths are relative to the cwd, $P3_ROOT
dir.create("output/16_summary", recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(REPO, "scripts/16_summary_report.Rmd"),
                  output_file = "step16_FL_comparison.html",
                  output_dir  = normalizePath("output/16_summary"), intermediates_dir = normalizePath("output/16_summary"),
                  knit_root_dir = normalizePath("."),
                  quiet = FALSE)
cat("rendered output/16_summary/step16_FL_comparison.html\n")
