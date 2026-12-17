## Render scripts/13_summary_report.Rmd -> output/13_summary/IB1_summary.html
## Filename is stable on purpose: CLAUDE.md and both later reports point at it. The revision
## is signalled by the dated banner and subtitle inside the document, not by a new filename.
## Run from the data folder ($P3_ROOT); the Rmd and its methods child are read from $P3_CODE.
REPO <- Sys.getenv("P3_CODE", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")  # code clone; data paths are relative to the cwd, $P3_ROOT
dir.create("output/13_summary", recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(REPO, "scripts/13_summary_report.Rmd"),
                  output_file = "IB1_summary.html",
                  output_dir  = normalizePath("output/13_summary"), intermediates_dir = normalizePath("output/13_summary"),
                  knit_root_dir = normalizePath("."),
                  quiet = FALSE)
cat("rendered output/13_summary/IB1_summary.html\n")
