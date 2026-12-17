## Render scripts/17_summary_report.Rmd -> output/17_summary/step17_PD1_PDL1.html
## root.dir is the project root so every rd()/img() path in the Rmd is project-relative.
## Run from the data folder ($P3_ROOT); the Rmd and its methods child are read from $P3_CODE.
REPO <- Sys.getenv("P3_CODE", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")  # code clone; data paths are relative to the cwd, $P3_ROOT
dir.create("output/17_summary", recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(REPO, "scripts/17_summary_report.Rmd"),
                  output_file = "step17_PD1_PDL1.html",
                  output_dir  = normalizePath("output/17_summary"), intermediates_dir = normalizePath("output/17_summary"),
                  knit_root_dir = normalizePath("."),
                  quiet = FALSE)
cat("rendered output/17_summary/step17_PD1_PDL1.html\n")
