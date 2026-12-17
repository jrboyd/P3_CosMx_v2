## Re-render steps 13, 16, 17 after the methods/caption pass. Run from the data folder ($P3_ROOT);
## the Rmds and their methods child are read from the code clone ($P3_CODE).
REPO <- Sys.getenv("P3_CODE", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
for (x in list(c("13_summary_report.Rmd","output/13_summary","IB1_summary.html"),
               c("16_summary_report.Rmd","output/16_summary","step16_FL_comparison.html"),
               c("17_summary_report.Rmd","output/17_summary","step17_PD1_PDL1.html"))) {
  dir.create(x[2], recursive = TRUE, showWarnings = FALSE)
  cat("\n#### rendering", x[1], "\n")
  rmarkdown::render(file.path(REPO, "scripts", x[1]), output_file = x[3], output_dir = normalizePath(x[2]),
                    intermediates_dir = normalizePath(x[2]),
                    knit_root_dir = normalizePath("."), quiet = FALSE)
}
cat("\nall three rendered\n")
