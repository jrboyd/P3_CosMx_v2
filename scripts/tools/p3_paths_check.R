## p3_paths_check.R -- which code and which data does a P3 job see? Resolves every root and every path
## the code relies on, and stops if code would load from the data folder or data would be read from
## the clone. Light: no matrix or .Rds is read (seconds, <1 GB), so it is also fine on a login node.
##
##   cd "$P3_ROOT" && sbatch -p short --mem=2G --time=0:10:00 -J p3_paths \
##     --output=logs/p3_paths_%j.out --error=logs/p3_paths_%j.err \
##     $P3_CODE/scripts/sbatch/run_rscript.sh scripts/tools/p3_paths_check.R
##
## (The relative script path is deliberate: run_rscript.sh takes it from the clone, never the data folder.)
## Two roots: P3_CODE = the ~/repos clone (default below); P3_ROOT = the data folder (~/.config/repos-env.sh).

CLONE_DEFAULT <- "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2"
REPO <- Sys.getenv("P3_CODE", CLONE_DEFAULT)
ROOT <- Sys.getenv("P3_ROOT", "")
np <- function(p) normalizePath(p, mustWork = FALSE)
FAIL <- character()
chk <- function(ok, what) {
  cat(sprintf("  [%s] %s\n", if (isTRUE(ok)) " ok " else "FAIL", what))
  if (!isTRUE(ok)) FAIL <<- c(FAIL, what)
}

this <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
cat("script   ", if (length(this)) np(this) else "<interactive>", "\n")
cat("P3_CODE  ", Sys.getenv("P3_CODE", "<unset>"), "->", np(REPO), "\n")
cat("P3_ROOT  ", if (nzchar(ROOT)) ROOT else "<unset>", "->", np(ROOT), "\n")
cat("getwd()  ", getwd(), "\n")
cat("host     ", Sys.info()[["nodename"]], " job", Sys.getenv("SLURM_JOB_ID", "<none>"), "\n")
cat("commit   ", tryCatch(system2("git", c("-C", REPO, "rev-parse", "--short", "HEAD"), stdout = TRUE),
                         error = function(e) "<git failed>"), "\n\n")

cat("Roots\n")
chk(nzchar(ROOT), "P3_ROOT is set (source ~/.config/repos-env.sh)")
chk(dir.exists(file.path(REPO, ".git")), "P3_CODE is a git clone")
chk(np(REPO) != np(ROOT), "code root and data root differ")
chk(np(getwd()) == np(ROOT), "working directory is the data folder")
if (length(this)) chk(startsWith(np(this), np(REPO)), "this script was loaded from the clone")
chk(!file.exists(file.path(REPO, "output")) && !file.exists(file.path(REPO, "work_dir")),
    "no output/ or work_dir link inside the clone")

cat("\nCode (from P3_CODE)\n")
for (p in c("scripts/lib/cluster_labels.R", "scripts/lib/cosmx_tiff.R", "scripts/lib/lineage.R",
            "scripts/lib/methods_notes.Rmd", "scripts/lib/39_cluster_labels.csv", "scripts/lib/39b_cluster_labels.csv",
            "scripts/sbatch/run_rscript.sh", "scripts/sbatch/run_python.sh",
            "pathology_review_app/keys", "pathology_review_app/returns", "plasma_review_app/keys"))
  chk(file.exists(file.path(REPO, p)), p)
for (p in c("scripts/lib/cluster_labels.R", "scripts/lib/lineage.R", "scripts/lib/cosmx_tiff.R"))
  chk(tryCatch({ parse(file.path(REPO, p)); TRUE }, error = function(e) FALSE), paste("parses:", p))

cat("\nData (relative to the cwd = P3_ROOT)\n")
for (p in c("output", "logs", "input/fov_positions.csv", "input/tiff_gquants_v2.Rds",
            "output/01_import_v1", "output/03_filter_and_process/bpcells",
            "output/16_regions/matched/cell_regions.csv.gz",
            "reports/manuscript_plan.html", "pathology_review_app/output"))
  chk(file.exists(p), p)
chk(file.exists("input/CosMx/export1/flatFiles"),
    "input/CosMx -> /netfiles/volaric_research (flat files; fails during a netfiles outage)")

cat("\nExternal (read in place)\n")
for (p in c("/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python",
            "/gpfs1/pi/avolaric/files_jrboyd/envs/kronos2/bin/python",
            "/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose_models",
            "/gpfs1/home/j/r/jrboyd/miniforge3/envs/cosmx-img/bin/python",
            "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/IB1.ome.tiff"))
  chk(file.exists(p), p)

## Regression guard: no tracked code may load code relative to the cwd (that would read the data folder).
cat("\nCode in the clone loads code through P3_CODE / REPO, never relative to the cwd\n")
fs <- system2("git", c("-C", shQuote(REPO), "ls-files", shQuote(c("*.R", "*.Rmd", "*.py", "*.sh"))), stdout = TRUE)
pat <- c('source\\("scripts/', 'child="scripts/', 'render\\("scripts/', 'spec_from_file_location\\([^,]+, "scripts/',
         'files_jrboyd/P3_CosMx_v2"$', 'P3_REPO', '^DATA=/gpfs1', '^REPO=/gpfs1', 'cd "\\$\\(dirname "\\$0"\\)/\\.\\."')
hits <- character()
for (f in fs) {
  L <- readLines(file.path(REPO, f), warn = FALSE)
  L <- L[!grepl("^\\s*#", L)]
  for (p in pat) if (any(grepl(p, L))) hits <- c(hits, sprintf("%s  (%s)", f, p))
}
if (length(hits)) cat(paste0("    ", hits, "\n"), sep = "")
chk(!length(hits), sprintf("%d tracked code files scanned, %d relative code loads or hard-coded roots", length(fs), length(hits)))

cat("\n")
if (length(FAIL)) stop(length(FAIL), " check(s) failed:\n  ", paste(FAIL, collapse = "\n  "), call. = FALSE)
cat("OK: code from the clone, data from the data root\n")
