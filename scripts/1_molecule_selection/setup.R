# Step 1 molecule selection, shared setup: packages, arguments, constants and small helpers.
# Sourced by load.R; not meant to be run on its own.
#
# whole pipeline:  Rscript scripts/1_molecule_selection/run_all.R <data folder> <output folder>
# one step:        Rscript scripts/1_molecule_selection/5_figures.R <data folder> <output folder>
#
# Every script writes per-molecule tables, counts and figures only; no participant-level data.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
# defaults (project folder as working directory, e.g. via MESA_T2D_Project.Rproj): $MESA_DATA_DIR or data/ and output/molecule_selection/
root <- if (length(args) >= 1) args[1] else Sys.getenv("MESA_DATA_DIR", "data")
out <- if (length(args) >= 2) args[2] else "output/molecule_selection"
options(width = 200)   # so the tables in the summary files are not wrapped
in_root <- function(...) {   # data file or folder: nested (root/<package>/<file>) or flat (root/<file>)
  p <- file.path(root, ...)
  if (file.exists(p)) p else file.path(root, basename(p))
}
for (sub in c("figures", "tables", "summary")) dir.create(file.path(out, sub), recursive = TRUE, showWarnings = FALSE)
METHODS <- c("HILIC_Pos", "Amide_Neg", "C8_Pos", "C18_Neg")
RACE <- c("1" = "White", "2" = "Chinese", "3" = "Black", "4" = "Hispanic")
SITE <- c("3" = "WFU", "4" = "COL", "5" = "JHU", "6" = "UMN", "7" = "NWU", "8" = "UCLA")
ALPHA <- 0.05          # family-wise level for the Bonferroni threshold (selection rule)
FDR_CUT <- 0.05        # FDR 5% counts reported for reference only
CORES <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 2)   # mclapply forks, so one core on Windows

# each step writes its own text summary to <out>/summary/<step>.txt; run_all.R joins them into step1_summary.txt
summary_con <- NULL
open_summary <- function(name) summary_con <<- file(file.path(out, "summary", paste0(name, ".txt")), "w")
close_summary <- function() {
  close(summary_con)
  summary_con <<- NULL
}
say <- function(...) {
  s <- paste0(...)
  cat(s, "\n", sep = "")
  if (!is.null(summary_con)) writeLines(s, summary_con)
}
show <- function(x) {
  s <- capture.output(print(x))
  cat(s, sep = "\n")
  if (!is.null(summary_con)) writeLines(s, summary_con)
}
save_table <- function(x, name) fwrite(x, file.path(out, "tables", paste0(name, ".csv")))
save_plot <- function(p, name, w, h) ggsave(file.path(out, "figures", paste0(name, ".png")), p, width = w, height = h, dpi = 150)
fmt <- function(x) paste(names(x), x, sep = " ", collapse = "; ")
S1_SETUP <- TRUE
