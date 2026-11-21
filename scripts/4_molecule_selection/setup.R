# Step 1 molecule selection, shared setup: packages, arguments, constants and small helpers.
# Sourced by load.R; not meant to be run on its own.
#
# whole pipeline:  Rscript scripts/4_molecule_selection/run_all.R <data folder> <output folder>
# one step:        Rscript scripts/4_molecule_selection/5_figures.R <data folder> <output folder>
#
# Every script writes per-molecule tables, counts and figures only; no participant-level data.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript <script> <data folder> <output folder>")
root <- args[1]
out <- args[2]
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
CORES <- max(1, detectCores() - 2)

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
