# Multi-omics EDA, shared setup: packages, arguments, constants and small helpers.
# Sourced by load.R; not meant to be run on its own.
#
# whole pipeline:  Rscript scripts/0_omics_data_checks/run_all.R <data folder> <output folder>
# one section:     Rscript scripts/0_omics_data_checks/2_missingness.R <data folder> <output folder>
#
# Every script writes summaries, tables and figures only; no participant IDs or row-level values.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(irlba)
})

args <- commandArgs(trailingOnly = TRUE)
# defaults (project folder as working directory, e.g. via MESA_T2D_Project.Rproj): $MESA_DATA_DIR or data/ and output/omics_data_checks/
root <- if (length(args) >= 1) args[1] else Sys.getenv("MESA_DATA_DIR", "data")
out <- if (length(args) >= 2) args[2] else "output/omics_data_checks"
options(width = 200)   # so the tables in the summary files are not wrapped
in_root <- function(...) {   # data file or folder: nested (root/<package>/<file>) or flat (root/<file>)
  p <- file.path(root, ...)
  if (file.exists(p)) p else file.path(root, basename(p))
}
for (sub in c("figures", "tables", "summary")) dir.create(file.path(out, sub), recursive = TRUE, showWarnings = FALSE)
METHODS <- c("HILIC_Pos", "Amide_Neg", "C8_Pos", "C18_Neg")
RACE <- c("1" = "White", "2" = "Chinese", "3" = "Black", "4" = "Hispanic")
SITE <- c("3" = "WFU", "4" = "COL", "5" = "JHU", "6" = "UMN", "7" = "NWU", "8" = "UCLA")

# each section writes its own text summary to <out>/summary/<section>.txt; run_all.R joins them into eda_summary.txt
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
save_table <- function(x, name) {
  if (is.table(x) || is.matrix(x)) x <- data.table(as.data.frame.matrix(x), keep.rownames = "row")
  fwrite(x, file.path(out, "tables", paste0(name, ".csv")))
}
save_plot <- function(p, name, w, h) ggsave(file.path(out, "figures", paste0(name, ".png")), p, width = w, height = h, dpi = 150)
fmt <- function(x) paste(names(x), x, sep = " ", collapse = "; ")
skew <- function(v) {
  v <- v[!is.na(v)]
  d <- v - mean(v)
  mean(d^3) / mean(d^2)^1.5
}
big_legend <- guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
EDA_SETUP <- TRUE
