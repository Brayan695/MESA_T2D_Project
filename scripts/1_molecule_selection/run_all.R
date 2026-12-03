# Runs Step 1 (molecule selection) in order and joins the step summaries into one file.
#
# usage: Rscript scripts/1_molecule_selection/run_all.R <data folder> <output folder>
#        e.g. Rscript scripts/1_molecule_selection/run_all.R data output/molecule_selection

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "1_molecule_selection")
})
source(file.path(here, "load.R"))                      # setup + data + molecule sets (writes summary/0_overview.txt)
steps <- c("1_population", "2_molecules", "3_fit_models", "4_summaries", "5_figures", "6_export_selected")
for (s in steps) source(file.path(here, paste0(s, ".R")))
with_summary <- c("0_overview", "1_population", "2_molecules", "3_fit_models", "4_summaries")
parts <- lapply(with_summary, function(s) c(readLines(file.path(out, "summary", paste0(s, ".txt"))), ""))
writeLines(unlist(parts), file.path(out, "step1_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("done:", file.path(out, "step1_summary.txt"), "\n")
