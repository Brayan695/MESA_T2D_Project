# Runs the whole multi-omics EDA in order and joins the section summaries into one file.
#
# usage: Rscript scripts/0_omics_data_checks/run_all.R <data folder> <output folder>
#        e.g. Rscript scripts/0_omics_data_checks/run_all.R data output/omics_data_checks

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "0_omics_data_checks")
})
source(file.path(here, "load.R"))                      # setup + data + molecule sets (writes summary/0_overview.txt)
sections <- c("1_samples_batches", "2_missingness", "3_distributions", "4_technical_factors")
for (s in sections) source(file.path(here, paste0(s, ".R")))
parts <- lapply(c("0_overview", sections), function(s) c(readLines(file.path(out, "summary", paste0(s, ".txt"))), ""))
writeLines(unlist(parts), file.path(out, "eda_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("done:", file.path(out, "eda_summary.txt"), "\n")
