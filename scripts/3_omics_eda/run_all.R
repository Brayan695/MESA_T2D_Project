# Runs the whole multi-omics EDA in order and joins the section summaries into one file.
#
# usage: Rscript scripts/3_omics_eda/run_all.R <data folder> <output folder>
#        e.g. Rscript scripts/3_omics_eda/run_all.R data output/omics_eda

here <- local({ f <- grep("^--file=", commandArgs(), value = TRUE); if (length(f)) dirname(sub("^--file=", "", f[1])) else "." })
source(file.path(here, "load.R"))                      # setup + data + molecule sets (writes summary/0_overview.txt)
sections <- c("1_samples_batches", "2_missingness", "3_distributions", "4_technical_factors")
for (s in sections) source(file.path(here, paste0(s, ".R")))
parts <- lapply(c("0_overview", sections), function(s) c(readLines(file.path(out, "summary", paste0(s, ".txt"))), ""))
writeLines(unlist(parts), file.path(out, "eda_summary.txt"))
cat("done:", file.path(out, "eda_summary.txt"), "\n")
