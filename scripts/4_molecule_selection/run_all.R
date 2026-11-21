# Runs Step 1 (molecule selection) in order and joins the step summaries into one file.
#
# usage: Rscript scripts/4_molecule_selection/run_all.R <data folder> <output folder>
#        e.g. Rscript scripts/4_molecule_selection/run_all.R data output/molecule_selection

here <- local({ f <- grep("^--file=", commandArgs(), value = TRUE); if (length(f)) dirname(sub("^--file=", "", f[1])) else "." })
source(file.path(here, "load.R"))                      # setup + data + molecule sets (writes summary/0_overview.txt)
steps <- c("1_population", "2_molecules", "3_fit_models", "4_summaries", "5_figures")
for (s in steps) source(file.path(here, paste0(s, ".R")))
with_summary <- c("0_overview", "1_population", "2_molecules", "3_fit_models", "4_summaries")
parts <- lapply(with_summary, function(s) c(readLines(file.path(out, "summary", paste0(s, ".txt"))), ""))
writeLines(unlist(parts), file.path(out, "step1_summary.txt"))
cat("done:", file.path(out, "step1_summary.txt"), "\n")
