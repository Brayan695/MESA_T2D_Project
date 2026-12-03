# Installs the R packages the analysis needs (only those not yet installed) and prints the versions in use.
#   Rscript install_packages.R
# Versions used for the report (R 4.6.1, macOS): data.table 1.18.6.1, ggplot2 4.0.3, patchwork 1.3.2,
# irlba 2.4.1, gspcr 0.9.5, readr 2.2.0, dplyr 1.2.1. 'parallel' comes with R.
# For exactly these versions: install.packages("remotes"); remotes::install_version("gspcr", "0.9.5"), and so on.

pkgs <- c("data.table", "ggplot2", "patchwork", "irlba", "gspcr", "readr", "dplyr")
new <- setdiff(pkgs, rownames(installed.packages()))
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
cat(R.version.string, "\n")
for (p in pkgs) cat(sprintf("%-11s %s\n", p, as.character(packageVersion(p))))
