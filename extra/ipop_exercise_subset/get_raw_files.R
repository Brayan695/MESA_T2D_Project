# =============================================================================
# Download the open-access iPOP exercise subset (36 people; proteomics,
# metabolomics, lipidomics) used by 01_build_and_explore.R.
#
# Source: github.com/gmiaslab/TemporalMultiomicsDiabetes (MIT license)
# Output: raw/ in this folder
#
# Base R only. Run from this folder:  Rscript get_raw_files.R
# =============================================================================
options(timeout = 1200)

gh = "https://raw.githubusercontent.com/gmiaslab/TemporalMultiomicsDiabetes/main/data/"
dir.create("raw", showWarnings = FALSE)

files = c("Proteomics.csv", "Metabolomics.csv", "Lipidomics.csv", "SubjectInfo.csv",
          "SubjectClass.csv", "addInfo.csv", "clinical_tests.txt", "VisitSchedules.csv")
for (f in files) {
  dest = file.path("raw", f)
  if (file.exists(dest) && file.size(dest) > 0) { message("Already have ", f); next }
  message("Downloading ", f, " ...")
  download.file(paste0(gh, f), dest, mode = "wb", quiet = TRUE)
}
