# =============================================================================
# Download the iPOP subject and visit tables used by every analysis step.
#
# Source: github.com/gmiaslab/TemporalMultiomicsDiabetes (MIT license),
#         which redistributes the open-access Stanford iPOP tables.
# Output: ../data/meta/ SubjectInfo.csv, SubjectClass.csv, VisitSchedules.csv,
#         clinical_tests.txt
#
# Base R only. Run from this folder:  Rscript get_ipop_metadata.R
# =============================================================================
options(timeout = 600)

gh = "https://raw.githubusercontent.com/gmiaslab/TemporalMultiomicsDiabetes/main/data/"
meta_dir = file.path("..", "data", "meta")
dir.create(meta_dir, recursive = TRUE, showWarnings = FALSE)

meta_files = c("SubjectInfo.csv", "SubjectClass.csv", "VisitSchedules.csv", "clinical_tests.txt")
for (f in meta_files) {
  dest = file.path(meta_dir, f)
  if (file.exists(dest) && file.size(dest) > 0) { message("Already have ", f); next }
  message("Downloading ", f, " ...")
  download.file(paste0(gh, f), dest, mode = "wb", quiet = TRUE)
}
message("Metadata saved in ", normalizePath(meta_dir))
