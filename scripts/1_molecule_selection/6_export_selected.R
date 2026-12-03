# Step 1f: hand the selected molecules to Step 2. Writes the two lists that scripts/2_t2d_cohort reads:
#   <data folder>/selected_proteins.csv     feature (OlinkID), name, panel, bmi_label, direction, attenuation, OR, p
#   <data folder>/selected_metabolites.csv  feature (<method>_<row>), name, method, compound_id, hmdb_id, bmi_label,
#                                           direction, attenuation, OR, p
# compound_id (Compound_ID_X01, or MRM_Transition for Amide_Neg) and the name are what Step 2 uses to find the same
# metabolite in the Exam 5 and 6 files, whose row order differs from Exam 1.
# An existing list is copied to <name>.previous.csv before it is replaced, so an earlier selection is never lost.
# These are molecule lists only (no participant data).

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "1_molecule_selection")
})
if (!exists("S1_LOADED")) source(file.path(here, "load.R"))   # metabolite compound IDs (info)
if (!exists("res")) res <- fread(file.path(out, "tables", "step1_results.csv"))

sel <- res[selected == TRUE]
cols <- c("feature", "name", "bmi_label", "direction", "attenuation", "OR", "p")
sp <- sel[platform == "protein", c(cols[1:2], "panel", cols[-(1:2)]), with = FALSE]
sm <- sel[platform != "protein", c(cols, "platform"), with = FALSE]
setnames(sm, "platform", "method")
sm <- merge(sm, info[, .(feature, compound_id, hmdb_id)], by = "feature", all.x = TRUE, sort = FALSE)
setcolorder(sm, c("feature", "name", "method", "compound_id", "hmdb_id"))
setorder(sp, p)
setorder(sm, p)

write_list <- function(x, file) {
  path <- file.path(root, file)
  if (file.exists(path)) file.copy(path, sub("\\.csv$", ".previous.csv", path), overwrite = TRUE)
  fwrite(x, path)
  cat("wrote", path, "(", nrow(x), "molecules )\n")
}
write_list(sp, "selected_proteins.csv")
write_list(sm, "selected_metabolites.csv")
