# Step 1b: the molecule matrix for the Step 1 people. Proteins as NPX; metabolites with zeros and negatives set to
# missing, then log2; every molecule standardized over the Step 1 people (so coefficients are per SD). Also the
# per-molecule description table (platform, panel, name, missing %).
# Output: summary/2_molecules.txt (counts only); the matrix stays in memory for the model fits.

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "1_molecule_selection")
})
if (!exists("pp")) source(file.path(here, "1_population.R"))
open_summary("2_molecules")

Pm <- P_all[match(people, ids_all), prot_keep, drop = FALSE]
Xm <- X_all[match(people, ids_all), metab_keep, drop = FALSE]
Xm[which(Xm <= 0)] <- NA
Xm <- log2(Xm)
Z <- cbind(Pm, Xm)
rm(P_all, X_all, Pm, Xm, metab)
invisible(gc())
Z <- scale(Z)                                            # per SD, over the Step 1 people
feat <- rbind(data.table(feature = prot_keep, platform = "protein",
                         name = assays$Assay[match(prot_keep, assays$OlinkID)], panel = assays$Panel[match(prot_keep, assays$OlinkID)]),
              info[match(metab_keep, feature), .(feature, platform = method, name, panel = method)])
feat[, missing_pct := round(100 * colMeans(is.na(Z[, feature])), 1)]
say("## Molecules")
say(sprintf("molecules tested: %d (%d proteins, %d metabolites); missing >= 20%% among the Step 1 people: %d",
            nrow(feat), sum(feat$platform == "protein"), sum(feat$platform != "protein"), sum(feat$missing_pct >= 20)))
close_summary()
