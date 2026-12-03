# Section 2: missingness. Proteins measured only in Batch 1; metabolites not reported in every project; how much is
# missing within the working set, per metabolite and per person. (The sets themselves are defined in load.R.)
# Outputs: table 2_metab_features_by_method.csv, figure 2_missingness.png, summary/2_missingness.txt

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "0_omics_data_checks")
})
if (!exists("EDA_LOADED")) source(file.path(here, "load.R"))
open_summary("2_missingness")

say("## 2. Missingness")
say(sprintf("proteins: %d; with missing values: %d; measured only in Batch 1: %d; complete: %d",
            ncol(P), sum(pmiss > 0), sum(b1only), sum(pmiss == 0)))
say("proteins by panel: ", fmt(sort(table(panel), decreasing = TRUE)))
say("Batch-1-only proteins by panel: ", fmt(sort(table(panel[b1only]), decreasing = TRUE)))

not_in <- apply(meas, 1, function(v) paste(colnames(meas)[!v], collapse = " + "))
say(sprintf("metabolite features: %d; named: %d; internal standards: %d; named without internal standards: %d",
            nrow(info), sum(info$named), sum(info$istd), length(use)))
say("  not measured in a project (named): ", fmt(colSums(!meas)), "; measured in all three projects (the working set): ", sum(in_all))
say("    not measured in all three, by method: ", fmt(table(paste(fm$method, "not in", not_in)[!in_all])))
say(sprintf(paste("  working set (%d, %d unique names): missing >= 20%%: %d; >= 50%%: %d; >= 80%%: %d;",
                  "worst project >= 20%% missing: %d; used for the PCA in section 4 (< 20%% missing): %d"),
            sum(keep), uniqueN(fm$name[keep]), sum(keep & mall >= 0.2), sum(keep & mall >= 0.5), sum(keep & mall >= 0.8),
            sum(keep & apply(mproj, 1, max) >= 0.2), sum(pca_set)))
cnt <- function(f) as.vector(table(factor(f, levels = METHODS)))
per <- data.table(method = METHODS, features = cnt(info$method), named = cnt(info[named == TRUE, method]),
                  internal_std = cnt(info[istd == TRUE, method]), named_no_istd = cnt(fm$method),
                  in_all_projects = cnt(fm$method[keep]), missing_ge_20pct = cnt(fm$method[keep & mall >= 0.2]),
                  pca_set = cnt(fm$method[pca_set]))
show(per)
save_table(per, "2_metab_features_by_method")
smiss <- rowMeans(is.na(Xk))
no_amide_miss <- if (any(no_amide)) sprintf("%.3f-%.3f", min(smiss[no_amide]), max(smiss[no_amide])) else "none"
say(sprintf("  per person, missing among the working set: median %.3f, max %.3f; the people with no Amide_Neg data: %s",
            median(smiss), max(smiss), no_amide_miss))
say("  per person, median by project: ", fmt(round(tapply(smiss, proj, median), 3)))

p <- ggplot(data.table(method = factor(fm$method[keep], levels = METHODS), missing = mall[keep]), aes(missing)) +
  geom_histogram(bins = 40) +
  geom_vline(xintercept = 0.2, linetype = 2, colour = "orange") +
  facet_wrap(~method, nrow = 1, scales = "free_y") +
  labs(title = "Metabolites measured in all three projects: fraction missing (line at 20%)", x = "fraction missing",
       y = "metabolites") +
  ggplot(data.table(missing = smiss), aes(missing)) + geom_histogram(bins = 40) +
  labs(title = "Per person", x = "fraction missing", y = "people") +
  plot_layout(widths = c(4, 1))
save_plot(p, "2_missingness", 19, 3.8)
close_summary()
