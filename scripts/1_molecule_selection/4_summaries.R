# Step 1d: counts and summary tables from the per-molecule results: selected by data type and method, BMI labels,
# attenuation, top 20 proteins and metabolites, the branched-chain amino acid check, selected proteins by panel.
# Run on its own it reads tables/step1_results.csv, so it needs no refit.
# Output: tables/step1_counts.csv, summary/4_summaries.txt

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "1_molecule_selection")
})
if (!exists("res")) {
  if (!exists("S1_SETUP")) source(file.path(here, "setup.R"))
  res <- fread(file.path(out, "tables", "step1_results.csv"))
  bonf <- ALPHA / nrow(res)
}
open_summary("4_summaries")

say(sprintf("## Selection: main model (no BMI) with p < %.2g (Bonferroni, %.2f / %d tests). FDR < %.0f%% counts kept for reference.",
            bonf, ALPHA, nrow(res), 100 * FDR_CUT))
res[, group := fifelse(platform == "protein", "protein", "metabolite")]
counts <- res[, .(tested = .N, selected = sum(selected),
                  bmi_dependent = sum(bmi_label == "BMI-dependent"), bmi_independent = sum(bmi_label == "BMI-independent"),
                  higher_is_risk = sum(selected & beta > 0), higher_is_protective = sum(selected & beta < 0),
                  bonferroni_bmi_model = sum(bonferroni_bmi), fdr5_main = sum(fdr5_main), fdr5_bmi_model = sum(fdr5_bmi)), by = group]
show(counts)
save_table(counts, "step1_counts")
show(res[platform != "protein", .(tested = .N, selected = sum(selected), bmi_dependent = sum(bmi_label == "BMI-dependent")), by = platform])
say(sprintf("median attenuation of the log odds ratio once BMI is added, among selected: proteins %.2f, metabolites %.2f",
            res[selected & group == "protein", median(attenuation)], res[selected & group == "metabolite", median(attenuation)]))
say(sprintf("below the threshold only in the BMI model (not selected): %d", sum(!res$selected & res$bonferroni_bmi)))
say(sprintf("selected metabolites with >= 20%% missing (mostly exogenous compounds): %d", sum(res$selected & res$platform != "protein" & res$missing_pct >= 20)))
dup <- res[platform != "protein" & selected, .N, by = name][N > 1]
say(sprintf("selected metabolite names measured by two methods and selected in both: %d", nrow(dup)))
say("")
say("## Top 20 proteins (main model)")
show(res[platform == "protein"][1:20, .(name, panel, OR = round(OR, 2), ci = sprintf("%.2f-%.2f", ci_low, ci_high), p = signif(p, 2),
                                         OR_bmi = round(OR_bmi, 2), p_bmi = signif(p_bmi, 2), bmi_label)])
say("")
say("## Top 20 metabolites (main model)")
show(res[platform != "protein"][1:20, .(name, method = platform, OR = round(OR, 2), ci = sprintf("%.2f-%.2f", ci_low, ci_high),
                                         p = signif(p, 2), OR_bmi = round(OR_bmi, 2), p_bmi = signif(p_bmi, 2), bmi_label)])
say("")
say("## Positive control: branched-chain amino acids (Wang et al. 2011, Nature Medicine)")
show(res[grepl("leucine|valine", name, ignore.case = TRUE), .(name, method = platform, OR = round(OR, 2), p = signif(p, 2),
                                                               OR_bmi = round(OR_bmi, 2), p_bmi = signif(p_bmi, 2), bmi_label)])
say("")
say("## Selected proteins by Olink panel")
show(res[platform == "protein", .(tested = .N, selected = sum(selected), bmi_dependent = sum(bmi_label == "BMI-dependent")), by = panel][order(-selected)])
close_summary()
