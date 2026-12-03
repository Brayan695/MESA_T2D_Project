# Step 1e: figures from the per-molecule results: the volcano plot (every molecule; red = selected; dashed line =
# Bonferroni threshold) and the top 25 proteins and metabolites (dot = main-model OR with 95% CI, cross = OR with BMI,
# colour = BMI label). Run on its own it reads tables/step1_results.csv, so it needs no refit.
# Output: figures/step1_volcano.png, figures/step1_top25.png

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

res[, label := fifelse(platform == "protein", name, paste0(name, " (", sub("_.*", "", platform), ")"))]
n_prot <- sum(res$platform == "protein")
n_met <- sum(res$platform != "protein")
grp_levels <- c(sprintf("Proteins (%s)", format(n_prot, big.mark = ",")), sprintf("Metabolites (%s)", format(n_met, big.mark = ",")))
res[, grp := factor(fifelse(platform == "protein", grp_levels[1], grp_levels[2]), levels = grp_levels)]
lab_top <- rbind(res[platform == "protein"][1:12], res[platform != "protein"][1:12])
v <- ggplot(res, aes(beta, -log10(p), colour = selected)) + geom_point(size = 0.8, alpha = 0.7) +
  geom_hline(yintercept = -log10(bonf), linetype = 2, colour = "grey40") +
  geom_text(data = lab_top, aes(label = label), size = 2.4, vjust = -0.6, colour = "black", check_overlap = TRUE) +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "firebrick"), limits = c("FALSE", "TRUE"),
                      labels = c(`FALSE` = "not selected", `TRUE` = "selected (above the Bonferroni line)"), name = NULL) +
  facet_wrap(~grp, scales = "free") +
  labs(x = "log odds ratio per SD (main model: age, sex, race, site, batch, interval)", y = "-log10 p",
       title = "Step 1: each molecule's association with later diabetes",
       subtitle = sprintf("dashed line: Bonferroni threshold p < %.2g", bonf)) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
save_plot(v, "step1_volcano", 12, 5.5)

top_plot <- function(r, title) {
  r <- r[1:min(25, nrow(r))]
  r[, label := factor(label, levels = rev(label))]
  ggplot(r, aes(OR, label)) + geom_vline(xintercept = 1, colour = "grey60") +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.3, orientation = "y", colour = "grey40") +
    geom_point(aes(colour = bmi_label), size = 2, show.legend = TRUE) +
    geom_point(aes(x = OR_bmi), shape = 4, size = 2, colour = "steelblue") +
    scale_x_log10() +
    scale_colour_manual(values = c(`BMI-independent` = "firebrick", `BMI-dependent` = "darkorange"),
                        limits = c("BMI-independent", "BMI-dependent"), name = NULL) +
    labs(x = "odds ratio per SD (dot: main model; cross: with BMI)", y = NULL, title = title) +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
}
save_plot(top_plot(res[platform == "protein"], "Top 25 proteins") | top_plot(res[platform != "protein"], "Top 25 metabolites"),
          "step1_top25", 14, 8)
cat("figures written to", file.path(out, "figures"), "\n")
