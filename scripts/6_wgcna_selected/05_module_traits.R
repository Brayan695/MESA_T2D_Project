# Step 05: module-trait relationships (the standard WGCNA step, as in the earlier experiments).
# Robust correlation (bicor) between every module score (grey excluded) and every clinical outcome from step 02,
# using the people who have both values (nothing filled in).
#   continuous outcomes: bicor, robust on both sides
#   yes/no outcomes:     bicor robust on the module score only (robustY = FALSE); for a 0/1 variable this is the
#                        point-biserial correlation (bicor's median-based weights break down for 0/1 data)
# FDR (Benjamini-Hochberg) over all module x outcome tests within an omics type.
# Writes output/wgcna_selected/tables/module_traits.csv, tables/trait_key.csv (short figure label -> full MESA name,
# timing, type, coding, n) and figures/module_traits_<omics>.png (short trait labels; the key explains them).

if (!exists("S6_SETUP")) source("scripts/6_wgcna_selected/00_setup.R")
start_log("05_module_traits")

traits <- fread(file.path(DERIVED, "traits.csv"), colClasses = list(character = "subject_id"), check.names = FALSE)
defs <- fread(file.path(OUT, "tables", "trait_definitions.csv"))[keep == TRUE]
defs[, label := trait_short(trait)]
timing <- c(E1 = "Measured at Exam 1", E5 = "Measured at Exam 5", E6 = "Measured at Exam 6",
            Y2022 = "Event from Exam 1 through 2022")
key_tab <- defs[, .(label, mesa_variable = column, timing = timing[sub(" .*", "", trait)],
                    type = fifelse(type == "binary", "yes/no", "continuous"),
                    values = fifelse(type == "binary", paste0(min, " = no, ", max, " = yes"), paste0(signif(min, 3), " to ", signif(max, 3))),
                    n_people = n, source_file = file)]
key_tab[grepl("^SEX", mesa_variable), values := "0 = female, 1 = male"]
save_table(key_tab, "trait_key")

res <- list()
for (omic in OMICS) {
  f <- file.path(DERIVED, sprintf("module_scores_%s.csv", omic))
  need(f, "04_network.R")
  sc <- fread(f, colClasses = list(character = "subject_id"))
  mods <- setdiff(names(sc)[-1], unassigned(omic))
  M <- as.matrix(sc[, ..mods])
  Y <- as.matrix(traits[match(sc$subject_id, subject_id), defs$trait, with = FALSE])
  say("## ", omic, ": ", length(mods), " modules x ", ncol(Y), " outcomes, ", nrow(M), " people")

  out <- list()
  for (tt in c("continuous", "binary")) {
    tv <- defs[type == tt, trait]
    if (!length(tv)) next
    # bicor switches to Pearson for an outcome where most people share one value (zero MAD), e.g. category codes
    bc <- suppressWarnings(bicorAndPvalue(M, Y[, tv, drop = FALSE], use = "pairwise.complete.obs",
                                          maxPOutliers = MAX_P_OUTLIERS, robustY = tt == "continuous"))
    if (tt == "continuous") {
      zm <- tv[vapply(tv, function(v) isTRUE(mad(Y[, v], na.rm = TRUE) == 0), logical(1))]
      if (length(zm)) say("Pearson used for (most people share one value): ", paste(zm, collapse = "; "))
    }
    out[[tt]] <- data.table(omics = omic, module = rep(mods, length(tv)), trait = rep(tv, each = length(mods)),
                            type = tt, n = as.vector(bc$nObs), bicor = as.vector(bc$bicor), p = as.vector(bc$p))
  }
  r <- rbindlist(out)
  bv <- defs[type == "binary", trait]
  bin_ok <- vapply(bv, function(v) { t <- table(Y[, v]); length(t) == 2 && min(t) >= 10 }, logical(1))
  skipped <- c(bv[!bin_ok], unique(r[n < MIN_TRAIT_N, trait]))
  if (length(skipped)) say("skipped (yes/no group under 10, or under ", MIN_TRAIT_N, " people): ", paste(unique(skipped), collapse = "; "))
  r <- r[n >= MIN_TRAIT_N & (type == "continuous" | trait %in% bv[bin_ok])]
  r[, fdr := p.adjust(p, method = "BH")]
  say("tests: ", nrow(r), "; FDR < ", FDR_CUT, ": ", sum(r$fdr < FDR_CUT))
  top <- r[fdr < FDR_CUT][order(p)][1:min(.N, 15)]
  if (nrow(top)) for (k in seq_len(nrow(top)))
    say(sprintf("  %-16s %-45s bicor %6.3f  n %4d  FDR %.1e", top$module[k], top$trait[k], top$bicor[k], top$n[k], top$fdr[k]))
  res[[omic]] <- r

  msum <- fread(file.path(OUT, "tables", paste0(omic, "_module_summary.csv")))
  lab <- msum[, setNames(sprintf("%s (n=%d, %.0f%% BMI-dep)", module, molecules, pct_bmi_dependent), module)]
  h <- copy(r)
  h[, star := fcase(fdr < 0.01, "**", fdr < FDR_CUT, "*", default = "")]
  h[, txt := paste0(sprintf("%.2f", bicor), star)]
  nlab <- defs[trait %in% h$trait, setNames(label, trait)]
  h[, trait := factor(nlab[trait], levels = unique(nlab[intersect(defs$trait, names(nlab))]))]
  h[, module := factor(lab[module], levels = rev(lab[intersect(msum$module, mods)]))]
  p <- ggplot(h, aes(trait, module, fill = bicor)) + geom_tile(colour = "white") +
    geom_text(aes(label = txt), size = 3.4) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1), name = "bicor") +
    labs(x = NULL, y = NULL, title = paste("Module-trait relationships,", omic),
         subtitle = paste0("Correlation (bicor) between each module's average level and each trait; red = higher module ",
                           "level with higher trait or in people with the event. * FDR < ", FDR_CUT, ", ** FDR < 0.01"),
         caption = "Trait definitions, coding and number of people: tables/trait_key.csv") +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11), axis.text.y = element_text(size = 11),
          panel.grid = element_blank(), plot.caption = element_text(hjust = 0, colour = "grey30"))
  save_plot(p, paste0("module_traits_", omic), 5 + 0.5 * nlevels(h$trait), 4 + 0.5 * length(mods))
}
res <- rbindlist(res)
res[, `:=`(bicor = round(bicor, 3), p = signif(p, 3), fdr = signif(fdr, 3))]
save_table(res, "module_traits")
