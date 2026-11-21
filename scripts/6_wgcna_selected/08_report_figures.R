# Step 08: simple figures and a summary table for the written report (Section 4.2), from what steps 04-06 saved.
#   report_module_traits.(png|pdf)  every module against ten key traits; only associations with FDR < FDR_CUT are
#                                   coloured and numbered, the rest are left blank
#   report_death_by_score.(png|pdf) share of participants who died by 2022, in the lowest, middle and highest third
#                                   of each module score (raw percentages, no adjustment)
#   report_cross_omics.(png|pdf)    how strongly each protein module tracks each metabolite module
#   tables/report_module_table.csv  one row per module: size, short label, most central members, strongest links
# Module labels (MODULE_LABELS) are written by hand from the members; they are used only when a module's most
# central members still match (HUB_CHECK), so a rerun with other settings falls back to the plain ID.

if (!exists("S6_SETUP")) source("scripts/6_wgcna_selected/00_setup.R")
start_log("08_report_figures")
REP <- file.path(OUT, "figures", "report")
dir.create(REP, showWarnings = FALSE)
save_both <- function(p, name, w, h) {
  ggsave(file.path(REP, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(REP, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
}

MODULE_LABELS <- c(P1 = "liver metabolic enzymes", P2 = "nerve and hormone-secreting cell proteins",
                   P3 = "intracellular stress proteins", M1 = "triglycerides", M2 = "lysophospholipids (LPC)",
                   M3 = "long plasmalogens", M4 = "short plasmalogens", M5 = "cholesteryl esters")
HUB_CHECK <- c(P1 = "ALDH1A1", P2 = "PRRT3", P3 = "PRKAR2A", M1 = "TG 46:2", M2 = "LPC 19:0/0:0",
               M3 = "PC P-44:5 or PC O-44:6_A", M4 = "PC O-36:2", M5 = "CE 18:1")
KEY_TRAITS <- c("E1 BMI", "E1 FASTING GLUCOSE", "E1 FASTING INSULIN", "E1 KIDNEY", "Y2022 MYOCARDIAL",
                "Y2022 CORONARY HEART DISEASE \\(HARD", "Y2022 CONGESTIVE", "Y2022 STROKE", "Y2022 DEATH")

# ---- module table
msum <- rbindlist(lapply(OMICS, function(o) cbind(omics = o, fread(file.path(OUT, "tables", paste0(o, "_module_summary.csv"))))))
msum <- msum[!module %in% sapply(OMICS, unassigned)]
msum[, top_hub := sub(";.*", "", hubs)]
msum[, label := fifelse(module %in% names(MODULE_LABELS) & top_hub == HUB_CHECK[module], MODULE_LABELS[module], NA_character_)]
if (anyNA(msum$label)) say("modules without a checked label (shown by ID only): ", paste(msum[is.na(label), module], collapse = ", "))
msum[, display := fifelse(is.na(label), module, paste0(module, ": ", label))]
mt <- fread(file.path(OUT, "tables", "module_traits.csv"))
strongest <- mt[fdr < FDR_CUT & grepl("^(E1|Y2022) ", trait)][order(p)][, .(links = paste(head(sprintf("%s %s (r = %.2f)",
                                                                       ifelse(bicor > 0, "higher", "lower"), trait_short(trait), bicor), 3),
                                                       collapse = "; ")), by = module]
tab <- merge(msum, strongest, by = "module", all.x = TRUE)[order(omics != "proteins", module)]
save_table(tab[, .(module, label, molecules, hubs = sapply(strsplit(hubs, "; "), function(h) paste(head(h, 3), collapse = ", ")),
                   pct_bmi_dependent, links)], "report_module_table")

# ---- figure 1: modules x key traits, significant cells only
mt <- mt[module %in% msum$module]
mt[, key := Reduce(`|`, lapply(KEY_TRAITS, function(k) grepl(paste0("^", k), trait)))]
k <- mt[key == TRUE]
k[, trait_lab := trait_short(trait)]
k[, trait_lab := sub("Hard coronary heart disease", "Coronary heart disease", trait_lab)]
k[, trait_lab := factor(trait_lab, levels = unique(trait_lab[order(match(sapply(trait, function(t) which(sapply(KEY_TRAITS, grepl, x = t))[1]), seq_along(KEY_TRAITS)))]))]
k[, row := factor(msum$display[match(module, msum$module)], levels = rev(tab$display))]
k[, sig := fdr < FDR_CUT]
k[, txt := fifelse(sig, sprintf("%.2f", bicor), "")]
k[, when := fifelse(grepl("^Y2022", trait), "Events by 2022", "At Exam 1")]
k[, when := factor(when, levels = c("At Exam 1", "Events by 2022"))]
p1 <- ggplot(k, aes(trait_lab, row)) +
  geom_tile(aes(fill = ifelse(sig, bicor, NA)), colour = "white", linewidth = 0.8) +
  geom_text(aes(label = txt), size = 3.6) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-0.45, 0.45), na.value = "grey95",
                       name = "Correlation") +
  facet_grid(~when, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = function(x) sub(" \\(.*", "", x)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "right")
save_both(p1, "report_module_traits", 10, 4.6)

# ---- figure 2: death by 2022 in thirds of each module score
traits <- fread(file.path(DERIVED, "traits.csv"), colClasses = list(character = "subject_id"), check.names = FALSE)
death_col <- grep("^Y2022 DEATH$", names(traits), value = TRUE)
d <- rbindlist(lapply(OMICS, function(o) {
  sc <- fread(file.path(DERIVED, sprintf("module_scores_%s.csv", o)), colClasses = list(character = "subject_id"))
  long <- melt(sc, id.vars = "subject_id", variable.name = "module", value.name = "score", variable.factor = FALSE)
  long[module %in% msum$module]
}))
d[, died := traits[[death_col]][match(subject_id, traits$subject_id)]]
d <- d[!is.na(score) & !is.na(died)]
d[, third := cut(frank(score, ties.method = "first") / .N, c(0, 1/3, 2/3, 1), labels = c("Lowest", "Middle", "Highest")),
  by = module]
dd <- d[, .(pct = 100 * mean(died), n = .N), by = .(module, third)]
dd[, panel := factor(msum$display[match(module, msum$module)], levels = tab$display)]
overall <- 100 * mean(unique(d[, .(subject_id, died)])$died)
p2 <- ggplot(dd, aes(third, pct)) +
  geom_col(fill = "grey60", width = 0.7) +
  geom_hline(yintercept = overall, linetype = 2, colour = "#b2182b") +
  geom_text(aes(label = sprintf("%.0f%%", pct)), vjust = -0.3, size = 3.2) +
  facet_wrap(~panel, ncol = 4, labeller = label_wrap_gen(28)) +
  scale_y_continuous(limits = c(0, max(dd$pct) * 1.18), expand = c(0, 0)) +
  labs(x = "Third of the module score (lowest to highest)", y = "Died by 2022 (%)") +
  theme_minimal(base_size = 11) + theme(panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold"))
save_both(p2, "report_death_by_score", 10, 5.2)
say("death by 2022: ", round(overall, 1), "% overall; by thirds: ",
    paste(dd[order(module, third), sprintf("%s %s %.0f%%", module, third, pct)], collapse = ", "))

# ---- figure 3: protein modules vs metabolite modules
co <- fread(file.path(OUT, "tables", "cross_omics_modules.csv"))
co[, `:=`(prow = factor(msum$display[match(protein_module, msum$module)], levels = rev(tab[omics == "proteins", display])),
          mcol = factor(msum$display[match(metabolite_module, msum$module)], levels = tab[omics == "metabolites", display]))]
co[, txt := fifelse(fdr < FDR_CUT, sprintf("%.2f", bicor), "")]
p3 <- ggplot(co, aes(mcol, prow)) +
  geom_tile(aes(fill = ifelse(fdr < FDR_CUT, bicor, NA)), colour = "white", linewidth = 0.8) +
  geom_text(aes(label = txt), size = 3.8) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-0.45, 0.45), na.value = "grey95",
                       name = "Correlation") +
  scale_x_discrete(labels = function(x) sapply(x, function(s) paste(strwrap(s, 17), collapse = "\n"))) +
  labs(x = "Metabolite modules", y = "Protein modules") +
  theme_minimal(base_size = 12) + theme(panel.grid = element_blank())
save_both(p3, "report_cross_omics", 10, 3.8)
say("report figures written to ", REP)
