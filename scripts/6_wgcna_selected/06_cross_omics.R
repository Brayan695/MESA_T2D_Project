# Step 06: link protein modules to metabolite modules. bicor between every protein module score and every
# metabolite module score, among people in both networks (pairs available; nothing filled in); unassigned (P0/M0) excluded; BH FDR.
# Writes output/wgcna_selected/tables/cross_omics_modules.csv and figures/cross_omics_modules.png.

if (!exists("S6_SETUP")) source("scripts/6_wgcna_selected/00_setup.R")
start_log("06_cross_omics")

fp <- file.path(DERIVED, "module_scores_proteins.csv")
fm <- file.path(DERIVED, "module_scores_metabolites.csv")
need(fp, "04_network.R")
need(fm, "04_network.R")
p <- fread(fp, colClasses = list(character = "subject_id"))
m <- fread(fm, colClasses = list(character = "subject_id"))
both <- intersect(p$subject_id, m$subject_id)
P <- as.matrix(p[match(both, subject_id), setdiff(names(p), c("subject_id", unassigned("proteins"))), with = FALSE])
M <- as.matrix(m[match(both, subject_id), setdiff(names(m), c("subject_id", unassigned("metabolites"))), with = FALSE])
say("people in both networks: ", length(both), "; ", ncol(P), " protein x ", ncol(M), " metabolite modules")

bc <- bicorAndPvalue(P, M, use = "pairwise.complete.obs", maxPOutliers = MAX_P_OUTLIERS)
out <- data.table(protein_module = rep(colnames(P), ncol(M)), metabolite_module = rep(colnames(M), each = ncol(P)),
                  n = as.vector(bc$nObs), bicor = round(as.vector(bc$bicor), 3), p = signif(as.vector(bc$p), 3))
out[, fdr := signif(p.adjust(p, method = "BH"), 3)]
setorder(out, p)
save_table(out, "cross_omics_modules")
say("pairs with FDR < ", FDR_CUT, ": ", sum(out$fdr < FDR_CUT), " of ", nrow(out))
for (k in seq_len(min(10, nrow(out))))
  say(sprintf("  %-16s %-16s bicor %6.3f  FDR %.1e", out$protein_module[k], out$metabolite_module[k], out$bicor[k], out$fdr[k]))

out[, star := fcase(fdr < 0.01, "**", fdr < FDR_CUT, "*", default = "")]
save_plot(ggplot(out, aes(metabolite_module, protein_module, fill = bicor)) + geom_tile(colour = "white") +
            geom_text(aes(label = star)) +
            scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1)) +
            labs(x = "metabolite modules", y = "protein modules", title = "Protein vs metabolite module scores",
                 subtitle = paste0("bicor; * FDR < ", FDR_CUT, ", ** FDR < 0.01")) +
            theme_minimal() + theme(axis.text.x = element_text(angle = 50, hjust = 1)),
          "cross_omics_modules", 3 + 0.4 * ncol(M), 2.5 + 0.35 * ncol(P))
