# Step 04: one WGCNA network per omics type (proteins with proteins; all four metabolomics methods in one
# metabolite network). Nothing is filled in: bicor uses the pairs of values available.
#   soft power: SOFT_POWER if set, else the smallest power with scale-free fit >= R2_TARGET, else the WGCNA FAQ default
#   modules:    blockwiseModules, bicor, NETWORK_TYPE, one block, dynamic tree cut, merge at MERGE_CUT_HEIGHT
#   per module: score (average of its scaled molecules; see module_scores in 00_setup.R), variance explained,
#               hub molecules (highest correlation with the score), share BMI-dependent from Step 1, methods/panels
# Writes:
#   output/wgcna_selected/tables/<omics>_soft_threshold.csv, <omics>_modules.csv (one row per molecule),
#                       <omics>_module_summary.csv (one row per module), <omics>_network_edges.csv (TOM weights)
#   output/wgcna_selected/figures/<omics>_soft_threshold.png
#                       <omics>_dendrogram.png       tree with every molecule named and one module bar (after merging)
#                       <omics>_modules_sorted.png   bicor between molecules, sorted by module and module membership,
#                                                    with names, so it is clear which molecules cluster together
# Modules are numbered (P1, P2, ... / M1, M2, ..., largest first; P0 / M0 = unassigned), not named by colour.
#   data/derived/wgcna/module_scores_<omics>.csv (one row per person; participant-level)

if (!exists("S6_SETUP")) source("scripts/6_wgcna_selected/00_setup.R")
start_log("04_network")

key <- fread(file.path(FILTERED, "molecule_key.csv"))
faq_power <- function(n, type) {   # WGCNA FAQ defaults when no power reaches the target fit
  p <- if (n < 20) 9 else if (n < 30) 8 else if (n < 40) 7 else 6
  if (type == "unsigned") p else 2 * p
}

for (omic in OMICS) {
  f <- file.path(DERIVED, sprintf("input_%s.rds", omic))
  need(f, "03_prepare_matrices.R")
  x <- readRDS(f)
  say("## ", omic, ": ", nrow(x), " people x ", ncol(x), " molecules; network ", NETWORK_TYPE, ", bicor")

  invisible(capture.output(   # pickSoftThreshold prints its table; it is saved below instead
    sft <- pickSoftThreshold(x, powerVector = POWERS, networkType = NETWORK_TYPE, corFnc = "bicor",
                             corOptions = list(use = "p", maxPOutliers = MAX_P_OUTLIERS), verbose = 0)))
  fit <- as.data.table(sft$fitIndices)
  fit[, signed_r2 := -sign(slope) * SFT.R.sq]
  power <- SOFT_POWER[[omic]]
  how <- "set in 00_setup.R"
  if (is.na(power)) {
    ok <- fit[signed_r2 >= R2_TARGET, Power]
    if (length(ok)) { power <- min(ok); how <- sprintf("first power with fit >= %.2f", R2_TARGET) }
    else { power <- faq_power(nrow(x), NETWORK_TYPE); how <- sprintf("no power reached %.2f; WGCNA FAQ default", R2_TARGET) }
  }
  say("soft power ", power, " (", how, "); fit ", round(fit[Power == power, signed_r2], 2),
      ", mean connectivity ", round(fit[Power == power, mean.k.], 1))
  save_table(fit, paste0(omic, "_soft_threshold"))
  pl <- melt(fit[, .(Power, `Scale-free fit (signed R2)` = signed_r2, `Mean connectivity` = mean.k.)], id.vars = "Power")
  save_plot(ggplot(pl, aes(Power, value)) + geom_text(aes(label = Power), size = 3) +
              geom_vline(xintercept = power, linetype = 2, colour = "blue") +
              geom_hline(data = data.table(variable = "Scale-free fit (signed R2)", h = R2_TARGET),
                         aes(yintercept = h), colour = "red") +
              facet_wrap(~variable, scales = "free_y") + labs(x = "Soft power", y = NULL, title = omic) + theme_bw(),
            paste0(omic, "_soft_threshold"), 9, 4)

  cor <- WGCNA::cor   # WGCNA FAQ: blockwiseModules needs WGCNA's cor
  net <- blockwiseModules(x, power = power, networkType = NETWORK_TYPE,
                          TOMType = if (NETWORK_TYPE == "unsigned") "unsigned" else "signed",
                          corType = "bicor", maxPOutliers = MAX_P_OUTLIERS, maxBlockSize = ncol(x) + 1,
                          minModuleSize = MIN_MODULE_SIZE, deepSplit = DEEP_SPLIT, mergeCutHeight = MERGE_CUT_HEIGHT,
                          pamRespectsDendro = FALSE, numericLabels = FALSE, saveTOMs = FALSE, impute = FALSE,
                          randomSeed = SEED, verbose = 0)
  rm(cor)
  wcol <- net$colors                                     # WGCNA colours, kept in the tables for reference
  msize <- sort(table(wcol[wcol != "grey"]), decreasing = TRUE)
  idmap <- c(setNames(paste0(PREFIX[[omic]], seq_along(msize)), names(msize)), grey = unassigned(omic))
  colors <- setNames(unname(idmap[wcol]), colnames(x))   # module IDs: P1, P2, ..., P0 = unassigned
  ids <- c(setdiff(idmap, unassigned(omic)), unassigned(omic))
  pal <- c(module_pal(setdiff(ids, unassigned(omic))), setNames("grey85", unassigned(omic)))
  names_of <- key[match(colnames(x), feature), fifelse(is.na(name), feature, name)]

  # dendrogram: one bar (modules after merging), each molecule named, module numbers written on the bar
  blk <- net$blockGenes[[1]]
  png(file.path(OUT, "figures", paste0(omic, "_dendrogram.png")), width = max(2400, 14 * ncol(x)), height = 1800, res = 200)
  plotDendroAndColors(net$dendrograms[[1]], pal[colors[blk]], "Module", dendroLabels = names_of[blk],
                      cex.dendroLabels = MOLECULE_LABEL_CEX, rowText = colors[blk], rowTextIgnore = unassigned(omic),
                      textPositions = 1, cex.rowText = 0.7, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
                      main = paste0(tools::toTitleCase(omic), ": clustering tree and modules (", unassigned(omic),
                                    " = not in a module). Branches that join lower move together more closely."))
  dev.off()

  # TOM and connectivity, for the network figure (same settings as blockwiseModules)
  r <- bicor(x, use = "p", maxPOutliers = MAX_P_OUTLIERS)
  adj <- if (NETWORK_TYPE == "unsigned") abs(r)^power else if (NETWORK_TYPE == "signed") ((1 + r) / 2)^power else pmax(r, 0)^power
  diag(adj) <- 1
  tom <- TOMsimilarity(adj, TOMType = if (NETWORK_TYPE == "unsigned") "unsigned" else "signed", verbose = 0)
  dimnames(tom) <- dimnames(adj)
  k_within <- intramodularConnectivity(adj, colors)$kWithin
  ut <- which(upper.tri(tom), arr.ind = TRUE)
  edges <- data.table(from = colnames(x)[ut[, 1]], to = colnames(x)[ut[, 2]], tom = tom[ut], bicor = r[ut])
  save_table(edges[order(-tom)][, `:=`(tom = signif(tom, 4), bicor = round(bicor, 3))], paste0(omic, "_network_edges"))

  sc <- module_scores(x, colors)
  kme <- cor(x, sc, use = "p")
  own <- kme[cbind(seq_len(ncol(x)), match(colors, colnames(sc)))]
  own[colors == unassigned(omic)] <- NA

  mods <- data.table(feature = colnames(x), module = colors, wgcna_color = unname(wcol), kME = round(own, 3),
                     k_within = round(k_within, 3))
  mods <- merge(mods, key[, .(feature, name, source, bmi_label, direction, attenuation)], by = "feature", sort = FALSE)
  mods[, hub_rank := frank(-kME, ties.method = "first", na.last = "keep"), by = module]
  mods[module == unassigned(omic), hub_rank := NA]
  setorder(mods, module, hub_rank)
  save_table(mods, paste0(omic, "_modules"))

  msum <- mods[, .(molecules = .N, var_explained = round(mean(kME^2, na.rm = TRUE), 3),
                   pct_bmi_dependent = round(100 * mean(bmi_label == "BMI-dependent"), 1),
                   median_attenuation = median(attenuation, na.rm = TRUE),
                   pct_higher_is_risk = round(100 * mean(direction == "higher = more diabetes"), 1),
                   sources = paste(names(sort(table(source), decreasing = TRUE)), sort(table(source), decreasing = TRUE),
                                   sep = " ", collapse = "; "),
                   hubs = paste(head(name[order(hub_rank)], 5), collapse = "; ")), by = module]
  msum[module == unassigned(omic), var_explained := NA]
  setorder(msum, -molecules)
  save_table(msum, paste0(omic, "_module_summary"))
  say("modules (", unassigned(omic), " = unassigned): ", paste0(msum$module, " ", msum$molecules, collapse = ", "))
  if (omic == "metabolites")
    say("methods per module: ", paste0(msum$module, " [", msum$sources, "]", collapse = "; "))

  # molecules sorted by module (largest first, unassigned last) and, within a module, by membership (kME),
  # with their bicor as a heatmap: blocks on the diagonal are the modules
  ord <- mods[, .(feature, name, module, kME)][, m := factor(module, levels = ids)][order(m, -kME)]
  rs <- r[ord$feature, ord$feature]
  lab <- make.unique(fifelse(is.na(ord$name), ord$feature, ord$name))
  n <- length(lab)
  hm <- data.table(a = rep(seq_len(n), times = n), b = rep(n + 1 - seq_len(n), each = n), bicor = as.vector(rs))
  cuts <- cumsum(table(ord$m))
  cuts <- cuts[cuts > 0]
  mid <- (c(0, head(cuts, -1)) + cuts) / 2 + 0.5
  txt_size <- 4                             # pt; much smaller text is dropped by the PNG device
  h_in <- max(8, n * txt_size * 1.15 / 72 + 2)   # tall enough for one readable name per row
  p_hm <- ggplot(hm, aes(a, b, fill = bicor)) + geom_raster() +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1), name = "bicor") +
    geom_vline(xintercept = head(cuts, -1) + 0.5, linewidth = 0.3) +
    geom_hline(yintercept = n - head(cuts, -1) + 0.5, linewidth = 0.3) +
    annotate("label", x = mid, y = n + 0.03 * n, label = names(cuts), size = 3.2, fontface = "bold") +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(breaks = n + 1 - seq_len(n), labels = lab, expand = c(0, 0)) +
    coord_cartesian(ylim = c(0.5, n * 1.05), clip = "off") +
    labs(x = NULL, y = NULL, title = paste0(tools::toTitleCase(omic), " sorted by module"),
         subtitle = paste0("Correlation (bicor) between molecules, ordered by module and, within a module, by how\n",
                           "closely they follow the module score. Squares on the diagonal are modules; ",
                           unassigned(omic), " = not in a module.")) +
    theme_minimal() +
    theme(axis.text.x = element_blank(), axis.text.y = element_text(size = txt_size), panel.grid = element_blank())
  save_plot(p_hm, paste0(omic, "_modules_sorted"), h_in * 0.9, h_in)

  sdt <- data.table(subject_id = rownames(x), sc)
  fwrite(sdt, file.path(DERIVED, sprintf("module_scores_%s.csv", omic)))
  saveRDS(list(power = power, colors = colors, wgcna_colors = setNames(wcol, colnames(x))), file.path(DERIVED, sprintf("network_%s.rds", omic)))
}
