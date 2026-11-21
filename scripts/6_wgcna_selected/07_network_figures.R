# Step 07: plain-language network pictures, one for proteins and one for metabolites.
#   dots = molecules; each module has its own shape AND colour (colour-blind-safe) and its number (P1, M2, ...) is
#   written next to it, so modules can be told apart without colour; lines = the strongest links (topological overlap, TOM);
#   bigger dots = more connected within their group; the most connected members are named.
#   The legend says, in words, how big each group is, its best-connected members, what kind of molecules it holds
#   (metabolites), and its strongest clinical link from step 05.
# Writes output/wgcna_selected/figures/network_<omics>.png and tables/network_groups_<omics>.csv (the legend as a table).

if (!exists("S6_SETUP")) source("scripts/6_wgcna_selected/00_setup.R")
suppressPackageStartupMessages({ library(igraph); library(ggrepel) })
start_log("07_network_figures")

lay_class <- function(nm) {   # metabolite name -> plain-language class
  fcase(grepl("^TG ", nm), "triglycerides (blood fats)",
        grepl("^DG |^MG ", nm), "di/monoglycerides (fats)",
        grepl("^CE ", nm), "cholesterol esters",
        grepl("^LPC|^LPE", nm), "lysophospholipids (membrane fats)",
        grepl("^PC [OP]-|^PE [OP]-|^PC P|^PE P", nm), "plasmalogens (membrane fats)",
        grepl("^PC |^PE |^PS ", nm), "phospholipids (membrane fats)",
        grepl("^SM |^Cer |Cer |^GlcCer|^Hex2Cer|^DeoxyCer", nm), "sphingolipids and ceramides",
        grepl("^CAR ", nm), "acylcarnitines (fat burning)",
        grepl("^(Valine|Leucine|Isoleucine|Alanine|Glycine|Tyrosine|Phenylalanine|Glutamic acid|Proline|Lysine|Homoarginine|Glu-Gln)$", nm),
        "amino acids",
        grepl("Glucose|Hexose|Gluconic|Pyruvic|Lactic|Ketoglutaric|Aconitic", nm), "sugars and energy metabolism",
        grepl("acid$", nm), "fatty and organic acids",
        default = "other small molecules")
}
short <- function(v) {
  lab <- sub("^(\\S+) (.*)$", "\\2", v)
  ex <- sub(" .*", "", v)
  when <- c(E1 = "at Exam 1", E5 = "at Exam 5", E6 = "at Exam 6", Y2022 = "by 2022")[ex]
  paste(tolower(lab), ifelse(is.na(when), paste0("(", ex, ")"), when))
}

mt_file <- file.path(OUT, "tables", "module_traits.csv")
mt <- if (file.exists(mt_file)) fread(mt_file) else NULL
if (is.null(mt)) say("tables/module_traits.csv not found (run 05 first); legends will leave out the clinical link")

for (omic in OMICS) {
  need(file.path(OUT, "tables", paste0(omic, "_modules.csv")), "04_network.R")
  nodes <- fread(file.path(OUT, "tables", paste0(omic, "_modules.csv")))
  edges <- fread(file.path(OUT, "tables", paste0(omic, "_network_edges.csv")))
  n_people <- nrow(readRDS(file.path(DERIVED, sprintf("input_%s.rds", omic))))
  # modules are already numbered by size in step 04 (P1, P2, ...); P0 / M0 = not in a module
  sizes <- nodes[module != unassigned(omic), .N, by = module][order(-N)]
  sizes[, group := seq_len(.N)]
  nodes <- merge(nodes, sizes[, .(module, group)], by = "module", all.x = TRUE)

  # legend text
  unit <- if (omic == "proteins") "proteins" else "metabolites"
  leg <- nodes[!is.na(group), {
    hubs <- paste(head(name[order(hub_rank)], 3), collapse = ", ")
    line <- sprintf("%s: %d %s\n   Most connected: %s", module[1], .N, unit, hubs)
    if (omic == "metabolites") {
      cl <- sort(table(lay_class(name)), decreasing = TRUE) / .N
      line <- paste0(line, if (cl[[1]] >= 0.5) sprintf("\n   Mostly %s (%.0f%%)", names(cl)[1], 100 * cl[[1]])
                     else sprintf("\n   A mix: %s", paste0(names(cl)[1:min(2, length(cl))], " ",
                                                         round(100 * cl[1:min(2, length(cl))]), "%", collapse = ", ")))
    }
    link <- "\n   No clear link to the clinical outcomes"
    this <- module[1]
    if (!is.null(mt)) {
      hit <- mt[omics == omic & module == this & fdr < FDR_CUT][order(p)][1]
      if (nrow(hit) && !is.na(hit$trait))
        link <- if (hit$type == "binary")
          sprintf("\n   Strongest link: %s in people with %s", ifelse(hit$bicor > 0, "higher", "lower"), short(hit$trait))
        else sprintf("\n   Strongest link: %s when %s is higher", ifelse(hit$bicor > 0, "higher", "lower"), short(hit$trait))
    }
    .(module = module[1], legend = paste0(line, link))
  }, by = group][order(group)]
  save_table(leg[, .(group, module, legend = gsub("\n   ", " | ", legend))], paste0("network_groups_", omic))

  # edges to draw: strongest EDGE_SHARE of links, plus each molecule's strongest link
  cut <- quantile(edges$tom, 1 - EDGE_SHARE)
  best <- rbind(edges[, .(a = from, b = to, tom)], edges[, .(a = to, b = from, tom)])[order(-tom)][!duplicated(a)]
  draw <- unique(rbind(edges[tom >= cut, .(from, to, tom)], best[, .(from = a, to = b, tom)]))
  g <- graph_from_data_frame(draw, directed = FALSE, vertices = nodes[, .(feature)])
  set.seed(SEED)
  xy <- layout_with_fr(g, weights = E(g)$tom / max(E(g)$tom), niter = 2000)
  nodes <- nodes[match(V(g)$name, feature)]
  nodes[, `:=`(x = xy[, 1], y = xy[, 2])]
  nodes[, size := if (is.na(group[1])) 0.6 else 1 + 3 * (k_within - min(k_within)) / (max(k_within) - min(k_within) + 1e-9),
        by = group]
  seg <- cbind(draw, nodes[match(draw$from, feature), .(x, y)], nodes[match(draw$to, feature), .(xend = x, yend = y)])
  hubs <- nodes[!is.na(group) & hub_rank <= LABEL_HUBS]
  yr <- diff(range(nodes$y))
  cent <- nodes[!is.na(group), .(x = median(x), y = max(y) + 0.04 * yr), by = module]   # module ID just above it

  un <- unassigned(omic)
  pal <- c(module_pal(leg$module), setNames("grey85", un))
  shp <- c(module_shapes(leg$module), setNames(21, un))
  labs_leg <- c(setNames(leg$legend, leg$module), setNames(sprintf("%s: not in a module, %d %s", un,
                                                                   sum(is.na(nodes$group)), unit), un))
  title <- if (omic == "proteins") "How the selected proteins group together" else "How the selected metabolites group together"
  p <- ggplot() +
    geom_segment(data = seg, aes(x, y, xend = xend, yend = yend), colour = "grey60", alpha = 0.25, linewidth = 0.3) +
    geom_point(data = nodes, aes(x, y, fill = module, shape = module, size = size), colour = "grey25", stroke = 0.3) +
    geom_label(data = cent, aes(x, y, label = module), fontface = "bold", size = 5, fill = "white", colour = "black") +
    geom_text_repel(data = hubs, aes(x, y, label = name), size = 2.7, max.overlaps = 50, min.segment.length = 0,
                    segment.colour = "grey40", seed = SEED) +
    scale_fill_manual(values = pal, labels = labs_leg, breaks = names(labs_leg), name = "Modules (ID on the plot)") +
    scale_shape_manual(values = shp, labels = labs_leg, breaks = names(labs_leg), name = "Modules (ID on the plot)") +
    scale_size_identity() +
    guides(fill = guide_legend(override.aes = list(size = 4), ncol = 1)) +
    labs(title = title,
         subtitle = sprintf("%d %s measured at Exam 1 in %d people; molecules that rise and fall together form a module",
                            nrow(nodes), unit, n_people),
         caption = paste("How to read this: each dot is one molecule. Lines join molecules whose levels move together across people",
                         "(only the strongest links are drawn).\nEach module has its own shape and ID (also coloured). Bigger dots are more",
                         "central to their group; the most central are named.\nClinical links are correlations of the group's average",
                         "level with each outcome (FDR < 0.05); they show association, not cause.")) +
    theme_void() +
    theme(legend.position = "right", legend.text = element_text(size = 8, lineheight = 1.05),
          legend.title = element_text(face = "bold", size = 9), legend.key.spacing.y = unit(7, "pt"), plot.title = element_text(face = "bold", size = 15),
          plot.caption = element_text(hjust = 0, size = 8, colour = "grey30"), plot.margin = margin(10, 10, 10, 10))
  save_plot(p, paste0("network_", omic), 16, 9.5)
  say(omic, ": ", nrow(sizes), " groups, ", nrow(draw), " links drawn; figures/network_", omic, ".png")
}
