# Section 4: batch and technical factors. PCA per platform (complete proteins; working-set metabolites with < 20%
# missing, log2, missing values set to the median for this step only), then the R2 of each of the first five
# components with batch, project, site, age, sex, race, chromatography column and injection month; drift within a
# project (PC1 vs injection order); six typical PCA scatter plots.
# Outputs: tables 4_pc_r2.csv and 4_pc1_vs_injection_order.csv, figures 4_pca.png, 4_pc_r2.png, 4_injection_order.png,
# summary/4_technical_factors.txt

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "0_omics_data_checks")
})
if (!exists("EDA_LOADED")) source(file.path(here, "load.R"))
open_summary("4_technical_factors")

say("## 4. Batch and technical factors (PCA; missing values set to the median for this step only)")
standardize <- function(M) {
  med <- apply(M, 2, median, na.rm = TRUE)
  idx <- which(is.na(M), arr.ind = TRUE)
  M[idx] <- med[idx[, 2]]
  scale(M)
}
r2 <- function(y, v, continuous = FALSE) {
  ok <- !is.na(v)
  y <- y[ok]
  v <- v[ok]
  if (continuous) return(cor(y, as.numeric(v))^2)
  fit <- ave(y, as.character(v))
  1 - sum((y - fit)^2) / sum((y - mean(y))^2)
}
say(sprintf("proteins: the %d complete ones; metabolites: the %d working-set ones with < 20%% missing, logged",
            ncol(Pc), sum(pca_set)))
platforms <- list(Olink = standardize(Pc))
for (m in METHODS) platforms[[m]] <- standardize(Lk[, pca_set[keep] & fm$method[keep] == m])
say("injection dates read: ", fmt(sapply(METHODS, function(m)
  sprintf("%.0f%%", 100 * mean(!is.na(sinfo[[m]]$Date_injected[match(ids, sinfo[[m]]$subject_id)]))))))
common <- list("Olink batch" = batch, "metab project" = proj, site = site, age = age, sex = sex, race = race)
rows <- list()
scores <- list()
eig <- list()
set.seed(1)   # prcomp_irlba starts from a random vector; fixing the seed makes the scores and figures bit-reproducible
for (name in names(platforms)) {
  Z <- platforms[[name]]
  k <- min(5, ncol(Z) - 1)
  pc <- if (ncol(Z) > 1000) prcomp_irlba(Z, n = k, center = FALSE, scale. = FALSE) else
    prcomp(Z, center = FALSE, scale. = FALSE, rank. = k)
  scores[[name]] <- pc$x[, 1:k]
  eig[[name]] <- pc$sdev[1:k]^2
  vars <- common
  if (name %in% METHODS) {
    si <- sinfo[[name]][match(ids, subject_id)]
    # column numbers restart in each project (X01 column 1 was used in 2021, MESA2 column 1 in 2024), so prefix the project
    vars <- c(vars, list(column = paste(si$Project, si$Column_number), "injection month" = format(si$Date_injected, "%Y-%m")))
  }
  for (j in 1:5) {
    row <- list(platform = name, features = ncol(Z), PC = j, variance_pct = round(100 * eig[[name]][j] / ncol(Z), 1))
    for (vn in names(vars)) row[[vn]] <- round(r2(scores[[name]][, j], vars[[vn]], continuous = vn == "age"), 3)
    rows[[length(rows) + 1]] <- row
  }
}
r2tab <- rbindlist(rows, fill = TRUE)
say(paste("R2 of each principal component with each variable. Chromatography columns (a new one every few weeks)",
          "and injection months are nested in projects, so their R2 is at least the project's."))
show(r2tab)
save_table(r2tab, "4_pc_r2")
drift <- rbindlist(lapply(METHODS, function(m) {
  io <- sinfo[[m]]$Injection_order[match(ids, sinfo[[m]]$subject_id)]
  rbindlist(lapply(sort(unique(proj)), function(pj) {
    s <- proj == pj
    data.table(method = m, project = pj, spearman_PC1_vs_injection_order =
                 round(cor(scores[[m]][s, 1], io[s], method = "spearman", use = "complete.obs"), 3))
  }))
}))
show(drift)
save_table(drift, "4_pc1_vs_injection_order")

# typical panels: measurement traces (top row) and real differences (bottom row); the big dots are group means,
# the ellipses enclose the middle 68% of each group; axes are cut at the 0.5 and 99.5 percentiles (a few extreme points fall outside)
OKABE <- c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7", "#0072B2", "#F0E442", "#000000")   # high-contrast palette
pc_plot <- function(name, i, j, g, lab, var) {
  d <- data.table(x = scores[[name]][, i], y = scores[[name]][, j], g = g)[!is.na(g)][sample(.N)]
  cen <- d[, .(x = mean(x), y = mean(y)), by = g]
  r2v <- r2tab[platform == name & PC %in% c(i, j), get(var)]
  lim <- function(v) quantile(v, c(0.005, 0.995))
  ggplot(d, aes(x, y, colour = g)) + geom_point(size = 0.3, alpha = 0.25) +
    stat_ellipse(level = 0.68, linewidth = 0.9) +
    geom_point(data = cen, aes(fill = g), shape = 21, colour = "black", size = 4, show.legend = FALSE) +
    scale_colour_manual(values = OKABE) + scale_fill_manual(values = OKABE) +
    coord_cartesian(xlim = lim(d$x), ylim = lim(d$y)) + big_legend +
    labs(title = sprintf("%s, by %s", name, lab), x = paste0("PC", i), y = paste0("PC", j), colour = NULL,
         subtitle = sprintf("R2 of %s: PC%d %.2f, PC%d %.2f", lab, i, r2v[1], j, r2v[2]))
}
set.seed(1)
panels <- list(pc_plot("Olink", 1, 2, site, "site", "site"),
               pc_plot("Amide_Neg", 1, 2, proj, "project", "metab project"),
               pc_plot("C8_Pos", 1, 2, proj, "project", "metab project"),
               pc_plot("HILIC_Pos", 2, 4, sex, "sex", "sex"),
               pc_plot("HILIC_Pos", 2, 4, race, "race", "race"),
               pc_plot("C18_Neg", 3, 4, race, "race", "race"))
save_plot(wrap_plots(panels, nrow = 2) + plot_annotation(tag_levels = "A"), "4_pca", 18, 10)   # panels lettered A-F

hm <- melt(r2tab, id.vars = c("platform", "features", "PC", "variance_pct"), variable.name = "variable",
           value.name = "R2")
hm[, row := factor(paste(platform, paste0("PC", PC)), levels = rev(unique(paste(platform, paste0("PC", PC)))))]
p <- ggplot(hm, aes(variable, row, fill = R2)) + geom_tile() +
  geom_text(aes(label = ifelse(is.na(R2), "", sprintf("%.2f", R2))), size = 2.5) +
  scale_fill_gradient(low = "white", high = "steelblue", na.value = "grey95",
                      limits = c(0, max(0.3, max(hm$R2, na.rm = TRUE)))) +
  labs(title = "Variance of each PC explained by each variable", x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p, "4_pc_r2", 9, 10.5)

dd <- rbindlist(lapply(METHODS, function(m) data.table(
  method = m, injection_order = sinfo[[m]]$Injection_order[match(ids, sinfo[[m]]$subject_id)],
  PC1 = scores[[m]][, 1], project = proj)))
dd[, method := factor(method, levels = METHODS)]
p <- ggplot(dd, aes(injection_order, PC1, colour = project)) + geom_point(size = 0.3, alpha = 0.4) +
  facet_wrap(~method, nrow = 1, scales = "free") + big_legend +
  labs(title = "Metabolomics PC1 by injection order", x = "injection order", colour = NULL)
save_plot(p, "4_injection_order", 19, 4)
close_summary()
