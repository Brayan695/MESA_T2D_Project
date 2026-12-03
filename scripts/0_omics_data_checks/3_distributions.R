# Section 3: distributions. Skewness of each protein (NPX) and each metabolite before and after log2; zeros and
# negative values; pooled value histograms. Also writes the per-molecule tables (missingness and skewness together).
# Outputs: tables 2_3_proteins.csv and 2_3_metabolites.csv, figures 3_skewness.png and 3_distributions.png,
# summary/3_distributions.txt

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "0_omics_data_checks")
})
if (!exists("EDA_LOADED")) source(file.path(here, "load.R"))
open_summary("3_distributions")

say("## 3. Distributions")
pskew <- apply(Pc, 2, skew)
say(sprintf(paste("proteins (NPX, %d complete): median |skewness| %.2f; |skewness| > 1: %d; values %.2f to %.2f;",
                  "share of values below 0: %.2f"), ncol(Pc), median(abs(pskew)), sum(abs(pskew) > 1), min(Pc), max(Pc),
            mean(Pc < 0)))
say(sprintf("metabolites (raw peak areas): zeros %d, negative %d", sum(Xu == 0, na.rm = TRUE), sum(Xu < 0, na.rm = TRUE)))
mskew_raw <- apply(Xk, 2, skew)
mskew_log <- apply(Lk, 2, skew)
say(sprintf("metabolites in the working set (%d): |skewness| > 1 raw %d, after log %d; median |skewness| raw %.2f, log %.2f",
            ncol(Xk), sum(abs(mskew_raw) > 1), sum(abs(mskew_log) > 1), median(abs(mskew_raw)), median(abs(mskew_log))))
save_table(data.table(olink_id = colnames(P), assay = assays$Assay[match(colnames(P), assays$OlinkID)], panel,
                      missing = round(pmiss, 4), batch1_only = b1only, skewness = round(pskew[colnames(P)], 3)),
           "2_3_proteins")
mt <- cbind(data.table(feature = use, method = fm$method, name = fm$name, missing = round(mall, 4)),
            setnames(as.data.table(meas), paste0("measured_", colnames(meas))),
            setnames(as.data.table(round(mproj, 4)), paste0("missing_", colnames(mproj))))
mt[, `:=`(skew_raw = round(mskew_raw[feature], 3), skew_log = round(mskew_log[feature], 3))]
save_table(mt, "2_3_metabolites")

p <- ggplot(data.table(s = pskew), aes(s)) + geom_histogram(bins = 60) +
  labs(title = sprintf("Proteins, NPX (%d)", length(pskew)), x = "skewness") +
  ggplot(data.table(s = pmin(mskew_raw, 20)), aes(s)) + geom_histogram(bins = 60) +
  labs(title = sprintf("Metabolites, raw (%d; above 20 shown at 20)", ncol(Xk)), x = "skewness") +
  ggplot(data.table(s = mskew_log), aes(s)) + geom_histogram(bins = 60) +
  labs(title = sprintf("Metabolites, log2 (%d)", ncol(Xk)), x = "skewness")
save_plot(p, "3_skewness", 15, 3.8)

# value distributions pooled over all molecules and people (histogram counts only). Metabolites are put on a common scale
# first: raw values divided by the metabolite's median, log2 values minus the metabolite's median.
hist_dt <- function(x, breaks) {
  h <- hist(x[is.finite(x)], breaks = breaks, plot = FALSE)
  data.table(x = h$mids, n = h$counts)
}
hist_plot <- function(d, title, xlab, subtitle = NULL) ggplot(d, aes(x, n)) + geom_col(width = diff(d$x)[1], fill = "grey30") +
  labs(title = title, subtitle = subtitle, x = xlab, y = "values")
raw_ratio <- sweep(Xk, 2, apply(Xk, 2, median, na.rm = TRUE), "/")
log_cent <- sweep(Lk, 2, apply(Lk, 2, median, na.rm = TRUE), "-")
pv <- hist_plot(hist_dt(as.vector(Pc), seq(floor(min(Pc)), ceiling(max(Pc)), length.out = 101)),
                "Proteins: NPX values", "NPX (log2 scale)",
                sprintf("%d proteins x %s people", ncol(Pc), format(nrow(Pc), big.mark = ","))) |
  hist_plot(hist_dt(pmin(raw_ratio, 5), seq(min(0, min(raw_ratio, na.rm = TRUE)), 5, length.out = 101)),
            "Metabolites: raw peak areas", "peak area / metabolite median (values above 5 shown at 5)",
            sprintf("%d metabolites; %.1f%% of values above 5 x median", ncol(Xk), 100 * mean(raw_ratio > 5, na.rm = TRUE))) |
  hist_plot(hist_dt(pmax(pmin(log_cent, 6), -6), seq(-6, 6, length.out = 121)),
            "Metabolites: log2 peak areas", "log2 peak area - metabolite median",
            sprintf("%d metabolites, same values after log2", ncol(Xk)))
ps <- p
ps[[1]] <- ps[[1]] + labs(title = "Skewness of each protein")
ps[[2]] <- ps[[2]] + labs(title = "Skewness of each metabolite, raw (above 20 shown at 20)")
ps[[3]] <- ps[[3]] + labs(title = "Skewness of each metabolite, log2")
save_plot((pv / ps) + plot_annotation(tag_levels = "A"), "3_distributions", 15, 7)   # panels lettered A-F
close_summary()
