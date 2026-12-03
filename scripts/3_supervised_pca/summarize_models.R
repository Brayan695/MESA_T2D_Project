## =====================================================================
## Step 3b: one table and one figure for all supervised PCA models (report Table 7 and Figure 3)
## Run from the project folder after run_supervised_pca.R:
##   Rscript scripts/3_supervised_pca/summarize_models.R
##
## Reads  output/supervised_pca/exam_<E>_<omic>/<Omic>_summary.csv  (one row per outcome)
## Writes output/supervised_pca/model_performance.csv        one row per model, with p-values
##        output/supervised_pca/model_performance_table.csv  wide layout of report Table 7
##        output/supervised_pca/model_performance.png/.pdf   report Figure 3
##
## Approximate one-sided p-values for "better than chance" (report Section 3.2):
##   AUC: null variance of the Mann-Whitney statistic, (n1 + n0 + 1) / (12 n1 n0)  (Hanley and McNeil 1982)
##   R2 : Fisher z transformation of sqrt(R2), z = atanh(sqrt(R2)) * sqrt(n - 3); R2 <= 0 gets p = 1
## A model is significant when p < 0.05 / (number of models), i.e. 0.05 / 54 for the full run.
## Uses only the per-model summaries (no participant data).
## =====================================================================

suppressPackageStartupMessages(library(ggplot2))

results_dir = file.path("output", "supervised_pca")
alpha = 0.05

files = Sys.glob(file.path(results_dir, "exam_*_*", "*_summary.csv"))
if (!length(files)) stop("no *_summary.csv under ", results_dir, "; run scripts/3_supervised_pca/run_supervised_pca.R first")

perf = do.call(rbind, lapply(files, function(f) {
  run = basename(dirname(f))                                  # exam_<E>_<omic>
  d = read.csv(f, check.names = FALSE)
  d$exam = as.integer(sub("^exam_(\\d+)_.*$", "\\1", run))
  d$omic = sub("^exam_\\d+_", "", run)
  d
}))

p_auc = function(auc, n1, n0) pnorm((auc - 0.5) / sqrt((n1 + n0 + 1) / (12 * n1 * n0)), lower.tail = FALSE)
p_r2 = function(r2, n) ifelse(r2 > 0, pnorm(atanh(sqrt(pmax(r2, 0))) * sqrt(n - 3), lower.tail = FALSE), 1)

perf$model = ifelse(perf$omic == "proteomics", "P-PCA", "M-PCA")
perf$metric = ifelse(perf$type == "gaussian", "R2", "AUC")
perf$value = ifelse(perf$type == "gaussian", perf$outer_R2, perf$outer_AUC)
perf$p = ifelse(perf$type == "gaussian", p_r2(perf$outer_R2, perf$n),
                p_auc(perf$outer_AUC, perf$events, perf$n - perf$events))
n_models = nrow(perf)
perf$bonferroni_cut = alpha / n_models
perf$significant = perf$p < perf$bonferroni_cut
perf = perf[order(perf$type != "gaussian", perf$outcome, perf$exam, perf$omic != "proteomics"), ]

keep = c("exam", "model", "outcome", "type", "n", "events", "final_n_molecules", "final_Q",
         "metric", "value", "p", "bonferroni_cut", "significant", "n_stable", "median_score_stability")
write.csv(perf[, keep], file.path(results_dir, "model_performance.csv"), row.names = FALSE)

# Table 7 layout: value (molecules kept) [events], * = significant
perf$cell = sprintf("%.2f (%d)%s%s", perf$value, perf$final_n_molecules,
                    ifelse(perf$type == "binomial", sprintf(" [%d]", perf$events), ""),
                    ifelse(perf$significant, " *", ""))
perf$column = paste0("Exam ", perf$exam, " ", perf$model)
cols = unique(perf$column[order(perf$exam, perf$model != "P-PCA")])
tab = reshape(perf[, c("outcome", "column", "cell")], idvar = "outcome", timevar = "column", direction = "wide")
names(tab) = sub("^cell\\.", "", names(tab))
tab = tab[, c("outcome", intersect(cols, names(tab)))]
cols = intersect(cols, names(tab))
participants = sapply(cols, function(cl) as.character(max(perf$n[perf$column == cl])))
tab = rbind(data.frame(outcome = "Participants", t(participants), check.names = FALSE), tab)
write.csv(tab, file.path(results_dir, "model_performance_table.csv"), row.names = FALSE)

cat(sprintf("%d models; %d better than chance at p < %.2g (Bonferroni): %d of %d continuous, %d of %d event models\n",
            n_models, sum(perf$significant), alpha / n_models,
            sum(perf$significant & perf$type == "gaussian"), sum(perf$type == "gaussian"),
            sum(perf$significant & perf$type == "binomial"), sum(perf$type == "binomial")))

# Figure 3: held-out R2 (continuous) and AUC (events); filled = significant
perf$group = factor(sprintf("Exam %d, %s", perf$exam, ifelse(perf$omic == "proteomics", "proteins", "metabolites")),
                    levels = sprintf("Exam %d, %s", rep(c(1, 5, 6), each = 2), c("proteins", "metabolites")))
perf$panel = factor(ifelse(perf$type == "gaussian", "Continuous outcomes: held-out R2",
                           "Event outcomes: held-out AUC (0.5 = chance)"),
                    levels = c("Continuous outcomes: held-out R2", "Event outcomes: held-out AUC (0.5 = chance)"))
perf$outcome = factor(perf$outcome, levels = rev(unique(perf$outcome)))
chance = data.frame(panel = levels(perf$panel)[2], x = 0.5)
pal = setNames(c("#08306B", "#08306B", "#2171B5", "#2171B5", "#6BAED6", "#6BAED6"), levels(perf$group))
fig = ggplot(perf, aes(value, outcome, colour = group, shape = group)) +
  geom_vline(data = chance, aes(xintercept = x), linetype = 2, colour = "grey50") +
  geom_point(aes(fill = ifelse(significant, as.character(group), NA)), size = 2.6, stroke = 0.8,
             position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = pal, name = NULL) +
  scale_fill_manual(values = pal, na.value = "white", guide = "none") +
  scale_shape_manual(values = setNames(rep(c(21, 22), 3), levels(perf$group)), name = NULL) +
  facet_wrap(~ panel, scales = "free") +
  labs(x = NULL, y = NULL, caption = sprintf("Filled: passes Bonferroni (p < 0.05/%d). Open: does not.", n_models)) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(results_dir, "model_performance.png"), fig, width = 11, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(results_dir, "model_performance.pdf"), fig, width = 11, height = 5.5, bg = "white")
cat("written to", results_dir, "\n")
