# =============================================================================
# STAT 555 | Dr. Wood T2D project | Follow-up checks on iPOP (her feedback)
#
#  1a. Insulin-resistance screen with vs without BMI adjustment
#  1b. Missing values: half-minimum vs median imputation vs leave missing
#  1c. Standardizing each omic layer before combining
#  1d. How robust are groups? (molecule clusters + clustering people)
#  2.  Data reduction: PCA (elbow vs 75% variance) vs metaboprep-style
#      "sentinel" metabolites, then clustering people on each
#
# Inputs: data/metabolome_log2_raw.csv, data/proteome_log2.csv,
#         data/suzuki_style_results.rds, meta/*  (all iPOP, public)
# Uses metaboprep's tree_and_independent_features() (MIT license, MRC IEU),
# copied unchanged from github.com/MRCIEU/metaboprep.
# Base R + cluster. Run: Rscript ipop_followup_checks.R
# =============================================================================
set.seed(555)
library(cluster)
source("tree_and_independent_features.R")
out = "results"; dir.create(out, showWarnings = FALSE)
sink(file.path(out, "summary.txt"), split = TRUE)

read_any = function(path, sep) {
  txt = readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(txt) == 1) txt = strsplit(txt, "\r", fixed = TRUE)[[1]]
  txt = gsub("\r", "", sub("^﻿", "", txt), fixed = TRUE)
  read.table(text = txt, sep = sep, header = TRUE, quote = "\"", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}
num = function(v) suppressWarnings(as.numeric(v))
ari = function(a, b) {
  tab = table(a, b); n = sum(tab); c2 = function(x) x * (x - 1) / 2
  s = sum(c2(tab)); sa = sum(c2(rowSums(tab))); sb = sum(c2(colSums(tab)))
  e = sa * sb / c2(n); (s - e) / ((sa + sb) / 2 - e)
}

# ---- Data -----------------------------------------------------------------------
met_raw = as.matrix(read.csv("data/metabolome_log2_raw.csv", row.names = 1, check.names = FALSE))
pro = as.matrix(read.csv("data/proteome_log2.csv", row.names = 1, check.names = FALSE))
colnames(pro) = paste0("prot_", colnames(pro))
bad = c("ZTL5S2Y-03", "ZRB0F6P-6031")           # failed samples found earlier
ids = setdiff(intersect(rownames(met_raw), rownames(pro)), bad)
met_raw = met_raw[ids, ]; pro = pro[ids, ]

# placeholder / non-detect rule used before: > 1,000-fold below the feature median
dev = sweep(met_raw, 2, apply(met_raw, 2, median))
met_na = met_raw; met_na[dev < -10] = NA

visits = read_any("meta/VisitSchedules.csv", ",")
subj   = read_any("meta/SubjectInfo.csv", ",")
clin   = read_any("meta/clinical_tests.txt", "\t")
ev = visits$Event[match(ids, visits$VisitID)]
healthy = !is.na(ev) & ev == "Healthy"
sid = sub("-.*$", "", ids)

collapse = function(m) t(sapply(split(which(healthy), sid[healthy]),
                                function(i) apply(m[i, , drop = FALSE], 2, median, na.rm = TRUE)))
fix_nan = function(m) { m[is.nan(m)] = NA; m }

impute_halfmin = function(m) { for (j in seq_len(ncol(m))) { na = is.na(m[, j]); if (any(na)) m[na, j] = min(m[!na, j]) - 1 }; m }
impute_median  = function(m) { for (j in seq_len(ncol(m))) { na = is.na(m[, j]); if (any(na)) m[na, j] = median(m[!na, j]) }; m }

M_na   = fix_nan(collapse(met_na))                    # person-level, missing left missing
M_half = collapse(impute_halfmin(met_na))             # imputed at sample level, then median
M_med  = collapse(impute_median(met_na))
P      = collapse(pro)
people = intersect(rownames(M_half), rownames(P))
M_na = M_na[people, ]; M_half = M_half[people, ]; M_med = M_med[people, ]; P = P[people, ]

clin$SubjectID = sub("-.*$", "", clin$VisitID)
cev = visits$Event[match(clin$VisitID, visits$VisitID)]
ch = clin[!is.na(cev) & cev == "Healthy", ]
a1c = aggregate(list(A1C = num(ch$A1C)), by = list(SubjectID = ch$SubjectID), FUN = function(v) median(v, na.rm = TRUE))
meta = merge(data.frame(SubjectID = people), subj[, c("SubjectID", "Sex", "Age", "BMI", "SSPG", "IR_IS_classification")], all.x = TRUE)
meta = merge(meta, a1c, all.x = TRUE); meta = meta[match(people, meta$SubjectID), ]
cat("People:", length(people), "| with SSPG:", sum(!is.na(meta$SSPG)), "\n")
cat("Metabolites:", ncol(M_half), "| proteins:", ncol(P), "\n")
cat("Missing metabolite values at sample level:", sum(is.na(met_na)), sprintf("(%.2f%%)", 100 * mean(is.na(met_na))),
    "| at person level after taking medians:", sum(is.na(M_na)), "\n\n")

# ---- Model 1 helper ------------------------------------------------------------------
screen = function(X, mm, bmi) {
  ok = !is.na(mm$SSPG)
  res = t(apply(X[ok, , drop = FALSE], 2, function(x) {
    d = data.frame(y = mm$SSPG[ok], x = x, Age = mm$Age[ok], Sex = mm$Sex[ok], BMI = mm$BMI[ok])
    f = if (bmi) y ~ x + Age + Sex + BMI else y ~ x + Age + Sex
    cf = summary(lm(f, data = d))$coefficients
    if (!"x" %in% rownames(cf)) return(c(NA, NA))
    cf["x", c(3, 4)]
  }))
  r = data.frame(feature = colnames(X), t = res[, 1], p = res[, 2])
  r$FDR = p.adjust(r$p, "BH"); r
}

# =============================================================================
# 1a. BMI or no BMI
# =============================================================================
X_all = cbind(M_half, P)
s_bmi = screen(X_all, meta, TRUE)
s_nob = screen(X_all, meta, FALSE)
hit = function(r, q = 0.10) r$feature[!is.na(r$FDR) & r$FDR < q]
h_b = hit(s_bmi); h_n = hit(s_nob)
cat("==== 1a. Insulin-resistance screen (SSPG ~ molecule + age + sex [+ BMI]), 1,026 molecules, 63 people ====\n")
cat("Hits at FDR < 0.10: with BMI =", length(h_b), "| without BMI =", length(h_n),
    "| in both =", length(intersect(h_b, h_n)), "\n")
cat("  metabolites/proteins without BMI:", sum(!grepl("^prot_", h_n)), "/", sum(grepl("^prot_", h_n)),
    "| with BMI:", sum(!grepl("^prot_", h_b)), "/", sum(grepl("^prot_", h_b)), "\n")
cat("Correlation of the two sets of test statistics:", round(cor(s_bmi$t, s_nob$t, use = "complete.obs"), 2), "\n")
# how BMI-linked are the hits that only appear without BMI?
r_bmi = sapply(colnames(X_all), function(f) cor(X_all[, f], meta$BMI, use = "complete.obs"))
only_n = setdiff(h_n, h_b)
cat("Hits found only without BMI:", length(only_n), "; their median |correlation with BMI| =",
    round(median(abs(r_bmi[only_n])), 2), "vs", round(median(abs(r_bmi)), 2), "for all molecules\n")
cat("Correlation of BMI with SSPG in these people:", round(cor(meta$BMI, meta$SSPG, use = "complete.obs"), 2), "\n\n")
write.csv(merge(setNames(s_bmi, c("feature", "t_withBMI", "p_withBMI", "FDR_withBMI")),
                setNames(s_nob, c("feature", "t_noBMI", "p_noBMI", "FDR_noBMI"))),
          file.path(out, "1a_screen_with_vs_without_BMI.csv"), row.names = FALSE)

# =============================================================================
# 1b. Missing values: three ways
# =============================================================================
s_half = screen(M_half, meta, FALSE); s_med = screen(M_med, meta, FALSE); s_na = screen(M_na, meta, FALSE)
top = function(r, n = 50) head(r$feature[order(r$p)], n)
jac = function(a, b) length(intersect(a, b)) / length(union(a, b))
cat("==== 1b. Missing values (metabolites, model without BMI) ====\n")
tab1b = data.frame(method = c("half-minimum (what we used)", "median (Dr. Wood)", "leave missing"),
                   hits_FDR10 = c(length(hit(s_half)), length(hit(s_med)), length(hit(s_na))),
                   cor_t_vs_halfmin = round(c(1, cor(s_half$t, s_med$t, use = "c"), cor(s_half$t, s_na$t, use = "c")), 3),
                   top50_overlap_vs_halfmin = round(c(1, jac(top(s_half), top(s_med)), jac(top(s_half), top(s_na))), 2))
print(tab1b, row.names = FALSE); cat("\n")
write.csv(tab1b, file.path(out, "1b_missing_value_methods.csv"), row.names = FALSE)

# =============================================================================
# 1c. Standardizing each omic layer
# =============================================================================
share = function(Xm, Xp) { vm = sum(apply(Xm, 2, var)); vp = sum(apply(Xp, 2, var)); c(met = vm, pro = vp) / (vm + vp) }
pc1_share = function(Xm, Xp) {
  pc = prcomp(cbind(Xm, Xp), center = TRUE, scale. = FALSE)
  l2 = pc$rotation[, 1]^2; c(met = sum(l2[seq_len(ncol(Xm))]), pro = sum(l2[-seq_len(ncol(Xm))]))
}
Zm = scale(M_half); Zp = scale(P)
Bm = Zm / sqrt(ncol(Zm)); Bp = Zp / sqrt(ncol(Zp))          # each layer gets equal total weight
tab1c = rbind(
  data.frame(version = "as delivered", t(round(100 * share(M_half, P))), t(round(100 * pc1_share(M_half, P)))),
  data.frame(version = "each molecule standardized", t(round(100 * share(Zm, Zp))), t(round(100 * pc1_share(Zm, Zp)))),
  data.frame(version = "each layer weighted equally", t(round(100 * share(Bm, Bp))), t(round(100 * pc1_share(Bm, Bp)))))
names(tab1c) = c("version", "pct_total_variance_metabolites", "pct_total_variance_proteins", "pct_PC1_metabolites", "pct_PC1_proteins")
cat("==== 1c. How much each layer drives a combined analysis ====\n"); print(tab1c, row.names = FALSE)
cat("Typical spread (SD) of a metabolite vs a protein as delivered:", round(median(apply(M_half, 2, sd)), 2), "vs",
    round(median(apply(P, 2, sd)), 2), "\n\n")
write.csv(tab1c, file.path(out, "1c_standardizing_layers.csv"), row.names = FALSE)

# =============================================================================
# 1d. Robustness of groups
# =============================================================================
rs = readRDS("data/suzuki_style_results.rds")
sil_mol = mean(silhouette(rs$cluster, dist(rs$Z))[, 3])
cat("==== 1d. Robustness ====\n")
cat("Molecule groups (presentation): silhouette =", round(sil_mol, 2),
    "| gap statistic best k =", maxSE(rs$gap$Tab[, "gap"], rs$gap$Tab[, "SE.sim"], method = "firstSEmax"),
    "| bootstrap agreement median =", round(median(rs$boot_ari), 2), "\n")

# cluster PEOPLE on combined, layer-balanced data (PCs), compare with Dr. Wood's colleague (0.05)
pcB = prcomp(cbind(Bm, Bp))
ve = pcB$sdev^2 / sum(pcB$sdev^2)
k75 = which(cumsum(ve) >= 0.75)[1]
elbow = function(v) { n = length(v); x = seq_len(n); y = v
  d = abs((y[n] - y[1]) * x - (n - 1) * y + n * y[1] - y[n] * 1) / sqrt((y[n] - y[1])^2 + (n - 1)^2); which.max(d) }
k_el = elbow(ve[1:min(50, length(ve))])
sil_people = function(S, ks = 2:6) sapply(ks, function(k) { km = kmeans(S, k, nstart = 100); mean(silhouette(km$cluster, dist(S))[, 3]) })
s_el = sil_people(pcB$x[, 1:k_el]); s_75 = sil_people(pcB$x[, 1:k75])
cat("People clustered on combined omics (layer-balanced): components kept by elbow =", k_el, ", by 75% variance =", k75, "\n")
cat("  best silhouette (k = 2..6): elbow PCs =", round(max(s_el), 2), "at k =", (2:6)[which.max(s_el)],
    "| 75% PCs =", round(max(s_75), 2), "at k =", (2:6)[which.max(s_75)], "\n")
cat("  (silhouette guide: > 0.5 clear groups, 0.25-0.5 weak, < 0.25 no real structure; colleague found 0.05)\n")
# gradient check: does insulin resistance vary smoothly along the main axes?
ok = !is.na(meta$SSPG)
r_pc = sapply(1:5, function(j) cor(pcB$x[ok, j], meta$SSPG[ok], method = "spearman"))
cat("  Spearman correlation of SSPG with PC1..PC5:", round(r_pc, 2), "\n\n")

# =============================================================================
# 2. Data reduction: PCA vs metaboprep-style sentinels (metabolites), then cluster people
# =============================================================================
tf = tree_and_independent_features(M_half, tree_cut_height = 0.5, feature_selection = "max_var_exp")
sent = tf$data$feature_id[tf$data$independent_features]
cat("==== 2. Data reduction (metabolites only, as in Dr. Wood's group) ====\n")
cat("metaboprep tree cut (|Spearman| >= 0.5 grouped): ", ncol(M_half), "metabolites ->", length(sent),
    "independent 'sentinel' metabolites (", length(unique(tf$data$k)), "groups )\n")
red = function(X) {
  pc = prcomp(scale(X)); v = pc$sdev^2 / sum(pc$sdev^2)
  list(pc = pc, k_el = elbow(v[1:min(50, length(v))]), k75 = which(cumsum(v) >= 0.75)[1], ve = v)
}
rA = red(M_half); rB = red(M_half[, sent])
cat("Components kept  | all metabolites: elbow =", rA$k_el, ", 75% =", rA$k75,
    "| sentinels: elbow =", rB$k_el, ", 75% =", rB$k75, "\n")
res2 = list()
for (nm in c("elbow", "75%")) {
  SA = rA$pc$x[, 1:(if (nm == "elbow") rA$k_el else rA$k75)]
  SB = rB$pc$x[, 1:(if (nm == "elbow") rB$k_el else rB$k75)]
  silA = sil_people(SA); silB = sil_people(SB)
  kA = (2:6)[which.max(silA)]; kB = (2:6)[which.max(silB)]
  k = kA
  clA = kmeans(SA, k, nstart = 100)$cluster; clB = kmeans(SB, k, nstart = 100)$cluster
  res2[[nm]] = data.frame(rule = nm, comps_all = ncol(SA), comps_sentinel = ncol(SB),
                          best_sil_all = round(max(silA), 2), best_k_all = kA,
                          best_sil_sentinel = round(max(silB), 2), best_k_sentinel = kB,
                          agreement_ARI_same_k = round(ari(clA, clB), 2))
}
tab2 = do.call(rbind, res2); print(tab2, row.names = FALSE)
write.csv(tab2, file.path(out, "2_reduction_comparison.csv"), row.names = FALSE)
write.csv(tf$data, file.path(out, "2_metaboprep_sentinel_groups.csv"), row.names = FALSE)

# ---- Figures ---------------------------------------------------------------------
pdf(file.path(out, "followup_figures.pdf"), width = 11, height = 4.5)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
plot(s_nob$t, s_bmi$t, pch = 19, cex = 0.5, col = ifelse(grepl("^prot_", s_nob$feature), "#eb6834", "#2a78d6"),
     xlab = "Link with insulin resistance, NOT adjusted for BMI (t)", ylab = "Adjusted for BMI (t)", main = "1a. Adjusting for BMI shrinks links")
abline(0, 1, lty = 2); abline(h = 0, v = 0, col = "grey80")
legend("topleft", c("metabolite", "protein"), pch = 19, col = c("#2a78d6", "#eb6834"), bty = "n")
barplot(t(as.matrix(tab1c[, c("pct_PC1_metabolites", "pct_PC1_proteins")])), names.arg = c("as delivered", "standardized", "equal layers"),
        col = c("#2a78d6", "#eb6834"), ylab = "% of main pattern (PC1) from each layer", main = "1c. Standardizing balances the layers")
legend("topright", c("metabolites", "proteins"), fill = c("#2a78d6", "#eb6834"), bty = "n", cex = 0.9)
cc = colorRampPalette(c("#2a78d6", "#d9d9d9", "#c0392b"))(50)
sc = meta$SSPG; ci = cut(sc, 50, labels = FALSE)
plot(pcB$x[, 1], pcB$x[, 2], pch = 19, col = ifelse(is.na(ci), "grey85", cc[ci]), xlab = "PC1", ylab = "PC2",
     main = "1d. People form a cloud, not clumps")
legend("topright", c("low SSPG", "high SSPG", "no test"), pch = 19, col = c("#2a78d6", "#c0392b", "grey85"), bty = "n")
dev.off()
sink()
