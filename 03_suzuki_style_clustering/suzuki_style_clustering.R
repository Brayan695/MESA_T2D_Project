# =============================================================================
# STAT 555 | Dr. Wood T2D project
# Suzuki et al. (2024, Nature) style clustering, adapted to iPOP metabolomics + proteomics
#
# Suzuki et al.: took T2D-associated genetic variants, described each variant by its
# association profile (z-scores, aligned to the T2D risk allele) across 37
# cardiometabolic traits, hard-clustered the VARIANTS (8 clusters), then built
# cluster-specific "partitioned" polygenic scores in individuals and tested them
# against outcomes not used for clustering (vascular complications).
#
# Our analogue (molecules instead of variants):
#   1. "Index features": metabolites/proteins associated with insulin resistance
#      (SSPG) or glycemia (A1C), adjusted for age and sex.
#   2. Profile each index feature by its association with cardiometabolic traits
#      (partial correlations, adjusted for age and sex), aligned so every feature
#      points in the "higher insulin resistance / glycemia" direction.
#   3. Hard k-means clustering of the FEATURES on these profiles; K chosen by gap
#      statistic and silhouette; stability by bootstrapping people.
#   4. Partitioned scores per person (mean of aligned, standardized features in
#      each cluster), tested against held-out outcomes: kidney (urine
#      albumin/creatinine), glycemic progression (A1C slope over follow-up) and
#      study glycemic class.
#
# Inputs: data/metabolome_log2_clean.csv, data/proteome_log2.csv, meta/*
# Base R + cluster. Run: Rscript suzuki_style_clustering.R
# =============================================================================

set.seed(2024)
library(cluster)
out = "results"; dir.create(out, showWarnings = FALSE)
sink(file.path(out, "summary.txt"), split = TRUE)

# ---- Settings ------------------------------------------------------------------
p_index   = 0.05                       # index-feature threshold (SSPG or A1C)
cluster_traits = c("SSPG", "A1C", "GLU", "INSF", "BMI", "TGL", "HDL", "LDL",
                   "HSCRP", "ALT", "ALKP", "WBC")
K_max     = 10
n_boot    = 100

read_any = function(path, sep) {
  txt = readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(txt) == 1) txt = strsplit(txt, "\r", fixed = TRUE)[[1]]
  txt = gsub("\r", "", sub("^﻿", "", txt), fixed = TRUE)
  read.table(text = txt, sep = sep, header = TRUE, quote = "\"", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}
num = function(v) suppressWarnings(as.numeric(v))

# ---- 1. Person-level data ----------------------------------------------------
met = read.csv("data/metabolome_log2_clean.csv", row.names = 1, check.names = FALSE)
pro = read.csv("data/proteome_log2.csv", row.names = 1, check.names = FALSE)
colnames(pro) = paste0("prot_", colnames(pro))
ids = intersect(rownames(met), rownames(pro))
X = cbind(as.matrix(met[ids, ]), as.matrix(pro[ids, ]))

visits = read_any("meta/VisitSchedules.csv", ",")
subj   = read_any("meta/SubjectInfo.csv", ",")
sclass = read_any("meta/SubjectClass.csv", ",")
clin   = read_any("meta/clinical_tests.txt", "\t")

ev = visits$Event[match(rownames(X), visits$VisitID)]
healthy = !is.na(ev) & ev == "Healthy"
sid = sub("-.*$", "", rownames(X))
P = t(sapply(split(which(healthy), sid[healthy]), function(i) apply(X[i, , drop = FALSE], 2, median)))

clin$SubjectID = sub("-.*$", "", clin$VisitID)
clin$Event = visits$Event[match(clin$VisitID, visits$VisitID)]
clin$Date  = visits$CollectionDate[match(clin$VisitID, visits$VisitID)]
lab_vars = c("A1C", "GLU", "INSF", "TGL", "HDL", "LDL", "HSCRP", "ALT", "ALKP", "WBC", "UALBCR")
ch = clin[!is.na(clin$Event) & clin$Event == "Healthy", ]
labs = aggregate(sapply(ch[, lab_vars], num), by = list(SubjectID = ch$SubjectID),
                 FUN = function(v) median(v, na.rm = TRUE))
for (v in lab_vars) labs[[v]][is.nan(labs[[v]])] = NA

# Glycemic progression: A1C slope (per year) over all visits, people with >= 4 A1C values over >= 1 year
a1c = clin[!is.na(num(clin$A1C)) & !is.na(clin$Date), c("SubjectID", "A1C", "Date")]
a1c$A1C = num(a1c$A1C)
slopes = do.call(rbind, lapply(split(a1c, a1c$SubjectID), function(d) {
  if (nrow(d) < 4 || diff(range(d$Date)) < 365) return(NULL)
  data.frame(SubjectID = d$SubjectID[1], A1C_slope = coef(lm(A1C ~ I(Date / 365.25), data = d))[2])
}))

meta = data.frame(SubjectID = rownames(P), stringsAsFactors = FALSE)
meta = merge(meta, subj[, c("SubjectID", "Sex", "Age", "BMI", "SSPG")], by = "SubjectID", all.x = TRUE)
meta = merge(meta, labs, by = "SubjectID", all.x = TRUE)
meta = merge(meta, slopes, by = "SubjectID", all.x = TRUE)
meta = merge(meta, sclass, by = "SubjectID", all.x = TRUE)
meta = meta[match(rownames(P), meta$SubjectID), ]
meta$logTGL = log(meta$TGL); meta$logHSCRP = log(meta$HSCRP + 0.05)
meta$logINSF = log(meta$INSF); meta$logALT = log(meta$ALT); meta$logUALBCR = log(meta$UALBCR)
trait_col = c(SSPG = "SSPG", A1C = "A1C", GLU = "GLU", INSF = "logINSF", BMI = "BMI", TGL = "logTGL",
              HDL = "HDL", LDL = "LDL", HSCRP = "logHSCRP", ALT = "logALT", ALKP = "ALKP", WBC = "WBC")

cat("People:", nrow(P), "| features:", ncol(P), "(", ncol(met), "metabolites,", ncol(pro), "proteins )\n")
cat("People with SSPG:", sum(!is.na(meta$SSPG)), "| A1C:", sum(!is.na(meta$A1C)),
    "| A1C slope:", sum(!is.na(meta$A1C_slope)), "| urine ACR:", sum(!is.na(meta$UALBCR)), "\n\n")

# ---- 2. Association profiles ---------------------------------------------------
# partial correlation of feature with trait, adjusting for age and sex
# (= z / sqrt(N), so traits measured in different numbers of people are comparable)
assoc = function(Pm, mm, trait) {
  y = mm[[trait]]; ok = !is.na(y) & !is.na(mm$Age) & !is.na(mm$Sex)
  sapply(colnames(Pm), function(f) {
    s = summary(lm(y[ok] ~ Pm[ok, f] + mm$Age[ok] + mm$Sex[ok]))$coefficients
    t = s[2, 3]; df = sum(ok) - 4
    c(r = t / sqrt(t^2 + df), p = s[2, 4])
  })
}
A_all = lapply(trait_col, function(tc) assoc(P, meta, tc))
R = sapply(A_all, function(a) a["r", ])
Pv = sapply(A_all, function(a) a["p", ])

# Index features (like T2D index SNVs)
index = rownames(R)[Pv[, "SSPG"] < p_index | Pv[, "A1C"] < p_index]
# Align to "risk" direction (like aligning to the T2D risk allele): use SSPG sign,
# or A1C sign for features selected only through A1C
lead = ifelse(Pv[index, "SSPG"] <= Pv[index, "A1C"], "SSPG", "A1C")
align = sign(R[cbind(index, lead)])
Z = R[index, ] * align
cat("Index features:", length(index), "(", sum(!grepl("^prot_", index)), "metabolites,",
    sum(grepl("^prot_", index)), "proteins )\n")
cat("  selected via SSPG:", sum(lead == "SSPG"), "| via A1C:", sum(lead == "A1C"), "\n\n")

# ---- 3. Hard k-means on features; choose K ------------------------------------
km = function(x, k) kmeans(x, centers = k, nstart = 100, iter.max = 100)
gap = clusGap(Z, FUNcluster = function(x, k) km(x, k), K.max = K_max, B = 200, verbose = FALSE)
k_gap = maxSE(gap$Tab[, "gap"], gap$Tab[, "SE.sim"], method = "firstSEmax")
sil = sapply(2:K_max, function(k) mean(silhouette(km(Z, k)$cluster, dist(Z))[, 3]))
k_sil = (2:K_max)[which.max(sil)]
cat("Gap statistic (firstSEmax) K =", k_gap, "| best silhouette K =", k_sil, "\n")
K = max(2, k_gap)
if (K != k_sil) cat("Using gap-statistic K =", K, "(silhouette shown for reference)\n")
fit = km(Z, K)

# order clusters by size and name by their strongest traits
cl = fit$cluster
cent = aggregate(Z, by = list(cluster = cl), FUN = mean)
desc = apply(cent[, -1], 1, function(v) {
  o = order(abs(v), decreasing = TRUE)[1:3]
  paste(sprintf("%s%s", names(v)[o], ifelse(v[o] > 0, "+", "-")), collapse = " ")
})
cat("\n==== Clusters (mean aligned partial correlation with each trait) ====\n")
cent_print = cbind(n = as.vector(table(cl)), round(cent[, -1], 2), top_traits = desc)
print(cent_print)

# Stability: bootstrap people, recompute profiles, re-cluster, compare (adjusted Rand)
ari = function(a, b) {
  tab = table(a, b); n = sum(tab); c2 = function(x) x * (x - 1) / 2
  s = sum(c2(tab)); sa = sum(c2(rowSums(tab))); sb = sum(c2(colSums(tab)))
  e = sa * sb / c2(n); (s - e) / ((sa + sb) / 2 - e)
}
boot_ari = replicate(n_boot, {
  b = sample(nrow(P), replace = TRUE)
  Pb = P[b, index]; mb = meta[b, ]
  Rb = sapply(trait_col, function(tc) assoc(Pb, mb, tc)["r", ])
  ari(km(Rb * align, K)$cluster, cl)
})
cat("\nBootstrap stability (", n_boot, "resamples of people): median ARI =",
    round(median(boot_ari), 2), "[IQR", round(quantile(boot_ari, .25), 2), "to",
    round(quantile(boot_ari, .75), 2), "]\n")

# Features per cluster
feat_tab = data.frame(feature = index, cluster = cl, aligned_to = lead,
                      type = ifelse(grepl("^prot_", index), "protein", "metabolite"),
                      round(Z, 3), check.names = FALSE)
feat_tab = feat_tab[order(feat_tab$cluster, -feat_tab$SSPG), ]
write.csv(feat_tab, file.path(out, "index_features_clusters.csv"), row.names = FALSE)
cat("\nTop features per cluster (by aligned SSPG association):\n")
for (k in sort(unique(cl))) {
  f = feat_tab$feature[feat_tab$cluster == k]
  cat(sprintf("  C%d (%d features; %d proteins): %s\n", k, length(f), sum(grepl("^prot_", f)),
              paste(head(f, 6), collapse = ", ")))
}

# ---- 4. Partitioned scores and held-out outcomes -------------------------------
Ps = scale(P[, index])
scores = sapply(sort(unique(cl)), function(k) {
  f = index[cl == k]
  rowMeans(sweep(Ps[, f, drop = FALSE], 2, align[cl == k], "*"))
})
colnames(scores) = paste0("C", sort(unique(cl)))
scores = scale(scores)
write.csv(data.frame(SubjectID = rownames(P), scores), file.path(out, "partitioned_scores.csv"), row.names = FALSE)

meta$dysglycemic = ifelse(is.na(meta$Class), NA, as.integer(meta$Class != "Control"))
outcomes = c(A1C_slope = "A1C slope (A1C units/yr)", logUALBCR = "log urine albumin/creatinine",
             dysglycemic = "Prediabetic/diabetic/crossover vs control")
res = do.call(rbind, lapply(names(outcomes), function(o) {
  do.call(rbind, lapply(colnames(scores), function(s) {
    d = data.frame(y = meta[[o]], sc = scores[, s], Age = meta$Age, Sex = meta$Sex)
    d = d[complete.cases(d), ]
    if (o == "dysglycemic") {
      m = glm(y ~ sc + Age + Sex, data = d, family = binomial)
      cf = summary(m)$coefficients["sc", ]
      data.frame(outcome = o, score = s, n = nrow(d), estimate = round(exp(cf[1]), 2),
                 scale = "OR per SD", p = signif(cf[4], 2))
    } else {
      m = lm(y ~ sc + Age + Sex, data = d)
      cf = summary(m)$coefficients["sc", ]
      data.frame(outcome = o, score = s, n = nrow(d), estimate = signif(cf[1], 2),
                 scale = "beta per SD", p = signif(cf[4], 2))
    }
  }))
}))
res$FDR = signif(p.adjust(res$p, "BH"), 2)
write.csv(res, file.path(out, "partitioned_scores_vs_outcomes.csv"), row.names = FALSE)
cat("\n==== Partitioned scores vs held-out outcomes (adjusted for age and sex) ====\n")
print(res, row.names = FALSE)

# ---- 5. Figures ------------------------------------------------------------------
pdf(file.path(out, "suzuki_style_figures.pdf"), width = 11, height = 8.5)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
plot(1:K_max, gap$Tab[, "gap"], type = "b", pch = 19, xlab = "K", ylab = "Gap statistic",
     main = "Choosing K: gap statistic")
arrows(1:K_max, gap$Tab[, "gap"] - gap$Tab[, "SE.sim"], 1:K_max, gap$Tab[, "gap"] + gap$Tab[, "SE.sim"],
       angle = 90, code = 3, length = 0.03); abline(v = K, lty = 2)
plot(2:K_max, sil, type = "b", pch = 19, xlab = "K", ylab = "Mean silhouette", main = "Silhouette")
abline(v = K, lty = 2)

# Heatmap: features (rows, grouped by cluster) x traits
o = order(cl, -Z[, "SSPG"])
M = Z[o, ]; M[M > 0.6] = 0.6; M[M < -0.6] = -0.6
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2))
image(1:ncol(M), 1:nrow(M), t(M), col = colorRampPalette(c("#2E86C1", "white", "#C0392B"))(64),
      zlim = c(-0.6, 0.6), axes = FALSE, xlab = "", ylab = "Index features (grouped by cluster)",
      main = "Aligned trait-association profiles of index features (partial r, age/sex adjusted)")
axis(1, 1:ncol(M), colnames(M), las = 2)
brk = cumsum(table(cl[o])); abline(h = brk[-length(brk)] + 0.5, lwd = 2)
axis(2, at = brk - table(cl[o]) / 2, labels = paste0("C", names(brk)), las = 1, tick = FALSE)

# Cluster centroid profiles
par(mar = c(5, 4.5, 3, 1))
pal = c("#C0392B", "#2E86C1", "#27AE60", "#8E44AD", "#E67E22", "#16A085", "#7F8C8D", "#F1C40F", "#34495E", "#D35400")
matplot(t(as.matrix(cent[, -1])), type = "b", pch = 19, lty = 1, col = pal[1:K], xaxt = "n",
        ylab = "Mean aligned partial r", xlab = "", main = "Cluster profiles across cardiometabolic traits")
axis(1, 1:ncol(Z), colnames(Z), las = 2); abline(h = 0, lty = 2)
legend("topright", paste0("C", 1:K, " (n=", table(cl), ")"), col = pal[1:K], pch = 19, bty = "n")

hist(boot_ari, breaks = 20, col = "grey80", main = "Bootstrap stability of feature clusters",
     xlab = "Adjusted Rand index vs full-data clustering")
dev.off()

saveRDS(list(Z = Z, cluster = cl, centers = cent, scores = scores, meta = meta, outcomes = res,
             gap = gap, sil = sil, boot_ari = boot_ari), file.path(out, "suzuki_style_results.rds"))
sink()
