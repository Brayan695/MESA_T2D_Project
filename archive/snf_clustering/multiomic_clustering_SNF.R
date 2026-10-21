# =============================================================================
# STAT 555 | Multi-omic Approach to T2D (Dr. Wood)
# Integrative clustering of iPOP plasma METABOLOMICS + PROTEOMICS
#
# Question: do people fall into molecular subgroups ("metabotypes") when both
# omics are combined, and do those subgroups line up with insulin resistance
# (SSPG), glycemia (A1C, fasting glucose) and prediabetes status?
#
# Method: Similarity Network Fusion (SNF; Wang et al. 2014, Nature Methods)
#   1. Collapse repeated visits to one profile per person (median of healthy visits)
#   2. Build a patient-similarity network for each omic
#   3. Fuse the two networks so structure shared by both omics is reinforced
#   4. Spectral clustering of the fused network; choose k by eigengap,
#      silhouette and resampling stability
#   5. Test clusters against SSPG / IR-IS / A1C / FPG / BMI, and find the
#      metabolites and proteins that drive each cluster
#
# Inputs (same folder as this script):
#   metabolome_log2.csv, proteome_log2.csv  (from download_iPOP_metabolome_proteome.R)
# Subject/visit metadata is downloaded automatically from the public iPOP
# GitHub mirror (gmiaslab/TemporalMultiomicsDiabetes) into ./meta
#
# Packages: base R + 'cluster' (ships with R). Run: Rscript multiomic_clustering_SNF.R
# =============================================================================

set.seed(555)
library(cluster)

met_file = "metabolome_log2.csv"
pro_file = "proteome_log2.csv"
out_dir  = "results_SNF"
meta_dir = "meta"
dir.create(out_dir,  showWarnings = FALSE)
dir.create(meta_dir, showWarnings = FALSE)

# ---- Tuning parameters ---------------------------------------------------------
n_top_met = 300    # most variable metabolites kept (balances the two omics)
n_top_pro = 300    # most variable proteins kept (all of them if fewer)
K_nn      = 12     # neighbors in SNF (rule of thumb: n_subjects / 8, between 10 and 30)
alpha     = 0.5    # SNF kernel width
T_iter    = 20     # SNF fusion iterations
k_range   = 2:6    # candidate number of clusters
n_boot    = 200    # resampling runs for stability
adjust_for = c("Sex")   # regress these out of every feature before clustering; set to character(0) for none

# ---- 0. Metadata ---------------------------------------------------------------
gh = "https://raw.githubusercontent.com/gmiaslab/TemporalMultiomicsDiabetes/main/data/"
meta_files = c("SubjectInfo.csv", "SubjectClass.csv", "VisitSchedules.csv", "clinical_tests.txt")
for (f in meta_files) {
  dest = file.path(meta_dir, f)
  if (!file.exists(dest)) download.file(paste0(gh, f), dest, mode = "wb", quiet = TRUE)
}
read_any = function(path, sep) {
  txt = readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(txt) == 1) txt = strsplit(txt, "\r", fixed = TRUE)[[1]]
  txt = gsub("\r", "", sub("^﻿", "", txt), fixed = TRUE)
  read.table(text = txt, sep = sep, header = TRUE, quote = "\"", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}
subj   = read_any(file.path(meta_dir, "SubjectInfo.csv"), ",")
sclass = read_any(file.path(meta_dir, "SubjectClass.csv"), ",")
visits = read_any(file.path(meta_dir, "VisitSchedules.csv"), ",")
clin   = read_any(file.path(meta_dir, "clinical_tests.txt"), "\t")
names(sclass)[names(sclass) == "Class"] = "GlycemicClass"
subj = merge(subj, sclass, by = "SubjectID", all.x = TRUE)
subj$IR_IS_classification[subj$IR_IS_classification == "Unknown"] = NA

# ---- 1. Read omics, keep healthy visits, one profile per person ---------------
read_omic = function(f) {
  d = read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  m = as.matrix(d[, -1]); rownames(m) = d$SampleID; m
}
met = read_omic(met_file)
pro = read_omic(pro_file)
common = intersect(rownames(met), rownames(pro))
met = met[common, ]; pro = pro[common, ]

event = visits$Event[match(common, visits$VisitID)]
healthy = !is.na(event) & event == "Healthy"
cat("Samples:", length(common), "| healthy visits used:", sum(healthy), "\n")

subj_id = sub("-.*$", "", common)
collapse = function(m) {
  m = m[healthy, , drop = FALSE]
  s = subj_id[healthy]
  out = t(sapply(split(seq_len(nrow(m)), s), function(i) apply(m[i, , drop = FALSE], 2, median)))
  out
}
met_s = collapse(met)
pro_s = collapse(pro)
ids = intersect(rownames(met_s), rownames(pro_s))
met_s = met_s[ids, ]; pro_s = pro_s[ids, ]
cat("Subjects with a healthy-visit profile in both omics:", length(ids), "\n")


# Subject-level clinical summary (median of healthy visits)
num = function(x) suppressWarnings(as.numeric(x))
clin$SubjectID = sub("-.*$", "", clin$VisitID)
clin_ev = visits$Event[match(clin$VisitID, visits$VisitID)]
clin_h = clin[!is.na(clin_ev) & clin_ev == "Healthy", ]
labs = c("A1C", "GLU", "INSF", "TGL", "HDL", "HSCRP")
lab_med = aggregate(sapply(clin_h[, labs], num), by = list(SubjectID = clin_h$SubjectID),
                    FUN = function(v) median(v, na.rm = TRUE))
for (j in labs) lab_med[[j]][is.nan(lab_med[[j]])] = NA
meta = merge(data.frame(SubjectID = ids), subj, by = "SubjectID", all.x = TRUE)
meta = merge(meta, lab_med, by = "SubjectID", all.x = TRUE)
meta = meta[match(ids, meta$SubjectID), ]

# Optional covariate adjustment. Sex strongly shapes plasma proteins and metabolites
# (e.g. hemoglobin, creatinine), and can dominate the clusters. Regressing it out
# lets the clustering focus on metabolic differences.
adjust = function(m) {
  if (length(adjust_for) == 0) return(m)
  cov = meta[, adjust_for, drop = FALSE]
  ok = complete.cases(cov)
  r = m
  r[ok, ] = apply(m[ok, , drop = FALSE], 2, function(y) {
    fit = lm(y ~ ., data = data.frame(y = y, cov[ok, , drop = FALSE]))
    resid(fit) + mean(y)
  })
  r
}
met_a = adjust(met_s)
pro_a = adjust(pro_s)

# Feature selection + z-scoring
top_var = function(m, n) m[, order(apply(m, 2, var), decreasing = TRUE)[seq_len(min(n, ncol(m)))], drop = FALSE]
met_z = scale(top_var(met_a, n_top_met))
pro_z = scale(top_var(pro_a, n_top_pro))

# ---- 2. Similarity Network Fusion (base R implementation of SNFtool) --------
sq_dist = function(X) { s = rowSums(X^2); D = outer(s, s, "+") - 2 * X %*% t(X); D[D < 0] = 0; D }

affinity = function(D, K = 20, sigma = 0.5) {
  eps = .Machine$double.eps
  D = (D + t(D)) / 2; diag(D) = 0
  srt = t(apply(D, 1, sort))
  mu = rowMeans(srt[, 2:(K + 1), drop = FALSE]) + eps
  Sig = outer(mu, mu, "+") / 3 + D / 3 + eps
  Sig[Sig <= eps] = eps
  W = dnorm(D, 0, sigma * Sig)
  (W + t(W)) / 2
}
norm_snf = function(X) {
  rs = rowSums(X) - diag(X); rs[rs == 0] = 1
  X = X / (2 * rs); diag(X) = 0.5; X
}
knn_sparse = function(W, K) {
  P = matrix(0, nrow(W), ncol(W))
  for (i in seq_len(nrow(W))) { j = order(W[i, ], decreasing = TRUE)[1:K]; P[i, j] = W[i, j] }
  P / rowSums(P)
}
snf = function(Wlist, K = 20, t = 20) {
  L = length(Wlist)
  Wlist = lapply(Wlist, function(W) { W = norm_snf(W); (W + t(W)) / 2 })
  S = lapply(Wlist, knn_sparse, K = K)
  for (it in seq_len(t)) {
    newW = vector("list", L)
    for (i in seq_len(L)) {
      others = Reduce(`+`, Wlist[-i]) / (L - 1)
      newW[[i]] = S[[i]] %*% others %*% t(S[[i]])
    }
    Wlist = lapply(newW, function(W) { W = norm_snf(W); (W + t(W)) / 2 })
  }
  W = Reduce(`+`, Wlist) / L
  W = W / rowSums(W)
  (W + t(W) + diag(nrow(W))) / 2
}
spectral = function(W, k) {
  d = rowSums(W); d[d == 0] = .Machine$double.eps
  Dm = diag(1 / sqrt(d))
  Lap = diag(nrow(W)) - Dm %*% W %*% Dm
  ev = eigen(Lap, symmetric = TRUE)
  U = ev$vectors[, ncol(ev$vectors):(ncol(ev$vectors) - k + 1), drop = FALSE]
  U = U / sqrt(rowSums(U^2))
  kmeans(U, centers = k, nstart = 100, iter.max = 100)$cluster
}
eigengap = function(W, ks) {
  d = rowSums(W); Dm = diag(1 / sqrt(d))
  ev = sort(eigen(diag(nrow(W)) - Dm %*% W %*% Dm, symmetric = TRUE, only.values = TRUE)$values)
  sapply(ks, function(k) ev[k + 1] - ev[k])
}
ari = function(a, b) {
  tab = table(a, b); n = sum(tab); c2 = function(x) x * (x - 1) / 2
  s = sum(c2(tab)); sa = sum(c2(rowSums(tab))); sb = sum(c2(colSums(tab)))
  e = sa * sb / c2(n); (s - e) / ((sa + sb) / 2 - e)
}
run_snf = function(Xm, Xp, K = K_nn) {
  Wm = affinity(sq_dist(Xm), K, alpha)
  Wp = affinity(sq_dist(Xp), K, alpha)
  list(W = snf(list(Wm, Wp), K, T_iter), Wm = Wm, Wp = Wp)
}

fit = run_snf(met_z, pro_z)
W = fit$W
dimnames(W) = list(ids, ids)

# ---- 3. Choose number of clusters --------------------------------------------
Dfused = as.dist(1 - W / max(W[upper.tri(W)]))
sel = data.frame(k = k_range, eigengap = eigengap(W, k_range), silhouette = NA, stability_ARI = NA)
cl_all = list()
for (k in k_range) {
  cl = spectral(W, k); cl_all[[as.character(k)]] = cl
  sel$silhouette[sel$k == k] = mean(silhouette(cl, Dfused)[, 3])
  # stability: recluster random 80% subsets, compare to full-data labels
  sel$stability_ARI[sel$k == k] = mean(replicate(n_boot, {
    idx = sample(length(ids), round(0.8 * length(ids)))
    f = run_snf(met_z[idx, ], pro_z[idx, ], K = min(K_nn, length(idx) - 2))
    ari(spectral(f$W, k), cl[idx])
  }))
}
sel$score = rank(sel$eigengap) + rank(sel$silhouette) + rank(sel$stability_ARI)
k_best = sel$k[which.max(sel$score)]
write.csv(sel, file.path(out_dir, "choose_k.csv"), row.names = FALSE)
cat("\n==== Choosing k ====\n"); print(round(sel, 3)); cat("Selected k =", k_best, "\n")

cluster_id = cl_all[[as.character(k_best)]]
# relabel clusters by increasing median SSPG for readability
ord = order(tapply(meta$SSPG, cluster_id, median, na.rm = TRUE))
cluster_id = match(cluster_id, ord)
meta$Cluster = factor(paste0("C", cluster_id))

# Single-omic clusterings for comparison (does fusion add anything?)
cl_met = spectral(fit$Wm, k_best); cl_pro = spectral(fit$Wp, k_best)
cat("Agreement (ARI) fused vs metabolome-only:", round(ari(cluster_id, cl_met), 2),
    "| fused vs proteome-only:", round(ari(cluster_id, cl_pro), 2),
    "| metabolome vs proteome:", round(ari(cl_met, cl_pro), 2), "\n")

# ---- 4. Clinical validation of clusters ----------------------------------------
cont = c("SSPG", "A1C", "GLU", "INSF", "BMI", "Age", "TGL", "HDL", "HSCRP")
val = do.call(rbind, lapply(cont, function(v) {
  x = num(meta[[v]]); ok = !is.na(x)
  meds = tapply(x, meta$Cluster, median, na.rm = TRUE)
  p = if (length(unique(meta$Cluster[ok])) > 1) kruskal.test(x[ok], meta$Cluster[ok])$p.value else NA
  data.frame(variable = v, t(round(meds, 2)), n = sum(ok), p_kruskal = signif(p, 3), check.names = FALSE)
}))
cat_test = function(v) {
  tb = table(meta$Cluster, meta[[v]])
  p = tryCatch(fisher.test(tb, simulate.p.value = TRUE, B = 1e4)$p.value, error = function(e) NA)
  list(table = tb, p = signif(p, 3))
}
ir = cat_test("IR_IS_classification"); gc = cat_test("GlycemicClass"); sx = cat_test("Sex")
write.csv(val, file.path(out_dir, "cluster_clinical_comparison.csv"), row.names = FALSE)
write.csv(meta, file.path(out_dir, "subject_clusters.csv"), row.names = FALSE)

cat("\n==== Cluster sizes ====\n"); print(table(meta$Cluster))
cat("\n==== Clinical medians by cluster (Kruskal-Wallis p) ====\n"); print(val, row.names = FALSE)
cat("\nIR vs IS by cluster (Fisher p =", ir$p, ")\n"); print(ir$table)
cat("\nGlycemic class by cluster (Fisher p =", gc$p, ")\n"); print(gc$table)
cat("\nSex by cluster (Fisher p =", sx$p, ")\n"); print(sx$table)

# Does cluster explain SSPG beyond BMI?
m0 = lm(SSPG ~ BMI + Age + Sex, data = meta)
m1 = lm(SSPG ~ BMI + Age + Sex + Cluster, data = meta)
cat("\nSSPG ~ BMI + Age + Sex (+ Cluster): partial F-test p =",
    signif(anova(m0, m1)$`Pr(>F)`[2], 3), "\n")

# ---- 5. Features that drive each cluster ---------------------------------------
drivers = function(Xs, label) {
  res = do.call(rbind, lapply(colnames(Xs), function(f) {
    x = Xs[, f]; p = kruskal.test(x, meta$Cluster)$p.value
    mz = tapply(scale(x)[, 1], meta$Cluster, mean)
    data.frame(omic = label, feature = f, p = p, top_cluster = names(which.max(mz)),
               t(round(mz, 2)), check.names = FALSE)
  }))
  res$FDR = p.adjust(res$p, "BH")
  res[order(res$p), ]
}
drv = rbind(drivers(met_a, "metabolome"), drivers(pro_a, "proteome"))
write.csv(drv, file.path(out_dir, "cluster_driver_features.csv"), row.names = FALSE)
cat("\n==== Top driver proteins (mean z-score per cluster) ====\n")
print(head(drv[drv$omic == "proteome", ], 12), row.names = FALSE, digits = 3)
cat("\n==== Top driver metabolites (IDs = mode_mz_RT; map names with iPOP_Metablolite_Annotation.xlsx) ====\n")
print(head(drv[drv$omic == "metabolome", ], 12), row.names = FALSE, digits = 3)

# ---- 6. Figures ------------------------------------------------------------------
pal = c("#2E86C1", "#C0392B", "#27AE60", "#8E44AD", "#E67E22", "#7F8C8D")[seq_len(k_best)]
ccol = pal[as.integer(meta$Cluster)]

pdf(file.path(out_dir, "SNF_clustering_figures.pdf"), width = 11, height = 8.5)

# (a) choosing k
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
plot(sel$k, sel$eigengap, type = "b", pch = 19, xlab = "k", ylab = "Eigengap", main = "Eigengap")
plot(sel$k, sel$silhouette, type = "b", pch = 19, xlab = "k", ylab = "Mean silhouette", main = "Silhouette")
plot(sel$k, sel$stability_ARI, type = "b", pch = 19, xlab = "k", ylab = "Mean ARI (80% subsamples)",
     main = "Stability", ylim = c(0, 1))
abline(v = k_best, lty = 2)

# (b) fused similarity network, ordered by cluster
par(mfrow = c(1, 1), mar = c(2, 2, 3, 2))
o = order(meta$Cluster, meta$SSPG)
Wp = W; diag(Wp) = NA
image(Wp[o, rev(o)], col = colorRampPalette(c("white", "#F5B041", "#922B21"))(64), axes = FALSE,
      main = paste0("Fused patient similarity (SNF), k = ", k_best))
br = cumsum(table(meta$Cluster)) / length(ids)
abline(h = 1 - br, v = br, col = "black", lwd = 1.5)   # within-cluster blocks run top-left to bottom-right

# (c) PCA of both omics combined
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
pc = prcomp(cbind(met_z, pro_z))
ve = round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
plot(pc$x[, 1:2], col = ccol, pch = 19, xlab = paste0("PC1 (", ve[1], "%)"),
     ylab = paste0("PC2 (", ve[2], "%)"), main = "Combined omics PCA by cluster")
legend("topright", levels(meta$Cluster), col = pal, pch = 19, bty = "n")
irc = c(IR = 17, IS = 1)[meta$IR_IS_classification]; irc[is.na(irc)] = 4
plot(pc$x[, 1:2], col = ccol, pch = irc, xlab = "PC1", ylab = "PC2",
     main = "Shape = insulin resistance")
legend("topright", c("IR", "IS", "unknown"), pch = c(17, 1, 4), bty = "n")

# (d) clinical traits by cluster
par(mfrow = c(2, 3), mar = c(4, 4.5, 3, 1))
for (v in c("SSPG", "A1C", "GLU", "INSF", "BMI", "TGL")) {
  x = num(meta[[v]])
  boxplot(x ~ meta$Cluster, col = adjustcolor(pal, 0.4), border = pal, xlab = "", ylab = v,
          main = paste0(v, "  (p = ", val$p_kruskal[val$variable == v], ")"), outline = FALSE)
  stripchart(x ~ meta$Cluster, vertical = TRUE, method = "jitter", pch = 19, cex = 0.6,
             col = pal, add = TRUE)
}

# (e) heatmap of top driver features
top_f = c(head(drv$feature[drv$omic == "metabolome"], 20), head(drv$feature[drv$omic == "proteome"], 20))
Z = cbind(scale(met_a), scale(pro_a))[o, top_f]
Z[Z > 2.5] = 2.5; Z[Z < -2.5] = -2.5
par(mfrow = c(1, 1), mar = c(9, 2, 3, 2))
image(1:ncol(Z), 1:nrow(Z), t(Z), col = colorRampPalette(c("#2E86C1", "white", "#C0392B"))(64),
      axes = FALSE, xlab = "", ylab = "", main = "Top 20 driver metabolites + 20 proteins (z-score)")
axis(1, 1:ncol(Z), colnames(Z), las = 2, cex.axis = 0.55)
abline(h = cumsum(table(meta$Cluster[o]))[-k_best] + 0.5, lwd = 2)
abline(v = 20.5, lwd = 2, lty = 2)
dev.off()

saveRDS(list(W = W, cluster = meta$Cluster, meta = meta, choose_k = sel, drivers = drv,
             met = met_a, pro = pro_a), file.path(out_dir, "SNF_results.rds"))
cat("\nDone. Results in ./", out_dir, "\n", sep = "")
