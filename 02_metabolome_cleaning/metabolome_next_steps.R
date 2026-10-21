# =============================================================================
# STAT 555 | Dr. Wood T2D project | iPOP plasma metabolomics: EDA next steps
#
#  Step 1  Flag placeholder / non-detect values as missing, filter, impute
#  Step 2  Heatmap with each metabolite scaled (z-scores)
#  Step 3  PCA re-colored by insulin resistance (IR/IS), sex and BMI
#  Step 4  Does PC1 (the "fatty acid" axis) relate to SSPG?
#  Step 5  Tentative identities of the top PC1 features (formula from m/z)
#
# Inputs : metabolome_log2.csv (from download_iPOP_metabolome_proteome.R)
#          meta/ SubjectInfo.csv, SubjectClass.csv, VisitSchedules.csv, clinical_tests.txt
#          (public iPOP mirror: github.com/gmiaslab/TemporalMultiomicsDiabetes)
# Base R only. Run: Rscript metabolome_next_steps.R
# =============================================================================

set.seed(555)
out = "results"
dir.create(out, showWarnings = FALSE)
log_file = file.path(out, "summary.txt")
sink(log_file, split = TRUE)

read_any = function(path, sep) {
  txt = readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(txt) == 1) txt = strsplit(txt, "\r", fixed = TRUE)[[1]]
  txt = gsub("\r", "", sub("^﻿", "", txt), fixed = TRUE)
  read.table(text = txt, sep = sep, header = TRUE, quote = "\"", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}

# ---- Load ----------------------------------------------------------------------
d = read.csv("metabolome_log2.csv", check.names = FALSE, stringsAsFactors = FALSE)
X = as.matrix(d[, -1]); rownames(X) = d$SampleID
subj_id = sub("-.*$", "", rownames(X))

subj   = read_any("meta/SubjectInfo.csv", ",")
sclass = read_any("meta/SubjectClass.csv", ",")
visits = read_any("meta/VisitSchedules.csv", ",")
clin   = read_any("meta/clinical_tests.txt", "\t")
subj = merge(subj, sclass, by = "SubjectID", all.x = TRUE)
subj$IR_IS_classification[subj$IR_IS_classification == "Unknown"] = NA

samp = data.frame(SampleID = rownames(X), SubjectID = subj_id, stringsAsFactors = FALSE)
samp$Event = visits$Event[match(samp$SampleID, visits$VisitID)]
samp$Date  = visits$CollectionDate[match(samp$SampleID, visits$VisitID)]
samp = cbind(samp, subj[match(samp$SubjectID, subj$SubjectID),
                        c("Sex", "Age", "BMI", "SSPG", "IR_IS_classification", "Class")])

cat("==== Data ====\n")
cat(nrow(X), "samples x", ncol(X), "metabolite features from", length(unique(subj_id)), "people\n\n")

# =============================================================================
# STEP 1  Placeholder / non-detect values
# =============================================================================
# Every feature's median is >= 13 on the log2 scale (raw intensity ~8,000+).
# Values near 0 (raw intensity ~1) sit 15-25 log2 units (30,000 to 30 million fold)
# below the feature's typical level: these are fill-ins for "not detected",
# not real measurements. Rule: a value more than 10 log2 units (> 1,000-fold)
# below that feature's median is treated as missing.
cut_below = 10
med = apply(X, 2, median)
dev = sweep(X, 2, med)
flag = dev < -cut_below
cat("==== Step 1: placeholder / non-detect values ====\n")
cat("Values <= 0 on log2 scale:", sum(X <= 0), "\n")
cat("Values flagged as missing (>", 2^cut_below, "fold below feature median):", sum(flag),
    sprintf("(%.2f%% of all values)\n", 100 * mean(flag)))
cat("Features with >= 1 flagged value:", sum(colSums(flag) > 0), "\n")
cat("Samples with >= 1 flagged value:", sum(rowSums(flag) > 0), "\n")
cat("Very high values (> 256-fold above feature median), kept but noted:", sum(dev > 8), "\n")

Xna = X; Xna[flag] = NA
miss_feat = colMeans(is.na(Xna))
miss_samp = rowMeans(is.na(Xna))
max_miss = 0.20
keep = miss_feat <= max_miss
cat("Features dropped (> 20% missing):", sum(!keep), "\n")
Xf = Xna[, keep]

# Imputation: values missing because they are below detection -> impute low.
# Half of the feature's smallest observed raw value = observed log2 minimum minus 1.
impute_halfmin = function(m) {
  for (j in seq_len(ncol(m))) {
    na = is.na(m[, j])
    if (any(na)) m[na, j] = min(m[!na, j]) - 1
  }
  m
}
Xc = impute_halfmin(Xf)
cat("Imputed values:", sum(is.na(Xf)), "\n")

worst = head(sort(miss_samp, decreasing = TRUE), 5)
cat("Samples with the most flagged values (fraction of features):\n"); print(round(worst, 3))

# Gross outlier samples (likely failed injections): many non-detects, or a large
# share of features far from everyone else (|z| > 4).
zfrac = rowMeans(abs(scale(Xc)) > 4)
bad = rownames(Xc)[miss_samp[rownames(Xc)] > 0.10 | zfrac > 0.25]
cat("\nSamples removed as gross outliers:\n")
print(data.frame(sample = bad, frac_flagged = round(miss_samp[bad], 3), frac_extreme = round(zfrac[bad], 3)),
      row.names = FALSE)
Xc = Xc[!rownames(Xc) %in% bad, ]
samp = samp[match(rownames(Xc), samp$SampleID), ]
cat("Clean matrix:", nrow(Xc), "samples x", ncol(Xc), "features\n\n")

write.csv(data.frame(SampleID = rownames(Xc), Xc, check.names = FALSE),
          file.path(out, "metabolome_log2_clean.csv"), row.names = FALSE)

# Before / after PCA, to see whether placeholder values created the earlier outliers
pc_raw = prcomp(X, scale. = TRUE)
pc     = prcomp(Xc, scale. = TRUE)
ve = 100 * pc$sdev^2 / sum(pc$sdev^2)
ve_raw = 100 * pc_raw$sdev^2 / sum(pc_raw$sdev^2)
far = function(p) { s = scale(p$x[, 1:2]); sum(sqrt(rowSums(s^2)) > 4) }
cat("\nPCA variance explained, PC1-PC5 (true % of ALL variance):\n")
cat("  raw   :", round(ve_raw[1:5], 1), "\n  clean :", round(ve[1:5], 1), "\n")
cat("Samples > 4 SD from the PCA center: raw =", far(pc_raw), "| clean =", far(pc), "\n\n")

# =============================================================================
# STEP 2  Scaled heatmap
# =============================================================================
# One profile per person (median of healthy visits) keeps the heatmap readable;
# top 100 most variable features; each metabolite z-scored across people.
healthy = !is.na(samp$Event) & samp$Event == "Healthy"
P = t(sapply(split(which(healthy), samp$SubjectID[healthy]),
             function(i) apply(Xc[i, , drop = FALSE], 2, median)))
pmeta = subj[match(rownames(P), subj$SubjectID), ]
top = names(sort(apply(P, 2, var), decreasing = TRUE))[1:100]
Z = scale(P[, top]); Z[Z > 3] = 3; Z[Z < -3] = -3
ir_col = c(IR = "#C0392B", IS = "#2E86C1")[pmeta$IR_IS_classification]; ir_col[is.na(ir_col)] = "grey85"
sex_col = c(F = "#8E44AD", M = "#F39C12")[pmeta$Sex]; sex_col[is.na(sex_col)] = "grey85"

pdf(file.path(out, "step2_scaled_heatmap.pdf"), width = 11, height = 9)
heatmap(t(Z), scale = "none", col = colorRampPalette(c("#2E86C1", "white", "#C0392B"))(64),
        ColSideColors = ir_col, labCol = FALSE, cexRow = 0.35,
        distfun = function(x) as.dist(1 - cor(t(x))),
        hclustfun = function(d) hclust(d, "average"),
        main = "Top 100 variable metabolites, z-scored (columns = people; bar: red IR, blue IS, grey unknown)")
dev.off()
cat("==== Step 2: scaled heatmap saved (", nrow(P), "people x 100 features )\n\n")

# =============================================================================
# STEP 3  PCA re-colored by IR/IS, sex, BMI
# =============================================================================
scores = as.data.frame(pc$x[, 1:5])
scores$SampleID = rownames(Xc)
S = cbind(samp, scores[, 1:5])

pdf(file.path(out, "step3_PCA_recolored.pdf"), width = 12, height = 4.3)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
xl = sprintf("PC1 (%.1f%%)", ve[1]); yl = sprintf("PC2 (%.1f%%)", ve[2])
c1 = c(IR = "#C0392B", IS = "#2E86C1")[S$IR_IS_classification]; c1[is.na(c1)] = "grey80"
o = order(!is.na(S$IR_IS_classification))
plot(S$PC1[o], S$PC2[o], col = adjustcolor(c1[o], 0.7), pch = 19, cex = 0.7, xlab = xl, ylab = yl,
     main = "Insulin resistance (SSPG)")
legend("topright", c("IR", "IS", "unknown"), col = c("#C0392B", "#2E86C1", "grey80"), pch = 19, bty = "n")
c2 = c(F = "#8E44AD", M = "#F39C12")[S$Sex]; c2[is.na(c2)] = "grey80"
plot(S$PC1, S$PC2, col = adjustcolor(c2, 0.7), pch = 19, cex = 0.7, xlab = xl, ylab = yl, main = "Sex")
legend("topright", c("Female", "Male"), col = c("#8E44AD", "#F39C12"), pch = 19, bty = "n")
bmi_pal = colorRampPalette(c("#2E86C1", "#F4D03F", "#C0392B"))(50)
bi = cut(S$BMI, breaks = seq(min(S$BMI, na.rm = TRUE), max(S$BMI, na.rm = TRUE), length.out = 51),
         include.lowest = TRUE, labels = FALSE)
c3 = ifelse(is.na(bi), "grey80", bmi_pal[bi])
plot(S$PC1, S$PC2, col = adjustcolor(c3, 0.8), pch = 19, cex = 0.7, xlab = xl, ylab = yl, main = "BMI")
legend("topright", c(sprintf("BMI %.0f", min(S$BMI, na.rm = TRUE)), sprintf("BMI %.0f", max(S$BMI, na.rm = TRUE))),
       col = c(bmi_pal[1], bmi_pal[50]), pch = 19, bty = "n")
dev.off()

# How much of each PC is "who the person is" vs visit-to-visit change?
cat("==== Step 3: what drives the top PCs (sample level) ====\n")
pc_tab = do.call(rbind, lapply(paste0("PC", 1:5), function(p) {
  y = S[[p]]
  r2_subj = summary(lm(y ~ factor(S$SubjectID)))$r.squared
  p_sex = tryCatch(wilcox.test(y ~ S$Sex)$p.value, error = function(e) NA)
  data.frame(PC = p, pct_var = round(ve[as.integer(sub("PC", "", p))], 1),
             between_person_R2 = round(r2_subj, 2),
             rho_BMI = round(cor(y, S$BMI, method = "spearman", use = "complete.obs"), 2),
             p_sex = signif(p_sex, 2),
             rho_date = round(cor(y, S$Date, method = "spearman", use = "complete.obs"), 2))
}))
print(pc_tab, row.names = FALSE)
cat("(between_person_R2 = share of the PC explained by which person the sample came from)\n\n")

# =============================================================================
# STEP 4  PC1 (and PC2-5) vs SSPG, at the person level
# =============================================================================
clin$SubjectID = sub("-.*$", "", clin$VisitID)
clin_ev = visits$Event[match(clin$VisitID, visits$VisitID)]
ch = clin[!is.na(clin_ev) & clin_ev == "Healthy", ]
num = function(v) suppressWarnings(as.numeric(v))
labs = aggregate(cbind(A1C = num(ch$A1C), GLU = num(ch$GLU), INSF = num(ch$INSF), TGL = num(ch$TGL)),
                 by = list(SubjectID = ch$SubjectID), FUN = function(v) median(v, na.rm = TRUE))

Sh = S[healthy, ]
person = aggregate(Sh[, paste0("PC", 1:5)], by = list(SubjectID = Sh$SubjectID), FUN = mean)
person = merge(person, subj[, c("SubjectID", "Sex", "Age", "BMI", "SSPG", "IR_IS_classification")],
               by = "SubjectID", all.x = TRUE)
person = merge(person, labs, by = "SubjectID", all.x = TRUE)
for (v in c("A1C", "GLU", "INSF", "TGL")) person[[v]][is.nan(person[[v]])] = NA
write.csv(person, file.path(out, "person_level_PCs_and_clinical.csv"), row.names = FALSE)

cat("==== Step 4: PCs vs insulin resistance (one row per person, healthy visits) ====\n")
cat("People with SSPG:", sum(!is.na(person$SSPG)), "\n")
res4 = do.call(rbind, lapply(paste0("PC", 1:5), function(p) {
  ok = !is.na(person$SSPG)
  ct = cor.test(person[[p]][ok], person$SSPG[ok], method = "spearman", exact = FALSE)
  m = lm(SSPG ~ pc + BMI + Age + Sex, data = transform(person, pc = person[[p]]))
  cf = summary(m)$coefficients["pc", ]
  w = tryCatch(wilcox.test(person[[p]] ~ person$IR_IS_classification)$p.value, error = function(e) NA)
  data.frame(PC = p, rho_SSPG = round(ct$estimate, 2), p_rho = signif(ct$p.value, 2),
             p_adj_BMI_age_sex = signif(cf[4], 2), p_IR_vs_IS = signif(w, 2),
             rho_A1C = round(cor(person[[p]], person$A1C, method = "spearman", use = "complete.obs"), 2),
             rho_INSF = round(cor(person[[p]], person$INSF, method = "spearman", use = "complete.obs"), 2),
             rho_TGL = round(cor(person[[p]], person$TGL, method = "spearman", use = "complete.obs"), 2))
}))
print(res4, row.names = FALSE)

pdf(file.path(out, "step4_PC1_vs_SSPG.pdf"), width = 10, height = 4.5)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
cc = c(F = "#8E44AD", M = "#F39C12")[person$Sex]
plot(person$PC1, person$SSPG, pch = 19, col = adjustcolor(cc, 0.8), xlab = "PC1 score (person mean, healthy visits)",
     ylab = "SSPG (mg/dL)", main = sprintf("PC1 vs SSPG (rho = %.2f, p = %.2g)", res4$rho_SSPG[1], res4$p_rho[1]))
abline(h = 150, lty = 2, col = "grey50")
legend("topright", c("Female", "Male", "IR cutoff"), col = c("#8E44AD", "#F39C12", "grey50"),
       pch = c(19, 19, NA), lty = c(NA, NA, 2), bty = "n")
boxplot(PC1 ~ IR_IS_classification, data = person, col = c("#F5B7B1", "#AED6F1"),
        ylab = "PC1 score", xlab = "", main = sprintf("PC1 by IR/IS (Wilcoxon p = %.2g)", res4$p_IR_vs_IS[1]))
stripchart(PC1 ~ IR_IS_classification, data = person, vertical = TRUE, method = "jitter",
           pch = 19, cex = 0.6, add = TRUE)
dev.off()

# Feature-level screen against SSPG (person level, adjusted for BMI, age, sex)
Pp = P[person$SubjectID[!is.na(person$SSPG)], ]
pm = person[!is.na(person$SSPG), ]
fs = t(apply(Pp, 2, function(y) {
  cf = summary(lm(pm$SSPG ~ y + pm$BMI + pm$Age + pm$Sex))$coefficients
  cf[2, c(1, 4)]
}))
fs = data.frame(feature = rownames(fs), effect = fs[, 1], p = fs[, 2])
fs$FDR = p.adjust(fs$p, "BH"); fs = fs[order(fs$p), ]
write.csv(fs, file.path(out, "step4_features_vs_SSPG.csv"), row.names = FALSE)
cat("\nFeature-by-feature SSPG screen (adjusted for BMI, age, sex; n =", nrow(pm), "people):\n")
cat("  features with p < 0.05:", sum(fs$p < 0.05), "of", nrow(fs), "(about", round(0.05 * nrow(fs)), "expected by chance)\n")
cat("  features with FDR < 0.10:", sum(fs$FDR < 0.10), "\n")
print(head(fs, 8), row.names = FALSE, digits = 3)

# =============================================================================
# STEP 5  Tentative identities of top PC1 features (molecular formula from m/z)
# =============================================================================
# Feature names are mode_mz_RT. For negative mode assume [M-H]-, positive [M+H]+.
# Search CcHhOo formulas (no N/P/S) within 5 ppm. This gives a formula consistent
# with the mass, NOT a confirmed identity. Confirm with iPOP_Metablolite_Annotation.xlsx.
mono = c(C = 12, H = 1.0078250319, O = 15.9949146221); proton = 1.00727646688
find_cho = function(neutral, ppm = 5) {
  hits = c()
  for (C in 6:26) for (O in 2:6) {
    H = round((neutral - C * mono["C"] - O * mono["O"]) / mono["H"])
    if (H < C || H > 2 * C + 2 || H %% 2 != 0) next
    m = C * mono["C"] + H * mono["H"] + O * mono["O"]
    err = 1e6 * (m - neutral) / neutral
    if (abs(err) <= ppm) hits = c(hits, sprintf("C%dH%dO%d (%.1f ppm, DBE %g)", C, H, O, err, C - H / 2 + 1))
  }
  if (length(hits) == 0) "no CHO match" else paste(hits, collapse = "; ")
}
load1 = sort(pc$rotation[, 1])
top_pc1 = names(c(head(load1, 12), tail(load1, 6)))
parts = do.call(rbind, strsplit(top_pc1, "_"))
mz = as.numeric(parts[, 2]); mode = parts[, 1]
neutral = ifelse(substr(mode, 1, 1) == "n", mz + proton, mz - proton)
ann = data.frame(feature = top_pc1, loading = round(pc$rotation[top_pc1, 1], 3),
                 RT_min = as.numeric(parts[, 3]),
                 cor_with_SSPG_p = signif(fs$p[match(top_pc1, fs$feature)], 2),
                 candidate_formula = vapply(neutral, find_cho, ""))
write.csv(ann, file.path(out, "step5_top_PC1_features_formulas.csv"), row.names = FALSE)
cat("\n==== Step 5: top PC1 features and CHO formulas consistent with their mass ====\n")
print(ann, row.names = FALSE)

# also: how tightly do the top PC1 features move together?
r = cor(P[, head(names(load1), 12)])
cat("\nMedian correlation among the 12 strongest PC1 features (person level):",
    round(median(r[upper.tri(r)]), 2), "\n")
sink()
