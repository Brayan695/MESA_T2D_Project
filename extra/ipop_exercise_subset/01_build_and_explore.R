# =============================================================================
# STAT 555 | Multi-omic Approach to T2D (Dr. Wood)
# Open-access iPOP data: plasma proteomics + metabolomics (+ lipidomics)
# Builds analysis-ready tables, then runs a first-pass exploration.
#
# Source: Stanford iPOP cohort (Zhou et al. 2019 Nature; Contrepois et al.
# 2020 Cell exercise sub-study), redistributed in
# github.com/gmiaslab/TemporalMultiomicsDiabetes (MIT license).
#
# Run from the folder that contains this script:  Rscript 01_build_and_explore.R
# Base R only, no packages needed.
# =============================================================================

raw_dir = "raw"
out_dir = "processed"
res_dir = "results"
dir.create(out_dir, showWarnings = FALSE)
dir.create(res_dir, showWarnings = FALSE)

# ---- 1. Read raw files -------------------------------------------------------
# Some source files start with a UTF-8 byte-order mark; strip it from the first header.
strip_bom = function(df) { n1 = iconv(names(df)[1], "UTF-8", "ASCII", sub = ""); names(df)[1] = sub("^X\\.U\\.FEFF\\.", "", n1); df }
prot_raw = read.csv(file.path(raw_dir, "Proteomics.csv"),   row.names = 1, check.names = FALSE)
met_raw  = read.csv(file.path(raw_dir, "Metabolomics.csv"), row.names = 1, check.names = FALSE)
lip_raw  = read.csv(file.path(raw_dir, "Lipidomics.csv"),   row.names = 1, check.names = FALSE)
subj     = strip_bom(read.csv(file.path(raw_dir, "SubjectInfo.csv"),  stringsAsFactors = FALSE))
sclass   = strip_bom(read.csv(file.path(raw_dir, "SubjectClass.csv"), stringsAsFactors = FALSE))
ogtt     = strip_bom(read.csv(file.path(raw_dir, "addInfo.csv"),      check.names = FALSE, stringsAsFactors = FALSE))
clin     = strip_bom(read.delim(file.path(raw_dir, "clinical_tests.txt"), stringsAsFactors = FALSE))

# ---- 2. Sample annotation (exercise time course) ------------------------------
# Sample IDs look like ZOZOW1T-E11; suffix E11..E15 = exercise timepoints.
tp_map = c(E11 = "Baseline", E12 = "2 min", E13 = "15 min", E14 = "30 min", E15 = "1 hour")
annot_samples = function(ids) {
  data.frame(SampleID  = ids,
             SubjectID = sub("-.*$", "", ids),
             TimeCode  = sub("^.*-", "", ids),
             Timepoint = unname(tp_map[sub("^.*-", "", ids)]),
             stringsAsFactors = FALSE)
}

# ---- 3. Subject-level metadata ------------------------------------------------
# Clinical labs come from routine (non-exercise) visits. Summarize each subject
# with the median over "Healthy" visits only (no infection, immunization, etc.).
num = function(x) suppressWarnings(as.numeric(x))
clin$SubjectID = sub("-.*$", "", clin$VisitID)
clin_h = clin[clin$CL4 == "Healthy", ]
lab_vars = c("A1C", "GLU", "INSF", "TGL", "HDL", "LDL", "CHOL", "HSCRP")
lab_med = aggregate(sapply(clin_h[, lab_vars], num),
                    by = list(SubjectID = clin_h$SubjectID),
                    FUN = function(v) median(v, na.rm = TRUE))
names(lab_med)[-1] = paste0(lab_vars, "_median")
for (j in 2:ncol(lab_med)) lab_med[[j]][is.nan(lab_med[[j]])] = NA

ogtt1 = ogtt[ogtt$OGTT_Number == 1, c("SubjectID", "Matsuda", "DI")]

meta = merge(subj, sclass, by = "SubjectID", all.x = TRUE)
names(meta)[names(meta) == "Class"] = "GlycemicClass"
meta = merge(meta, lab_med, by = "SubjectID", all.x = TRUE)
meta = merge(meta, ogtt1,   by = "SubjectID", all.x = TRUE)
meta$IR_IS_classification[meta$IR_IS_classification == "Unknown"] = NA

# ADA-style glycemic status from median A1C (assignment-friendly outcome)
meta$A1C_status = cut(meta$A1C_median, breaks = c(-Inf, 5.7, 6.5, Inf), right = FALSE,
                      labels = c("Normal", "Prediabetes", "T2D"))

omic_subjects = unique(sub("-.*$", "", rownames(prot_raw)))
meta = meta[meta$SubjectID %in% omic_subjects, ]
write.csv(meta, file.path(out_dir, "subject_metadata.csv"), row.names = FALSE)

# ---- 4. Clean omics: log2, drop constant features, make names unique ---------
prep = function(m) {
  m = as.matrix(m)
  m[m <= 0] = NA
  m = log2(m)
  keep = apply(m, 2, function(v) sum(!is.na(v)) >= 0.8 * length(v) && sd(v, na.rm = TRUE) > 0)
  m = m[, keep, drop = FALSE]
  colnames(m) = make.unique(colnames(m))
  m
}
prot = prep(prot_raw)
met  = prep(met_raw)
lip  = prep(lip_raw)

# Long time-course tables (all timepoints)
write.csv(cbind(annot_samples(rownames(prot)), prot), file.path(out_dir, "proteomics_log2_timecourse.csv"),   row.names = FALSE)
write.csv(cbind(annot_samples(rownames(met)),  met),  file.path(out_dir, "metabolomics_log2_timecourse.csv"), row.names = FALSE)
write.csv(cbind(annot_samples(rownames(lip)),  lip),  file.path(out_dir, "lipidomics_log2_timecourse.csv"),   row.names = FALSE)

# Baseline only (one row per subject, resting state): main cross-sectional data
baseline = function(m) {
  b = m[grepl("-E11$", rownames(m)), , drop = FALSE]
  rownames(b) = sub("-E11$", "", rownames(b))
  b
}
prot_b = baseline(prot)
met_b  = baseline(met)
lip_b  = baseline(lip)
common = Reduce(intersect, list(rownames(prot_b), rownames(met_b), meta$SubjectID))
prot_b = prot_b[common, ]
met_b  = met_b[common, ]
meta_b = meta[match(common, meta$SubjectID), ]

write.csv(data.frame(SubjectID = common, prot_b, check.names = FALSE), file.path(out_dir, "proteomics_log2_baseline.csv"),   row.names = FALSE)
write.csv(data.frame(SubjectID = common, met_b,  check.names = FALSE), file.path(out_dir, "metabolomics_log2_baseline.csv"), row.names = FALSE)
write.csv(data.frame(SubjectID = rownames(lip_b), lip_b, check.names = FALSE), file.path(out_dir, "lipidomics_log2_baseline.csv"), row.names = FALSE)

cat("\n==== Data summary ====\n")
cat("Subjects with baseline proteomics + metabolomics:", length(common), "\n")
cat("Proteins:", ncol(prot_b), " Metabolites:", ncol(met_b), " Lipids:", ncol(lip_b), "\n")
cat("\nInsulin resistance (SSPG >= 150 = IR):\n"); print(table(meta_b$IR_IS_classification, useNA = "ifany"))
cat("\nStudy glycemic class:\n");               print(table(meta_b$GlycemicClass, useNA = "ifany"))
cat("\nA1C-based status (median of healthy visits):\n"); print(table(meta_b$A1C_status, useNA = "ifany"))

# ---- 5. PCA per omic, colored by IR/IS ---------------------------------------
pca_plot = function(m, lab, main) {
  m = scale(m)
  m[is.na(m)] = 0
  pc = prcomp(m)
  ve = round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  col = c(IR = "#C0392B", IS = "#2E86C1")[lab]
  col[is.na(col)] = "grey60"
  plot(pc$x[, 1], pc$x[, 2], pch = 19, col = col,
       xlab = paste0("PC1 (", ve[1], "%)"), ylab = paste0("PC2 (", ve[2], "%)"), main = main)
  legend("topright", c("IR", "IS", "Unknown"), col = c("#C0392B", "#2E86C1", "grey60"), pch = 19, bty = "n")
}
pdf(file.path(res_dir, "pca_baseline.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))
pca_plot(prot_b, meta_b$IR_IS_classification, "Plasma proteomics (baseline)")
pca_plot(met_b,  meta_b$IR_IS_classification, "Plasma metabolomics (baseline)")
dev.off()

# ---- 6. Feature-wise association with SSPG (continuous insulin resistance) ----
# log2(feature) ~ SSPG + Age + Sex + BMI ; BH-adjusted
assoc = function(m, meta, outcome = "SSPG") {
  ok = !is.na(meta[[outcome]]) & !is.na(meta$Age) & !is.na(meta$BMI) & !is.na(meta$Sex)
  d  = meta[ok, ]
  res = t(apply(m[ok, , drop = FALSE], 2, function(y) {
    fit = try(lm(y ~ d[[outcome]] + d$Age + d$Sex + d$BMI), silent = TRUE)
    if (inherits(fit, "try-error")) return(c(NA, NA, NA))
    cf = summary(fit)$coefficients
    if (nrow(cf) < 2) return(c(NA, NA, NA))
    cf[2, c(1, 3, 4)]
  }))
  out = data.frame(feature = colnames(m), beta_per_unit = res[, 1], t = res[, 2], p = res[, 3])
  out$FDR = p.adjust(out$p, "BH")
  out = out[order(out$p), ]
  attr(out, "n") = sum(ok)
  out
}
prot_sspg = assoc(prot_b, meta_b)
met_sspg  = assoc(met_b,  meta_b)
write.csv(prot_sspg, file.path(res_dir, "proteomics_vs_SSPG.csv"),   row.names = FALSE)
write.csv(met_sspg,  file.path(res_dir, "metabolomics_vs_SSPG.csv"), row.names = FALSE)

cat("\n==== Top proteins vs SSPG (adj. Age, Sex, BMI; n =", attr(prot_sspg, "n"), ") ====\n")
print(head(prot_sspg, 10), row.names = FALSE, digits = 3)
cat("\n==== Top metabolites vs SSPG (adj. Age, Sex, BMI; n =", attr(met_sspg, "n"), ") ====\n")
print(head(met_sspg, 10), row.names = FALSE, digits = 3)

# Sanity check on known T2D/IR metabolites (BCAAs, glycine)
known = grep("Leucine|Isoleucine|Valine|Glycine$|^Glycine|Alpha-ketoisovaleric", met_sspg$feature, value = TRUE)
cat("\nKnown insulin-resistance metabolites:\n")
print(met_sspg[met_sspg$feature %in% known, ], row.names = FALSE, digits = 3)

# ---- 7. Cross-omic correlation of top features --------------------------------
top_p = head(prot_sspg$feature, 15)
top_m = head(met_sspg$feature, 15)
cc = cor(prot_b[, top_p], met_b[, top_m], method = "spearman", use = "pairwise.complete.obs")
write.csv(cc, file.path(res_dir, "crossomic_spearman_top15.csv"))
pdf(file.path(res_dir, "crossomic_heatmap_top15.pdf"), width = 9, height = 8)
heatmap(cc, scale = "none", col = colorRampPalette(c("#2E86C1", "white", "#C0392B"))(51),
        zlim = c(-1, 1), margins = c(12, 8), main = "Spearman: top SSPG proteins x metabolites")
dev.off()

cat("\nDone. Tables in ./processed, results in ./results\n")
