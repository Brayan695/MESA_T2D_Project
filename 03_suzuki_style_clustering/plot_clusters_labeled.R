# =============================================================================
# Labeled views of the Suzuki-style feature clusters
# Run after suzuki_style_clustering.R (reads results/suzuki_style_results.rds)
# Output: results/clusters_labeled.pdf and results/clusters_labeled_p1..p3.png
# =============================================================================

res = readRDS("results/suzuki_style_results.rds")
Z = res$Z; cl = res$cluster; meta = res$meta

# ---- Direction of each feature with its lead trait (undo the alignment sign) ----
read_any = function(path, sep) {
  txt = readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(txt) == 1) txt = strsplit(txt, "\r", fixed = TRUE)[[1]]
  txt = gsub("\r", "", sub("^﻿", "", txt), fixed = TRUE)
  read.table(text = txt, sep = sep, header = TRUE, quote = "\"", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}
met = read.csv("data/metabolome_log2_clean.csv", row.names = 1, check.names = FALSE)
pro = read.csv("data/proteome_log2.csv", row.names = 1, check.names = FALSE)
colnames(pro) = paste0("prot_", colnames(pro))
ids = intersect(rownames(met), rownames(pro))
X = cbind(as.matrix(met[ids, ]), as.matrix(pro[ids, ]))[, rownames(Z)]
visits = read_any("meta/VisitSchedules.csv", ",")
ev = visits$Event[match(rownames(X), visits$VisitID)]
h = !is.na(ev) & ev == "Healthy"; sid = sub("-.*$", "", rownames(X))
P = t(sapply(split(which(h), sid[h]), function(i) apply(X[i, , drop = FALSE], 2, median)))
P = P[meta$SubjectID, ]
raw_sign = sapply(colnames(P), function(f) {
  ok = !is.na(meta$SSPG)
  r_s = cor(P[ok, f], meta$SSPG[ok])
  r_a = cor(P[, f], meta$A1C, use = "complete.obs")
  if (abs(Z[f, "SSPG"]) >= abs(Z[f, "A1C"])) sign(r_s) else sign(r_a)
})

# ---- Labels -------------------------------------------------------------------
# * = tentative identity from accurate mass only (confirm with the iPOP annotation file)
known = c(
  "pRPLC_180.0654_2"    = "Hippuric acid*",
  "nRPLC_204.0666_4.3"  = "Indole-3-lactic acid*",
  "nHILIC_204.0665_5.1" = "Indole-3-lactic acid* (HILIC)",
  "nRPLC_149.0607_4.6"  = "Phenylpropionic acid*",
  "pRPLC_146.06_3"      = "Indole-3-carboxaldehyde*",
  "nHILIC_88.0403_8.9"  = "Alanine*",
  "nRPLC_313.2385_10.3" = "DiHOME*",
  "nRPLC_305.2486_10.7" = "Eicosatrienoic acid (DGLA)*",
  "nRPLC_251.2016_10"   = "Hexadecadienoic acid*",
  "nRPLC_249.1859_9.8"  = "Hexadecatrienoic acid*",
  "nRPLC_265.2171_10.3" = "Heptadecadienoic acid*",
  "nRPLC_267.233_10.6"  = "Heptadecenoic acid*",
  "nHILIC_281.2484_1"   = "Oleic acid*",
  "nHILIC_279.2328_1"   = "Linoleic acid*",
  "nRPLC_295.2278_9.9"  = "HODE*",
  "nRPLC_319.2278_10"   = "HETE*",
  "nHILIC_179.0561_7.6" = "Hexose (glucose)*",
  "nHILIC_239.0771_7.6" = "Hexose (glucose) adduct*",
  "nHILIC_269.0875_7.6" = "Hexose (glucose) adduct*",
  "nHILIC_85.0294_7.6"  = "Hexose fragment*",
  "pHILIC_182.081_7.7"  = "Tyrosine*",
  "nHILIC_128.0352_7.6" = "Pyroglutamic acid*",
  "pHILIC_104.0705_8.1" = "Aminobutyric acid*"
)
pretty_name = function(f) {
  if (f %in% names(known)) return(known[[f]])
  if (grepl("^prot_", f)) return(paste0(sub("^prot_", "", f), " (protein)"))
  p = strsplit(f, "_")[[1]]
  sprintf("m/z %s, RT %s (%s)", p[2], p[3], p[1])
}
lab = vapply(rownames(Z), pretty_name, "")

cname = c("1" = "C1: Insulin resistance / cardiometabolic", "2" = "C2: Glycemic (blood sugar)")
ccol  = c("1" = "#2a78d6", "2" = "#eb6834")        # categorical slots 1 and 2
ink = "#1f1f1e"; ink2 = "#5f5e57"; grid = "#d9d8d2"
trait_lab = c(SSPG = "Insulin resistance (SSPG)", A1C = "HbA1c", GLU = "Fasting glucose",
              INSF = "Fasting insulin", BMI = "BMI", TGL = "Triglycerides", HDL = "HDL cholesterol",
              LDL = "LDL cholesterol", HSCRP = "hs-CRP (inflammation)", ALT = "ALT (liver)",
              ALKP = "Alkaline phosphatase", WBC = "White blood cells")

draw_all = function() {
  # ---- Page 1: cluster map (PCA of trait-association profiles) ----------------
  pc = prcomp(Z, center = TRUE, scale. = FALSE)
  ve = round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  S = pc$x[, 1:2]
  par(mar = c(5, 5, 5, 2), fg = ink, col.axis = ink2, col.lab = ink, family = "sans")
  L = pc$rotation[, 1:2]; sc = 0.85 * max(abs(S)) / max(abs(L))
  show = c("SSPG", "A1C", "GLU", "TGL", "HDL", "BMI", "HSCRP")
  tips = rbind(S, L[show, ] * sc * 1.15)
  plot(S, type = "n", xlab = sprintf("Dimension 1 (%.0f%% of profile variation)", ve[1]),
       ylab = sprintf("Dimension 2 (%.0f%% of profile variation)", ve[2]), bty = "n", las = 1,
       xlim = range(tips[, 1]) * 1.08, ylim = range(tips[, 2]) * c(1.1, 1.25))
  abline(h = 0, v = 0, col = grid)
  for (k in c("1", "2")) {
    idx = which(cl == as.integer(k)); hpts = idx[chull(S[idx, ])]
    polygon(S[hpts, ], col = adjustcolor(ccol[k], 0.08), border = adjustcolor(ccol[k], 0.5))
  }
  shp = ifelse(grepl("^prot_", rownames(Z)), 24, 21)
  points(S, pch = shp, bg = adjustcolor(ccol[as.character(cl)], 0.85), col = "white", cex = 1.15, lwd = 1)
  # trait directions
  arrows(0, 0, L[show, 1] * sc, L[show, 2] * sc, length = 0.08, col = ink2, lwd = 1.5)
  tl = L[show, ] * sc * 1.12
  tl["A1C", 1] = tl["A1C", 1] - 0.09; tl["GLU", 1] = tl["GLU", 1] + 0.12
  text(tl[, 1], tl[, 2], trait_lab[show], col = ink2, cex = 0.75, font = 3)
  # cluster names at centroids
  u = par("usr")
  text(u[1] + 0.02 * diff(u[1:2]), u[4] - 0.03 * diff(u[3:4]), cname["1"], adj = c(0, 1), col = ccol["1"], font = 2, cex = 1.05)
  text(u[2] - 0.02 * diff(u[1:2]), u[4] - 0.03 * diff(u[3:4]), cname["2"], adj = c(1, 1), col = ccol["2"], font = 2, cex = 1.05)
  # label key named features
  key = intersect(c("pRPLC_180.0654_2", "nRPLC_204.0666_4.3", "nRPLC_149.0607_4.6", "nHILIC_88.0403_8.9",
                    "nRPLC_313.2385_10.3", "nRPLC_305.2486_10.7", "nHILIC_179.0561_7.6", "pHILIC_182.081_7.7",
                    "prot_APOD", "prot_APOM", "prot_APOC4", "prot_LCAT"), rownames(Z))
  pos = ifelse(S[key, 1] > 0, 4, 2)
  names(pos) = key
  pos["pRPLC_180.0654_2"] = 2; pos["nRPLC_149.0607_4.6"] = 1; pos["prot_APOM"] = 3; pos["prot_APOC4"] = 1
  text(S[key, 1], S[key, 2], lab[key], pos = pos, cex = 0.68, col = ink, offset = 0.45)
  title("Feature clusters: each point is a metabolite or protein, placed by its pattern of\nassociations with cardiometabolic traits",
        cex.main = 1.05, col.main = ink, font.main = 2)
  legend("bottomleft", c(cname, "Metabolite", "Protein"), pch = c(21, 21, 21, 24),
         pt.bg = c(ccol, "grey60", "grey60"), col = "white", pt.cex = 1.3, bty = "n", cex = 0.8,
         text.col = ink)
  mtext("Arrows: direction in which features are more strongly linked to that trait. * = tentative ID from mass only.",
        side = 1, line = 3.8, cex = 0.7, col = ink2)

  # ---- Page 2: cluster profiles ---------------------------------------------------
  cent = as.matrix(res$centers[, -1]); rownames(cent) = res$centers$cluster
  ord = colnames(cent)
  par(mar = c(5, 12, 5, 2))
  y = rev(seq_along(ord))
  plot(NA, xlim = c(-0.25, 0.4), ylim = c(-0.6, length(ord) + 0.5), yaxt = "n", bty = "n", las = 1,
       xlab = "Average association with trait (partial r, aligned to higher insulin resistance / glycemia)", ylab = "")
  abline(v = seq(-0.2, 0.4, 0.1), col = grid); abline(v = 0, col = ink2)
  axis(2, at = y, labels = trait_lab[ord], las = 1, tick = FALSE, col.axis = ink, cex.axis = 0.9)
  for (i in seq_along(ord)) segments(cent["1", ord[i]], y[i], cent["2", ord[i]], y[i], col = grid, lwd = 2)
  points(cent["1", ord], y, pch = 21, bg = ccol["1"], col = "white", cex = 1.8)
  points(cent["2", ord], y, pch = 21, bg = ccol["2"], col = "white", cex = 1.8)
  legend("bottom", horiz = TRUE, sprintf("%s (n = %d)", cname, as.vector(table(cl))), pch = 21, pt.bg = ccol,
         col = "white", pt.cex = 1.6, bty = "n", cex = 0.85, text.col = ink)
  title("What distinguishes the two clusters", cex.main = 1.15, col.main = ink)

  # ---- Page 3: top features per cluster, labeled heatmap ---------------------------
  top_n = 15
  pick = unlist(lapply(1:2, function(k) {
    f = rownames(Z)[cl == k]
    lead = if (k == 1) "SSPG" else "A1C"
    head(f[order(-Z[f, lead])], top_n)
  }))
  M = Z[pick, ord]; M[M > 0.7] = 0.7; M[M < -0.7] = -0.7
  dir = ifelse(raw_sign[pick] > 0, "higher", "lower")
  rlab = sprintf("%s  [%s]", lab[pick], dir)
  pal = colorRampPalette(c("#1c5cab", "#86b6ef", "#f5f5f2", "#f2a07f", "#b8441a"))(64)
  par(mar = c(9, 20, 6, 4))
  nr = nrow(M)
  image(1:ncol(M), 1:nr, t(M[nr:1, ]), col = pal, zlim = c(-0.7, 0.7), axes = FALSE, xlab = "", ylab = "")
  axis(1, 1:ncol(M), trait_lab[ord], las = 2, tick = FALSE, cex.axis = 0.75, col.axis = ink)
  axis(2, 1:nr, rev(rlab), las = 1, tick = FALSE, cex.axis = 0.62, col.axis = ink)
  abline(h = top_n + 0.5, lwd = 3, col = "white")
  ycl = c(nr - top_n / 2 + 0.5, top_n / 2 + 0.5)
  mtext(c("C1", "C2"), side = 4, at = ycl, line = 0.5, las = 1, font = 2, col = ccol, cex = 1)
  rect(0.5, top_n + 0.5, ncol(M) + 0.5, nr + 0.5, border = ccol["1"], lwd = 2)
  rect(0.5, 0.5, ncol(M) + 0.5, top_n + 0.5, border = ccol["2"], lwd = 2)
  title(paste0("Top ", top_n, " features per cluster\n[higher/lower] = level in people with more insulin resistance (C1) or higher HbA1c (C2)"),
        cex.main = 0.95, col.main = ink)
  mtext("Color: partial correlation, aligned so red = linked to the harmful direction; blue = opposite. * = tentative ID from mass.",
        side = 1, line = 7.5, cex = 0.62, col = ink2)
}

pdf("results/clusters_labeled.pdf", width = 11, height = 8.5)
draw_all()
dev.off()
png("results/clusters_labeled_p%d.png", width = 1650, height = 1275, res = 150)
draw_all()
dev.off()

write.csv(data.frame(feature = rownames(Z), label = lab, cluster = cname[as.character(cl)],
                     direction = ifelse(raw_sign > 0, "higher", "lower"), round(Z, 3), check.names = FALSE),
          "results/index_features_labeled.csv", row.names = FALSE)
cat("Saved results/clusters_labeled.pdf, PNGs, and index_features_labeled.csv\n")
