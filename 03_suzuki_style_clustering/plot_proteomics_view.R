# =============================================================================
# Multi-omic view of the Suzuki-style clusters: where the PROTEINS sit, whether
# proteins alone give the same split, and how proteins and metabolites connect
# within each cluster.
# Run after suzuki_style_clustering.R and plot_clusters_labeled.R
# Output: results/multiomic_view.pdf, results/multiomic_view_p*.png,
#         results/proteins_by_cluster.csv, results/crossomic_links.csv
# =============================================================================
set.seed(2024)
res = readRDS("results/suzuki_style_results.rds")
Z = res$Z; cl = res$cluster; meta = res$meta
lab_tab = read.csv("results/index_features_labeled.csv", check.names = FALSE)
lab = setNames(lab_tab$label, lab_tab$feature)
dirn = setNames(lab_tab$direction, lab_tab$feature)
is_prot = grepl("^prot_", rownames(Z))

ccol = c("1" = "#2a78d6", "2" = "#eb6834")
cname = c("1" = "C1: Insulin resistance / cardiometabolic", "2" = "C2: Glycemic (blood sugar)")
ink = "#1f1f1e"; ink2 = "#5f5e57"; grid = "#d9d8d2"

ari = function(a, b) {
  tab = table(a, b); n = sum(tab); c2 = function(x) x * (x - 1) / 2
  s = sum(c2(tab)); sa = sum(c2(rowSums(tab))); sb = sum(c2(colSums(tab)))
  e = sa * sb / c2(n); (s - e) / ((sa + sb) / 2 - e)
}

# ---- 1. Proteins by cluster ------------------------------------------------------
cat("==== Composition ====\n")
print(table(cluster = cname[as.character(cl)], type = ifelse(is_prot, "protein", "metabolite")))
prot_tab = data.frame(protein = sub("^prot_", "", rownames(Z)[is_prot]), cluster = cname[as.character(cl[is_prot])],
                      direction = dirn[rownames(Z)[is_prot]],
                      r_SSPG = round(Z[is_prot, "SSPG"], 2), r_A1C = round(Z[is_prot, "A1C"], 2),
                      r_TGL = round(Z[is_prot, "TGL"], 2), r_HDL = round(Z[is_prot, "HDL"], 2))
prot_tab = prot_tab[order(prot_tab$cluster, -pmax(prot_tab$r_SSPG, prot_tab$r_A1C)), ]
write.csv(prot_tab, "results/proteins_by_cluster.csv", row.names = FALSE)

# ---- 2. Do proteins and metabolites tell the same story? -------------------------
# Cluster each omic on its own (K = 2) and compare with the joint clustering
km2 = function(x) kmeans(x, 2, nstart = 100)$cluster
a_p = ari(km2(Z[is_prot, ]), cl[is_prot]); a_m = ari(km2(Z[!is_prot, ]), cl[!is_prot])
cent_p = aggregate(Z[is_prot, ], list(cl[is_prot]), mean)[, -1]
cent_m = aggregate(Z[!is_prot, ], list(cl[!is_prot]), mean)[, -1]
r_cent = cor(as.vector(t(cent_p)), as.vector(t(cent_m)))
cat("\n==== Agreement between omics ====\n")
cat("Proteins clustered alone vs joint clustering: ARI =", round(a_p, 2), "\n")
cat("Metabolites clustered alone vs joint clustering: ARI =", round(a_m, 2), "\n")
cat("Correlation of cluster trait-profiles, proteins vs metabolites:", round(r_cent, 2), "\n")

# ---- 3. Cross-omic links within each cluster (person level) ----------------------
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

top_feats = function(k, prot, n) {
  f = rownames(Z)[cl == k & is_prot == prot]
  lead = if (k == 1) "SSPG" else "A1C"
  # prefer named metabolites, then strongest
  sc = Z[f, lead] + ifelse(!prot & !grepl("^m/z", lab[f]), 1, 0)
  head(f[order(-sc)], n)
}
links = list(); C = list()
for (k in 1:2) {
  fp = top_feats(k, TRUE, 12); fm = top_feats(k, FALSE, 12)
  C[[k]] = cor(P[, fp], P[, fm], method = "spearman")
  m = which(abs(C[[k]]) > 0, arr.ind = TRUE)
  links[[k]] = data.frame(row.names = NULL, cluster = cname[as.character(k)], protein = sub("^prot_", "", fp[m[, 1]]),
                          metabolite = lab[fm[m[, 2]]], spearman = round(C[[k]][m], 2))
}
links = do.call(rbind, links); links = links[order(-abs(links$spearman)), ]
write.csv(links, "results/crossomic_links.csv", row.names = FALSE)
cat("\n==== Strongest protein-metabolite links within clusters (person level, n =", nrow(P), ") ====\n")
print(head(links, 12), row.names = FALSE)

# ---- Figures ------------------------------------------------------------------------
draw = function() {
  # Page 1: the two axes, proteins highlighted
  par(mar = c(5, 5, 5, 2), fg = ink, col.axis = ink2, col.lab = ink)
  x = Z[, "SSPG"]; y = Z[, "A1C"]
  plot(x, y, type = "n", bty = "n", las = 1, xlim = c(-0.3, 0.7), ylim = c(-0.3, 0.7),
       xlab = "Link with insulin resistance (SSPG), aligned partial r",
       ylab = "Link with HbA1c, aligned partial r")
  abline(h = 0, v = 0, col = grid); abline(0, 1, lty = 3, col = grid)
  points(x[!is_prot], y[!is_prot], pch = 21, bg = adjustcolor(ccol[as.character(cl[!is_prot])], 0.25),
         col = adjustcolor("white", 0.5), cex = 0.9)
  points(x[is_prot], y[is_prot], pch = 24, bg = ccol[as.character(cl[is_prot])], col = "white", cex = 1.4)
  # label the most informative proteins
  pr = rownames(Z)[is_prot]
  show = unique(c(head(pr[order(-x[pr])], 9), head(pr[order(-y[pr])], 9)))
  pos = setNames(ifelse(x[show] > y[show], 4, 2), show)
  pos[intersect(c("prot_APOM", "prot_AFG3L2"), show)] = 3
  pos[intersect(c("prot_IGHG2"), show)] = 1
  text(x[show], y[show], sub("^prot_", "", show), pos = pos, cex = 0.68,
       col = ink, offset = 0.35)
  legend("topleft", c(paste(cname, "protein"), "metabolite (faded, same colors)"),
         pch = c(24, 24, 21), pt.bg = c(ccol, "grey75"), col = "white", pt.cex = 1.3, bty = "n",
         cex = 0.8, text.col = ink)
  title("Proteins and metabolites on the two axes: insulin resistance vs blood sugar", cex.main = 1.05)
  mtext(sprintf("Proteins clustered alone reproduce the joint split (ARI = %.2f); metabolites alone ARI = %.2f.",
                a_p, a_m), side = 1, line = 3.8, cex = 0.72, col = ink2)

  # Pages 2-3: cross-omic correlation heatmaps
  pal = colorRampPalette(c("#1c5cab", "#86b6ef", "#f5f5f2", "#f2a07f", "#b8441a"))(64)
  for (k in 1:2) {
    M = C[[k]]; M[M > 0.7] = 0.7; M[M < -0.7] = -0.7
    par(mar = c(13, 9, 6, 3))
    image(1:ncol(M), 1:nrow(M), t(M[nrow(M):1, ]), col = pal, zlim = c(-0.7, 0.7), axes = FALSE, xlab = "", ylab = "")
    axis(1, 1:ncol(M), lab[colnames(M)], las = 2, tick = FALSE, cex.axis = 0.7, col.axis = ink)
    axis(2, 1:nrow(M), rev(sub("^prot_", "", rownames(M))), las = 1, tick = FALSE, cex.axis = 0.75, col.axis = ink)
    vals = round(C[[k]][nrow(M):1, ], 2)
    for (i in 1:ncol(M)) for (j in 1:nrow(M)) if (abs(vals[j, i]) >= 0.4)
      text(i, j, sprintf("%.2f", vals[j, i]), cex = 0.5, col = ifelse(abs(vals[j, i]) > 0.55, "white", ink))
    box(col = ccol[as.character(k)], lwd = 2)
    title(sprintf("%s: how its proteins (rows) and metabolites (columns) move together", cname[as.character(k)]),
          cex.main = 1, col.main = ink)
    mtext("Spearman correlation across people (median of healthy visits); values shown when |r| >= 0.40. * = tentative ID from mass.",
          side = 1, line = 11.5, cex = 0.62, col = ink2)
  }
}
pdf("results/multiomic_view.pdf", width = 11, height = 8.5); draw(); dev.off()
png("results/multiomic_view_p%d.png", width = 1650, height = 1275, res = 150); draw(); dev.off()
cat("\nSaved results/multiomic_view.pdf\n")
