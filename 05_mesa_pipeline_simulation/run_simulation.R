# =============================================================================
# Test the MESA pipeline on SIMULATED, MESA-shaped data (no real data used)
#
# Two worlds are simulated so we can see whether the pipeline tells them apart:
#   "subtypes": newly diagnosed diabetics belong to 3 hidden subtypes
#               (cardiometabolic, renal, mild) with different molecules and outcomes
#   "gradient": no subtypes; people differ smoothly on the same biology
#               (what Dr. Wood's colleague suspects for prediabetes)
# Shape mimics MESA: ~6,000 adults; exam-1 and exam-5 blood; Olink proteins as
# standardized NPX; metabolites on very different scales, run in 3 random rounds
# (Pilot, MESA2, X01) with some metabolites missing by design; an aspirin-like
# drug metabolite; incident diabetes timing; 10 years of outcomes after exam 5.
# Run: Rscript run_simulation.R
# =============================================================================
source("mesa_pipeline.R")
out = "results"; dir.create(out, showWarnings = FALSE)

simulate_mesa = function(world = c("subtypes", "gradient"), N = 6000, P = 400, M = 600, seed = 2026) {
  world = match.arg(world); set.seed(seed)
  age = runif(N, 45, 84); male = rbinom(N, 1, 0.47); bmi = rnorm(N, 28, 5)
  # background biology: 8 shared factors (one is a big lipid block)
  Fb = matrix(rnorm(N * 8), N, 8)
  risk = rnorm(N)                                   # general diabetes risk biology
  # diabetes timing: prevalent at exam 1, else incident at exam 2..5, else none by exam 5
  lp = -2.6 + 0.9 * risk + 0.03 * (bmi - 28) + 0.02 * (age - 60)
  prevalent = rbinom(N, 1, plogis(lp - 0.3)) == 1
  inc_any = !prevalent & rbinom(N, 1, plogis(lp + 0.9)) == 1
  inc_exam = ifelse(inc_any, sample(2:5, N, replace = TRUE, prob = c(0.15, 0.15, 0.30, 0.40)), NA)
  # hidden subtype biology (only matters for people who develop diabetes)
  if (world == "subtypes") {
    st = ifelse(inc_any | prevalent, sample(c("A_cardiometabolic", "B_renal", "C_mild"), N, TRUE, c(0.35, 0.25, 0.40)), NA)
    uA = ifelse(!is.na(st) & st == "A_cardiometabolic", 1, 0) * 2.5 + rnorm(N, 0, 0.35)
    uB = ifelse(!is.na(st) & st == "B_renal", 1, 0) * 2.5 + rnorm(N, 0, 0.35)
  } else {
    st = rep(NA, N); uA = rnorm(N, 0, 1.2); uB = rnorm(N, 0, 1.2)
  }
  dz = (inc_any | prevalent) * 1
  # loadings
  Lb = matrix(rnorm((P + M) * 8, 0, 0.30), P + M, 8)
  lip = P + 1:200; Lb[lip, 8] = rnorm(200, 1.3, 0.15)        # lipid block: 200 metabolites move together
  w_risk = numeric(P + M); w_risk[sample(P + M, 70)] = runif(70, 0.3, 0.6) * sample(c(-1, 1), 70, TRUE)
  sigA = sample(setdiff(seq_len(P + M), lip), 45); sigB = sample(setdiff(seq_len(P + M), c(lip, sigA)), 35)
  wA = numeric(P + M); wA[sigA] = runif(45, 0.6, 1.0); wB = numeric(P + M); wB[sigB] = runif(35, 0.6, 1.0)
  gen = function(scale_dz) {
    E = Fb %*% t(Lb) + outer(risk, w_risk) + outer(scale_dz * dz * uA, wA) + outer(scale_dz * dz * uB, wB) +
      matrix(rnorm(N * (P + M), 0, 0.8), N, P + M)
    E
  }
  X1 = gen(0.6)                                         # exam 1: subtype biology partly present before diagnosis
  X5 = 0.6 * X1 + 0.8 * gen(1.0)                        # exam 5: same people, correlated, stronger signal
  # proteins: Olink NPX, already standardized
  P1 = scale(X1[, 1:P]); P5 = scale(X5[, 1:P])
  colnames(P1) = colnames(P5) = sprintf("prot_%03d", 1:P)
  # metabolites: very different scales (some "insanely large")
  mu = runif(M, 8, 28); sdv = exp(rnorm(M, 0, 0.9))
  toM = function(X) sweep(sweep(X[, P + 1:M], 2, sdv, "*"), 2, mu, "+")
  M1 = toM(X1); M5 = toM(X5); colnames(M1) = colnames(M5) = sprintf("met_%03d", 1:M)
  # metabolite rounds and missing-by-design
  rounds = c("Pilot", "MESA2", "X01")
  tr1 = sample(rounds, N, TRUE, c(0.1, 0.45, 0.45)); tr5 = sample(rounds, N, TRUE, c(0.1, 0.45, 0.45))
  dropped = lapply(rounds, function(r) sample(M, round(0.12 * M))); names(dropped) = rounds
  for (r in rounds) { M1[tr1 == r, dropped[[r]]] = NA; M5[tr5 == r, dropped[[r]]] = NA }
  asp = sample(setdiff(1:M, unlist(dropped)), 1); users = rbinom(N, 1, 0.25) == 0
  M1[users, asp] = NA; M5[users, asp] = NA
  lod = sample(1:M, 30); for (j in lod) { M1[M1[, j] < quantile(M1[, j], 0.05, na.rm = TRUE), j] = NA }
  # outcomes over 10 years after exam 5, for people with diabetes
  t_cvd_rate = 0.012 * exp(0.03 * (age - 60) + 0.3 * male + dz * (0.5 * uA + 0.1 * uB))
  t_ckd_rate = 0.010 * exp(0.02 * (age - 60) + dz * (0.5 * uB + 0.1 * uA))
  t_dth_rate = 0.008 * exp(0.06 * (age - 60) + dz * (0.2 * uA + 0.2 * uB))
  ev = function(rate) { t = rexp(N, rate); list(time = pmin(t, 10), event = as.integer(t <= 10)) }
  outc = list(CVD = ev(t_cvd_rate), CKD = ev(t_ckd_rate), Death = ev(t_dth_rate))
  # glucose at exams 5, 6, 7 (years since exam 5: 0, 6, 8)
  slope = 0.8 + dz * (0.4 * uA + 0.8 * uB)
  long = do.call(rbind, lapply(c(0, 6, 8), function(t)
    data.frame(id = sprintf("p%04d", 1:N), years = t, glucose = 130 + rnorm(N, 0, 15) + slope * t + rnorm(N, 0, 8))))
  ids = sprintf("p%04d", 1:N)
  rownames(P1) = rownames(P5) = rownames(M1) = rownames(M5) = ids
  list(ids = ids, age = age, male = male, bmi = bmi, prevalent = prevalent, inc_exam = inc_exam, subtype = st,
       uA = uA, uB = uB, P1 = P1, P5 = P5, M1 = M1, M5 = M5, tr1 = tr1, tr5 = tr5, dropped = dropped,
       outcomes = outc, long = long)
}

run_world = function(world) {
  cat("\n================ WORLD:", world, "================\n")
  d = simulate_mesa(world)
  # ---- Step 1: missingness (exam 1 metabolites) --------------------------------------
  mr = missingness_report(d$M1, d$tr1)
  cat("Step 1  metabolites missing-by-design in at least one round:", sum(mr$by_design), "of", ncol(d$M1),
      "| max sample missingness:", round(100 * max(mr$sample_missing)), "%\n")
  # ---- Step 2: prep exam-1 layers (feature selection) ---------------------------------
  base = !d$prevalent                                       # free of diabetes at exam 1
  Zm1 = prep_layer(d$M1[base, ]); Zp1 = prep_layer(d$P1[base, ])
  cat("Step 2  metabolites kept after missing filter:", ncol(Zm1), "| proteins:", ncol(Zp1), "\n")
  # ---- Step 3: select molecules that predict incident diabetes by exam 5 --------------
  inc = as.integer(!is.na(d$inc_exam[base]))
  cov1 = data.frame(age = d$age[base], male = d$male[base])
  sel = select_features(cbind(Zm1, Zp1), inc, cov1)
  cat("Step 3  incident diabetes by exam 5:", sum(inc), "of", length(inc), "| molecules selected (FDR < 0.05):",
      length(sel$selected), "\n")
  # ---- analysis set: newly diagnosed at exam 4 or 5 (<= ~5 years by exam 5) -----------
  aset = which(!is.na(d$inc_exam) & d$inc_exam >= 4)
  cat("        analysis set (diagnosed at exam 4 or 5):", length(aset), "people\n")
  sm = intersect(sel$selected, colnames(d$M5)); sp = intersect(sel$selected, colnames(d$P5))
  Zm5 = prep_layer(d$M5[aset, sm, drop = FALSE]); Zp5 = prep_layer(d$P5[aset, sp, drop = FALSE])
  Z5 = if (ncol(Zp5) > 0 && ncol(Zm5) > 0) balance_layers(Zm5, Zp5) else scale(cbind(Zm5, Zp5))
  # ---- Step 4: reduce ---------------------------------------------------------------------
  r_el = reduce_pca(Z5, "elbow"); r_75 = reduce_pca(Z5, "75%")
  cat("Step 4  PCA components kept: elbow =", r_el$k, "| 75% variance =", r_75$k, "\n")
  # ---- Step 5A: cluster people ---------------------------------------------------------------
  cp = cluster_people(r_el$scores)
  names(cp$cluster) = d$ids[aset]
  cat("Step 5A best k =", cp$k, "| silhouette by k:", paste(names(cp$sil), round(cp$sil, 2), sep = ":", collapse = "  "), "\n")
  if (world == "subtypes") cat("        agreement with the TRUE hidden subtypes (ARI):", round(ari(cp$cluster, d$subtype[aset]), 2), "\n")
  outc = lapply(d$outcomes, function(o) list(time = o$time[aset], event = o$event[aset]))
  cv = data.frame(age = d$age[aset], male = d$male[aset])
  tc = test_clusters(cp$cluster, outc, cv); print(tc, row.names = FALSE)
  long = d$long[d$long$id %in% d$ids[aset], ]
  gt = glucose_trajectory(long, cp$cluster)
  cat("        mixed model: do glucose slopes differ by cluster? p =", signif(gt$p_slopes_differ, 2), "\n")
  # ---- Step 5B: supervised ------------------------------------------------------------------
  sup = t(sapply(names(outc), function(o) cv_auc(r_el$scores, outc[[o]]$event, cv)))
  cat("Step 5B cross-validated AUC (0.5 = coin flip):\n"); print(round(sup, 2))
  list(world = world, d = d, aset = aset, r = r_el, cp = cp, tc = tc, gt = gt, sup = sup, mr = mr, sel = sel)
}

sink(file.path(out, "summary.txt"), split = TRUE)
W1 = run_world("subtypes")
W2 = run_world("gradient")
sink()

# ---- summary table ------------------------------------------------------------------------
row = function(W) data.frame(world = W$world, analysis_set = length(W$aset), selected = length(W$sel$selected),
  pcs = W$r$k, best_k = W$cp$k, silhouette = round(max(W$cp$sil), 2),
  ARI_truth = if (W$world == "subtypes") round(ari(W$cp$cluster, W$d$subtype[W$aset]), 2) else NA,
  p_CVD = W$tc$p_clusters[1], p_CKD = W$tc$p_clusters[2], p_glucose_slopes = signif(W$gt$p_slopes_differ, 2),
  AUC_CVD = round(W$sup["CVD", 2], 2), AUC_CVD_base = round(W$sup["CVD", 1], 2),
  AUC_CKD = round(W$sup["CKD", 2], 2), AUC_CKD_base = round(W$sup["CKD", 1], 2))
tab = rbind(row(W1), row(W2)); write.csv(tab, file.path(out, "simulation_summary.csv"), row.names = FALSE)

# ---- figures --------------------------------------------------------------------------------
pdf(file.path(out, "simulation_figures.pdf"), width = 11, height = 7.5)
par(mfrow = c(2, 3), mar = c(4.5, 4.5, 3, 1))
bt = W1$mr$by_tranche[order(-rowSums(W1$mr$by_tranche)), ][1:120, ]
image(1:3, 1:120, t(bt), col = colorRampPalette(c("white", "#0e7c7b"))(20), axes = FALSE, xlab = "", ylab = "Metabolites (most missing first)",
      main = "Step 1: missing by design, per round")
axis(1, 1:3, colnames(bt), tick = FALSE)
cols = c("#2a78d6", "#eb6834", "#1e8e3e", "#8e44ad", "#f2b134", "#6b7a80")
for (W in list(W1, W2)) plot(as.integer(names(W$cp$sil)), W$cp$sil, type = "b", pch = 19, ylim = c(0, 0.5), xlab = "number of groups (k)",
  ylab = "silhouette", main = paste0("Step 5A silhouette: ", W$world, " world"))
for (W in list(W1, W2)) plot(W$r$scores[, 1], W$r$scores[, 2], pch = 19, cex = 0.6, col = cols[W$cp$cluster],
  xlab = "PC1", ylab = "PC2", main = paste0("Clusters found: ", W$world, " world"))
o = W1$d$outcomes$CVD; cl = factor(W1$cp$cluster)
km = survfit(Surv(o$time[W1$aset], o$event[W1$aset]) ~ cl)
plot(km, fun = "event", col = cols[seq_along(levels(cl))], lwd = 2, xlab = "years after exam 5", ylab = "share with heart disease",
     main = "Heart disease by cluster (subtypes world)")
legend("topleft", paste("cluster", levels(cl)), col = cols[seq_along(levels(cl))], lwd = 2, bty = "n")
dev.off()
cat("\nSaved results/summary.txt, simulation_summary.csv, simulation_figures.pdf\n")
