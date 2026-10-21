# =============================================================================
# STAT 555 | Dr. Wood T2D project | MESA analysis pipeline (functions)
#
# Written to run on the real MESA data once the DUA is signed. Every step follows
# what Dr. Wood recommended in our meeting:
#   - study people newly diagnosed with diabetes (by exam 5, <= ~5 years)
#   - check missingness patterns (metabolites were run in 3 random rounds)
#   - median-impute; standardize each molecule; give each omic layer equal weight
#   - select molecules that predict incident diabetes (Suzuki-style selection)
#   - reduce with PCA (elbow or 75% variance) or metaboprep-style sentinels
#   - Approach A: cluster people, then test clusters against outcomes
#   - Approach B: supervised, predict outcomes from the molecules
#   - mixed-effects model for glucose trajectories across exams
# Base R + cluster, survival, nlme (all ship with R).
# =============================================================================
suppressPackageStartupMessages({ library(cluster); library(survival); library(nlme) })

# ---- helpers -----------------------------------------------------------------------
ari = function(a, b) {
  tab = table(a, b); n = sum(tab); c2 = function(x) x * (x - 1) / 2
  s = sum(c2(tab)); sa = sum(c2(rowSums(tab))); sb = sum(c2(colSums(tab)))
  e = sa * sb / c2(n); (s - e) / ((sa + sb) / 2 - e)
}
auc = function(y, s) { r = rank(s); n1 = sum(y == 1); n0 = sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
elbow = function(v) { n = length(v); x = seq_len(n)
  d = abs((v[n] - v[1]) * x - (n - 1) * v + n * v[1] - v[n]) / sqrt((v[n] - v[1])^2 + (n - 1)^2); which.max(d) }

# ---- Step 1: missingness report -------------------------------------------------------
# M: samples x metabolites (NA = not measured / not detected); tranche: round per sample
missingness_report = function(M, tranche) {
  by_tr = sapply(split(seq_len(nrow(M)), tranche), function(i) colMeans(is.na(M[i, , drop = FALSE])))
  overall = colMeans(is.na(M))
  # a feature is "missing by design" in a round if (nearly) all samples in that round lack it
  by_design = rowSums(by_tr > 0.95) > 0
  list(overall = overall, by_tranche = by_tr, by_design = by_design,
       sample_missing = rowMeans(is.na(M)))
}

# ---- Step 2: impute + standardize ---------------------------------------------------------
prep_layer = function(X, max_missing = 0.40) {
  keep = colMeans(is.na(X)) <= max_missing
  X = X[, keep, drop = FALSE]
  for (j in seq_len(ncol(X))) { na = is.na(X[, j]); if (any(na)) X[na, j] = median(X[!na, j]) }
  X = scale(X)
  X[, apply(X, 2, function(v) all(is.finite(v))), drop = FALSE]
}
balance_layers = function(...) { L = list(...); do.call(cbind, lapply(L, function(Z) Z / sqrt(ncol(Z)))) }

# ---- Step 3: feature selection (predicts incident diabetes) ------------------------------
select_features = function(Z, incident, covars, fdr = 0.05) {
  p = apply(Z, 2, function(x) {
    d = data.frame(y = incident, x = x, covars)
    summary(glm(y ~ ., data = d, family = binomial))$coefficients["x", 4]
  })
  q = p.adjust(p, "BH")
  list(selected = colnames(Z)[q < fdr], p = p, q = q)
}

# ---- Step 4: reduction ------------------------------------------------------------------------
reduce_pca = function(Z, rule = c("elbow", "75%"), max_k = 50) {
  rule = match.arg(rule)
  pc = prcomp(Z, center = TRUE, scale. = FALSE)
  v = pc$sdev^2 / sum(pc$sdev^2)
  k = if (rule == "elbow") elbow(v[1:min(max_k, length(v))]) else which(cumsum(v) >= 0.75)[1]
  list(scores = pc$x[, 1:k, drop = FALSE], k = k, ve = v, pca = pc)
}

# ---- Step 5A: cluster people and test against outcomes ------------------------------------
cluster_people = function(S, ks = 2:6) {
  D = dist(S)
  fits = lapply(ks, function(k) kmeans(S, k, nstart = 50, iter.max = 50))
  sil = sapply(fits, function(f) mean(silhouette(f$cluster, D)[, 3]))
  best = which.max(sil)
  list(cluster = fits[[best]]$cluster, k = ks[best], sil = setNames(sil, ks))
}
test_clusters = function(cl, outcomes, covars) {
  cl = factor(cl); cl = relevel(cl, ref = names(which.max(table(cl))))
  rows = lapply(names(outcomes), function(o) {
    d = data.frame(time = outcomes[[o]]$time, event = outcomes[[o]]$event, cl = cl, covars)
    fit = coxph(Surv(time, event) ~ ., data = d)
    fit0 = coxph(Surv(time, event) ~ . - cl, data = d)
    lr = anova(fit0, fit)
    hr = exp(coef(fit)[grep("^cl", names(coef(fit)))])
    data.frame(outcome = o, events = sum(d$event), p_clusters = signif(lr[2, 4], 2),
               HR_range = paste(round(range(hr), 2), collapse = " to "))
  })
  do.call(rbind, rows)
}
glucose_trajectory = function(long, cl) {
  long$cl = factor(cl[match(long$id, names(cl))])
  m1 = lme(glucose ~ years * cl, random = ~ years | id, data = long, method = "ML",
           control = lmeControl(opt = "optim"))
  m0 = lme(glucose ~ years + cl, random = ~ years | id, data = long, method = "ML",
           control = lmeControl(opt = "optim"))
  a = anova(m0, m1)
  list(p_slopes_differ = a$`p-value`[2], fit = m1)
}

# ---- Step 5B: supervised (predict outcomes from molecules) -----------------------------------
cv_auc = function(S, y, covars, folds = 5, seed = 1) {
  set.seed(seed); f = sample(rep(1:folds, length.out = length(y)))
  pr_full = pr_base = numeric(length(y))
  for (k in 1:folds) {
    tr = f != k; te = f == k
    dtr = data.frame(y = y[tr], covars[tr, , drop = FALSE], S[tr, , drop = FALSE])
    dte = data.frame(covars[te, , drop = FALSE], S[te, , drop = FALSE])
    pr_full[te] = predict(glm(y ~ ., data = dtr, family = binomial), dte, type = "response")
    pr_base[te] = predict(glm(y ~ ., data = dtr[, c("y", names(covars))], family = binomial), dte, type = "response")
  }
  c(AUC_age_sex_only = auc(y, pr_base), AUC_with_molecules = auc(y, pr_full))
}
