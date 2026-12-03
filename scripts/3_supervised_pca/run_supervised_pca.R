## =====================================================================
## Step 3: Supervised PCA (GSPCR) per clinical outcome, for each exam and omic data set
## Run from the project folder: Rscript scripts/3_supervised_pca/run_supervised_pca.R
## Needs data/filtered/{proteins,metabolites}_E{1,5,6}.csv and output/patient_outcomes/*_T2D_Only.csv (Step 2).
## Writes output/supervised_pca/exam_<E>_<omic>/ (summary, molecule weights, stability, figures).
## Most of the run time is the 100 stability refits per outcome (B_stab below).
## Fixed version that still uses gspcr for every modelling decision
##
## gspcr still chooses everything: screening (LLS), the threshold, the number
## of PCs (1-SE rule), the PCA and the outcome model. What changes:
##
##   1. Nested CV. cv_gspcr() screens its whole input before splitting it into
##      folds, so its own CV scores are optimistic. We therefore never use those
##      scores as the result. Instead, an OUTER loop holds out patients, runs
##      cv_gspcr() + est_gspcr() on the remaining patients only, and predicts the
##      held-out patients. They took no part in screening, tuning or fitting, so
##      the outer performance (R2, AUC, log loss) is honest.
##   2. One score per patient per outcome that uses ALL chosen PCs:
##        score_i = g0 + sum_q g_q PC_iq = intercept + sum_k w_k x_ik
##      so every molecule gets one weight w_k. No PC1-only plots, no sign flip.
##   3. Stability by resampling patients: gspcr is rerun on B random subsamples
##      (80%); each molecule gets a selection frequency.
##
## Note: est_gspcr(object = cv_out) always uses the STANDARD solution and ignores
## other arguments, so the 1-SE choices are passed to est_gspcr() explicitly.
## =====================================================================

library(gspcr)     # install.packages("gspcr")
library(ggplot2)   # install.packages("ggplot2")
library(parallel)  # comes with R; used to run the stability subsamples in parallel

## ---------- 0. SETTINGS: edit this block ------------------------------

seed = 4

# Which exams and omics to run. Every combination is run in turn, and each one is
# saved in its own folder: <results_dir>/exam_<E>_<omic>. Combinations whose files
# do not exist are skipped with a message.
exams = c(1, 5, 6)                             # the report uses all three
omics = c(Proteomics = "proteins",             # label = file prefix
          Metabolomics = "metabolites")

# Paths are relative to the project folder (run from there, or open MESA_T2D_Project.Rproj)
data_dir    = file.path("data", "filtered")                  # written by scripts/2_t2d_cohort/build_t2d_cohort.R
outcome_dir = file.path("output", "patient_outcomes")        # written by scripts/2_t2d_cohort/build_t2d_cohort.R
results_dir = file.path("output", "supervised_pca")

# File name patterns (%s = omic prefix, %d = exam number)
omic_pattern     = "%s_E%d.csv"                              # e.g. proteins_E1.csv
clinical_pattern = "Exam_%d_Patient_Outcomes_T2D_Only.csv"   # exam traits (BMI, glucose, insulin, ...)
clinical_file_2  = file.path(outcome_dir, "Thru_Year_2022_Patient_Outcomes_T2D_Only.csv")  # events, same for all exams
id_col           = "SHARE ID NUMBER"         # sample ID column in both clinical files

# Outcome columns and their type ("gaussian" = continuous, "binomial" = 0/1)
outcomes = c(`BMI (KG/M^2)` = "gaussian",
             `FASTING GLUCOSE, CALIBRATED (MG/DL)` = "gaussian",
             `FASTING INSULIN (MU/L, EXAM 5 SCALE)` = "gaussian",
             `KIDNEY DISEASE` = "binomial",
             `MYOCARDIAL INFARCTION` = "binomial",
             `CORONARY HEART DISEASE (HARD)` = "binomial",
             `CONGESTIVE HEART FAILURE` = "binomial",
             `STROKE` = "binomial",
             `DEATH` = "binomial")

# Readable labels for plots (same names as above)
outcome_labels = c(`BMI (KG/M^2)` = "BMI (KG/M^2)",
                   `FASTING GLUCOSE, CALIBRATED (MG/DL)` = "Fasting Glucose (MG/DL)",
                   `FASTING INSULIN (MU/L, EXAM 5 SCALE)` = "Fasting Insulin (MU/L, log scale)",
                   `KIDNEY DISEASE` = "Kidney Disease (1 = yes)",
                   `MYOCARDIAL INFARCTION` = "Myocardial Infarction (1 = yes)",
                   `CORONARY HEART DISEASE (HARD)` = "Coronary Heart Disease (1 = yes)",
                   `CONGESTIVE HEART FAILURE` = "Congestive Heart Failure (1 = yes)",
                   `STROKE` = "Stroke (1 = yes)",
                   `DEATH` = "Death (1 = yes)")

# Skewed continuous outcomes analyzed on the log scale (must be > 0)
log_outcomes = c("FASTING INSULIN (MU/L, EXAM 5 SCALE)")

# gspcr settings (same as before)
K          = 5        # gspcr's internal CV folds (tuning)
nthrs      = 10       # number of screening thresholds
npcs_range = 1:3      # numbers of PCs to try

# Missing data (no imputation): molecules missing in more than this share of
# patients are dropped; then only patients missing a kept molecule are dropped
max_missing = 0.20

# Settings for the fixes
K_outer        = 5    # outer CV folds (honest performance)
R_outer        = 2    # repeats of the outer CV with new fold assignments
B_stab         = 100  # subsamples for stability (50 halves the run time)
subsample_frac = 0.8  # share of patients in each subsample
stable_cut     = 0.7  # selection frequency needed to call a molecule stable
top_n          = 15   # molecules shown per outcome in the weight plot
# Cores for the stability step (Windows: set to 1). mclapply hands each core its own random-number stream, so the
# stability frequencies (and only those) can change slightly with the number of cores. Set MESA_CORES to the same
# number on every machine to get identical stability results; the held-out R2/AUC and final models do not depend on it.
n_cores        = as.integer(Sys.getenv("MESA_CORES", if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)))

RNGkind("L'Ecuyer-CMRG")   # reproducible random numbers, also across parallel workers


## ---------- 2. Helper functions ----------------------------------------

safe_name = function(x) gsub("[^A-Za-z0-9]+", "_", x)
clip_p    = function(p) pmin(pmax(p, 1e-6), 1 - 1e-6)

# Fold labels; for binary outcomes, stratified so every fold gets events
make_folds = function(y, K, fam) {
  f = integer(length(y))
  if (fam == "binomial") {
    for (cl in c(0, 1)) {
      idx = which(y == cl)
      f[idx] = sample(rep(1:K, length.out = length(idx)))
    }
  } else {
    f = sample(rep(1:K, length.out = length(y)))
  }
  f
}

# Random subsample of patients; stratified for binary outcomes
draw_subsample = function(y, frac, fam) {
  if (fam == "binomial") {
    sort(c(sample(which(y == 0), round(frac * sum(y == 0))),
           sample(which(y == 1), max(2, round(frac * sum(y == 1))))))
  } else {
    sort(sample(seq_along(y), round(frac * length(y))))
  }
}

# Run gspcr on a set of patients: cv_gspcr() tunes, est_gspcr() fits the 1-SE
# solution. Returns the selected molecules and ONE weight per molecule that
# combines all chosen PCs, so that  score = intercept + X[, active] %*% w_raw
# reproduces gspcr's own linear predictor exactly.
fit_gspcr = function(rows, y, fam) {
  ivs = Xs_df[rows, , drop = FALSE]
  dv = if (fam == "binomial") factor(y, levels = c(0, 1)) else y
  cv = cv_gspcr(dv = dv, ivs = ivs, fam = fam,
                thrs = "LLS", fit_measure = "LRT",
                nthrs = nthrs, npcs_range = npcs_range, K = K, oneSE = TRUE)
  sol = cv$solution$oneSE
  fit = est_gspcr(dv = dv, ivs = ivs, fam = fam,          # 1-SE choices passed explicitly
                  active_set = sol$active_set, ndim = sol$Q)
  
  Q = fit$ndim
  cf = fit$pca$pcamix$coef                                  # PC = c0 + sum_k a_k x_k
  act = rownames(cf[[1]])[-1]
  A = matrix(sapply(1:Q, function(q) cf[[q]][-1, 1]), ncol = Q)
  c0 = sapply(1:Q, function(q) cf[[q]][1, 1])
  g = coef(fit$glm_fit)
  g[is.na(g)] = 0
  w_raw = setNames(drop(A %*% g[-1]), act)                  # per log2 unit of the molecule
  sds = apply(X[rows, id_to_name[act], drop = FALSE], 2, sd)
  list(active = act, Q = Q, threshold = sol$threshold,
       intercept = unname(g[1] + sum(c0 * g[-1])),
       w_raw = w_raw,
       w_sd = setNames(w_raw * sds, id_to_name[act]))       # per SD: comparable across molecules
}

# Linear predictor (predicted outcome, or log-odds) for any patients
score_of = function(fg, rows) {
  drop(fg$intercept + as.matrix(Xs_df[rows, fg$active, drop = FALSE]) %*% fg$w_raw)
}

auc = function(y, p) {
  r = rank(p)
  n1 = sum(y == 1)
  n0 = sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

logloss = function(y, p) -mean(y * log(clip_p(p)) + (1 - y) * log(1 - clip_p(p)))


## ---------- 3. Analysis for one outcome --------------------------------

analyze_outcome = function(y, fam, name) {
  n = length(y)
  all_rows = seq_len(n)
  
  # (a) Outer loop: honest performance (nested CV)
  oof = matrix(NA, R_outer, n)
  choices = list()
  perf = list()
  for (r in 1:R_outer) {
    folds = make_folds(y, K_outer, fam)
    for (k in 1:K_outer) {
      tr = which(folds != k)
      te = which(folds == k)
      fg = tryCatch(fit_gspcr(tr, y[tr], fam), error = function(e) NULL)
      if (is.null(fg)) next                                  # failed fit: leave NA
      oof[r, te] = score_of(fg, te)
      choices[[length(choices) + 1]] = data.frame(repeat_ = r, fold = k, Q = fg$Q,
                                                  threshold = fg$threshold, n_molecules = length(fg$active))
    }
    ok = !is.na(oof[r, ])
    if (fam == "gaussian") {
      perf[[r]] = data.frame(repeat_ = r, R2 = 1 - sum((y[ok] - oof[r, ok])^2) / sum((y[ok] - mean(y[ok]))^2))
    } else {
      perf[[r]] = data.frame(repeat_ = r, AUC = auc(y[ok], oof[r, ok]),
                             logloss = logloss(y[ok], plogis(oof[r, ok])))
    }
  }
  perf = do.call(rbind, perf)
  choices = do.call(rbind, choices)
  
  # (b) Final model on all patients (for interpretation only)
  final = fit_gspcr(all_rows, y, fam)
  final_score = score_of(final, all_rows)
  
  # (c) Stability: gspcr rerun on B subsamples of patients
  stab = mclapply(1:B_stab, function(b) {
    idx = draw_subsample(y, subsample_frac, fam)
    fg = tryCatch(fit_gspcr(idx, y[idx], fam), error = function(e) NULL)
    if (is.null(fg)) return(NULL)
    list(w = fg$w_sd, cor = cor(score_of(fg, all_rows), final_score))
  }, mc.cores = n_cores, mc.set.seed = TRUE)
  sel_count = setNames(numeric(ncol(X)), colnames(X))
  w_sum = sel_count
  score_cor = rep(NA, B_stab)
  for (b in seq_along(stab)) {
    if (is.null(stab[[b]]) || inherits(stab[[b]], "try-error")) next
    sel = names(stab[[b]]$w)
    sel_count[sel] = sel_count[sel] + 1
    w_sum[sel] = w_sum[sel] + stab[[b]]$w
    score_cor[b] = stab[[b]]$cor
  }
  n_ok = sum(!is.na(score_cor))
  freq = sel_count / max(n_ok, 1)
  in_final = colnames(X) %in% names(final$w_sd)
  mol = data.frame(molecule = colnames(X),
                   selection_freq = freq,
                   in_final_model = in_final,
                   final_weight_per_SD = ifelse(in_final, final$w_sd[colnames(X)], NA),
                   mean_weight_when_selected = ifelse(sel_count > 0, w_sum / pmax(sel_count, 1), NA),
                   check.names = FALSE)
  mol = mol[mol$selection_freq > 0 | mol$in_final_model, ]
  mol = mol[order(-mol$selection_freq, -abs(mol$final_weight_per_SD)), ]
  rownames(mol) = NULL
  
  list(name = name, fam = fam, y = y, perf = perf, choices = choices, final = final,
       oof_mean = colMeans(oof, na.rm = TRUE), mol = mol, score_cor = score_cor, n_stab_ok = n_ok)
}


## =====================================================================
## Run every exam x omic combination, each saved in its own folder
## =====================================================================

for (exam in exams) {
  for (omic_label in names(omics)) {
    
    omic_file     = file.path(data_dir, sprintf(omic_pattern, omics[[omic_label]], exam))
    clinical_file = file.path(outcome_dir, sprintf(clinical_pattern, exam))
    out_dir       = file.path(results_dir, sprintf("exam_%d_%s", exam, tolower(omic_label)))
    
    cat("\n==================== Exam", exam, "-", omic_label, "====================\n")
    if (!file.exists(omic_file))       { cat("  Skipped: file not found:", omic_file, "\n"); next }
    if (!file.exists(clinical_file))   { cat("  Skipped: file not found:", clinical_file, "\n"); next }
    if (!file.exists(clinical_file_2)) { cat("  Skipped: file not found:", clinical_file_2, "\n"); next }
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    set.seed(seed)             # same random numbers for every run, so runs are reproducible
    t_run = Sys.time()
    
    ## ---------- 1. Load and align data (this run) ------------------------
    
    X = as.matrix(read.csv(omic_file, row.names = 1, check.names = FALSE))
    clin1 = read.csv(clinical_file, check.names = FALSE)
    clin2 = read.csv(clinical_file_2, check.names = FALSE)
    stopifnot(id_col %in% colnames(clin1), id_col %in% colnames(clin2))
    
    # Take each outcome from whichever file has it (2022 file first for the events),
    # so no column is duplicated by the merge
    from2 = intersect(names(outcomes), colnames(clin2))
    from1 = setdiff(intersect(names(outcomes), colnames(clin1)), from2)
    missing = setdiff(names(outcomes), c(from1, from2))
    if (length(missing) > 0) cat("  Not found in either clinical file, skipped for this run:", paste(missing, collapse = "; "), "\n")
    run_outcomes = outcomes[c(from1, from2)]                 # outcomes available for this exam
    cat("From Exam 1 file:", paste(from1, collapse = "; "), "\n")
    cat("From 2022 file:  ", paste(from2, collapse = "; "), "\n")
    
    clin = merge(clin1[, c(id_col, from1), drop = FALSE],
                 clin2[, c(id_col, from2), drop = FALSE],
                 by = id_col)
    rownames(clin) = as.character(clin[[id_col]])
    clin[[id_col]] = NULL
    
    # No imputation. Patients need every analyzed outcome; molecules are filtered by
    # missingness instead of dropping every patient with any missing molecule.
    clin = clin[complete.cases(clin[, names(run_outcomes)]), , drop = FALSE]
    common = intersect(rownames(X), rownames(clin))
    X = X[common, , drop = FALSE]
    clin = clin[common, , drop = FALSE]
    cat("Patients with omics data and all analyzed outcomes:", nrow(X), " Molecules:", ncol(X), "\n")
    
    # Missingness of each molecule among these patients (uses no outcome information)
    miss = colMeans(is.na(X))
    
    # How many molecules and patients each cutoff would keep (to help choose max_missing)
    cut_table = do.call(rbind, lapply(c(0, 0.01, 0.05, 0.10, 0.20, 0.30), function(cc) {
      keep = miss <= cc
      data.frame(max_missing = cc, molecules_kept = sum(keep),
                 patients_kept = sum(complete.cases(X[, keep, drop = FALSE])))
    }))
    cat("Molecules and patients kept at different missingness cutoffs:\n")
    print(cut_table, row.names = FALSE)
    write.csv(cut_table, file.path(out_dir, paste0(safe_name(omic_label), "_missingness_cutoffs.csv")), row.names = FALSE)
    
    # 1) Drop molecules missing in more than max_missing of patients
    dropped = names(miss)[miss > max_missing]
    write.csv(data.frame(molecule = names(miss), fraction_missing = round(miss, 4),
                         kept = miss <= max_missing, check.names = FALSE),
              file.path(out_dir, paste0(safe_name(omic_label), "_molecule_missingness.csv")), row.names = FALSE)
    X = X[, miss <= max_missing, drop = FALSE]
    cat("Dropped", length(dropped), "molecules with more than", 100 * max_missing, "% missing; kept", ncol(X), "\n")
    
    # 2) gspcr needs complete data: drop only the patients still missing a KEPT molecule
    n_before = nrow(X)
    X = X[complete.cases(X), , drop = FALSE]
    clin = clin[rownames(X), , drop = FALSE]
    stopifnot(identical(rownames(X), rownames(clin)))
    cat("Dropped", n_before - nrow(X), "patients still missing a kept molecule\n")
    
    X = X[, apply(X, 2, sd) > 1e-8, drop = FALSE]       # constant molecules carry no information
    cat("Samples used:", nrow(X), " Molecules:", ncol(X), "\n")
    
    for (o in names(run_outcomes)[run_outcomes == "binomial"]) {
      stopifnot(all(clin[[o]] %in% c(0, 1)))
      cat(o, ":", sum(clin[[o]] == 1), "events of", nrow(clin), "\n")
    }
    for (o in intersect(log_outcomes, names(run_outcomes))) stopifnot(all(clin[[o]] > 0))
    
    # gspcr works on a data.frame; use safe ids internally, real names in the output
    safe_ids = paste0("f", seq_len(ncol(X)))
    id_to_name = setNames(colnames(X), safe_ids)
    Xs_df = as.data.frame(X)
    names(Xs_df) = safe_ids
    
    
    ## ---------- 4. Run every outcome ---------------------------------------
    
    results = list()
    for (o in names(run_outcomes)) {
      cat("Running", o, "...\n")
      y = clin[[o]]
      if (o %in% log_outcomes) y = log(y)
      t0 = Sys.time()
      results[[o]] = tryCatch(analyze_outcome(y, run_outcomes[[o]], o),
                              error = function(e) { cat("  skipped:", conditionMessage(e), "\n"); NULL })
      cat("  done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
    }
    results = Filter(Negate(is.null), results)
    
    
    ## ---------- 5. Tables ---------------------------------------------------
    
    summary_table = do.call(rbind, lapply(results, function(r) {
      data.frame(outcome = outcome_labels[[r$name]],
                 type = r$fam,
                 n = length(r$y),
                 events = if (r$fam == "binomial") sum(r$y == 1) else NA,
                 final_n_molecules = length(r$final$active),
                 final_Q = r$final$Q,
                 outer_R2 = if (r$fam == "gaussian") round(mean(r$perf$R2), 3) else NA,
                 outer_AUC = if (r$fam == "binomial") round(mean(r$perf$AUC), 3) else NA,
                 outer_logloss = if (r$fam == "binomial") round(mean(r$perf$logloss), 3) else NA,
                 n_stable = sum(r$mol$selection_freq >= stable_cut),
                 stability_runs_ok = r$n_stab_ok,
                 median_score_stability = round(median(r$score_cor, na.rm = TRUE), 3),
                 check.names = FALSE)
    }))
    rownames(summary_table) = NULL
    print(summary_table)
    write.csv(summary_table, file.path(out_dir, paste0(safe_name(omic_label), "_summary.csv")), row.names = FALSE)
    
    for (r in results) {
      write.csv(r$mol, file.path(out_dir, paste0(safe_name(omic_label), "_", safe_name(r$name), "_molecules.csv")),
                row.names = FALSE)
      write.csv(r$choices, file.path(out_dir, paste0(safe_name(omic_label), "_", safe_name(r$name), "_outer_choices.csv")),
                row.names = FALSE)
    }
    
    
    ## ---------- 6. Plot A: molecule weights in the final model -------------
    ## Bars = weight per SD of the molecule (combines all chosen PCs). Red = higher in
    ## patients with higher predicted outcome (or event); blue = lower.
    ## Label = selection frequency over the subsamples.
    
    load_df = do.call(rbind, lapply(results, function(r) {
      w = r$final$w_sd[order(-abs(r$final$w_sd))]
      w = head(w, top_n)
      f = r$mol$selection_freq[match(names(w), r$mol$molecule)]
      data.frame(outcome = outcome_labels[[r$name]], molecule = names(w), weight = unname(w), freq = f)
    }))
    load_df$direction = ifelse(load_df$weight > 0, "Higher with higher outcome", "Lower with higher outcome")
    load_df$key = paste(load_df$outcome, load_df$molecule, sep = "___")
    load_df$key = factor(load_df$key, levels = unique(load_df$key[order(load_df$outcome, abs(load_df$weight))]))
    
    pA = ggplot(load_df, aes(x = weight, y = key, fill = direction)) +
      geom_col(width = 0.75) +
      geom_vline(xintercept = 0, linewidth = 0.4) +
      geom_text(aes(label = paste0(round(100 * freq), "%"), hjust = ifelse(weight > 0, -0.15, 1.15)), size = 2.6) +
      facet_wrap(~ outcome, scales = "free") +
      scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
      scale_x_continuous(expand = expansion(mult = 0.25)) +
      scale_fill_manual(values = c("Higher with higher outcome" = "#C0392B", "Lower with higher outcome" = "#2E86C1")) +
      labs(title = paste(omic_label, ": molecule weights in each outcome's final GSPCR model"),
           subtitle = paste0("Weight per SD of the molecule, combining all chosen PCs; label = selection frequency over ",
                             B_stab, " subsamples"),
           x = "Weight (outcome units, or log-odds, per SD of the molecule)", y = NULL, fill = NULL) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom", strip.text = element_text(face = "bold"))
    ggsave(file.path(out_dir, paste0(safe_name(omic_label), "_A_weights.pdf")), pA, width = 16, height = 12)
    
    
    ## ---------- 7. Plot B: out-of-fold score vs outcome ---------------------
    ## The score comes from the OUTER folds (patients never used to build the model
    ## that scored them), averaged over repeats: an honest picture.
    
    for (r in results) {
      df = data.frame(score = r$oof_mean, y = r$y)
      lab = outcome_labels[[r$name]]
      if (r$fam == "binomial") {
        sub_txt = sprintf("Outer CV: AUC = %.2f, log loss = %.3f", mean(r$perf$AUC), mean(r$perf$logloss))
        df$group = factor(df$y, levels = c(0, 1), labels = c("No (0)", "Yes (1)"))
        pB = ggplot(df, aes(x = group, y = score, fill = group)) +
          geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.5) +
          geom_jitter(width = 0.12, size = 1.6, alpha = 0.7) +
          scale_fill_manual(values = c("No (0)" = "#2E86C1", "Yes (1)" = "#C0392B"), guide = "none") +
          labs(x = lab, y = "Out-of-fold score (predicted log-odds)")
      } else {
        sub_txt = sprintf("Outer CV: R2 = %.2f", mean(r$perf$R2))
        pB = ggplot(df, aes(x = score, y = y)) +
          geom_point(size = 1.6, alpha = 0.7) +
          geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
          labs(x = "Out-of-fold score (predicted outcome)", y = lab)
      }
      pB = pB + labs(title = paste(omic_label, ":", lab), subtitle = sub_txt) + theme_bw(base_size = 12)
      ggsave(file.path(out_dir, paste0(safe_name(omic_label), "_B_score_", safe_name(r$name), ".pdf")),
             pB, width = 6, height = 5)
    }
    
    
    ## ---------- 8. Plot C: stable molecules across outcomes (heatmap) -------
    ## Rows = molecules stable (selection frequency >= stable_cut) for at least one
    ## outcome. Colour = mean weight when selected, scaled within each outcome to
    ## [-1, 1]; number = selection frequency.
    
    stab_mols = unique(unlist(lapply(results, function(r) r$mol$molecule[r$mol$selection_freq >= stable_cut])))
    if (length(stab_mols) == 0) {
      stab_mols = unique(unlist(lapply(results, function(r) head(r$mol$molecule, 5))))
      cat("No molecule reached the stability cut; heatmap shows the 5 most frequent per outcome.\n")
    }
    heat_df = do.call(rbind, lapply(results, function(r) {
      i = match(stab_mols, r$mol$molecule)
      data.frame(molecule = stab_mols, outcome = outcome_labels[[r$name]],
                 freq = ifelse(is.na(i), 0, r$mol$selection_freq[i]),
                 weight = ifelse(is.na(i), NA, r$mol$mean_weight_when_selected[i]))
    }))
    heat_df$weight[heat_df$freq < 0.2] = NA                # rarely selected: shown as grey
    # Weights are on each outcome's own scale (mg/dL, log-odds, ...), so scale them
    # to the largest absolute weight within each outcome before comparing colours
    for (o in unique(heat_df$outcome)) {
      i = heat_df$outcome == o
      mx = max(abs(heat_df$weight[i]), na.rm = TRUE)
      if (is.finite(mx) && mx > 0) heat_df$weight[i] = heat_df$weight[i] / mx
    }
    wide = tapply(ifelse(is.na(heat_df$weight), 0, heat_df$weight), list(heat_df$molecule, heat_df$outcome), sum)
    mol_order = if (nrow(wide) > 2) rownames(wide)[hclust(dist(wide))$order] else rownames(wide)
    heat_df$molecule = factor(heat_df$molecule, levels = mol_order)
    heat_df$outcome = factor(heat_df$outcome, levels = unname(sapply(results, function(r) outcome_labels[[r$name]])))
    
    pC = ggplot(heat_df, aes(x = outcome, y = molecule, fill = weight)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = ifelse(freq >= 0.2, paste0(round(100 * freq)), "")), size = 2.4) +
      scale_fill_gradient2(low = "#2E86C1", mid = "white", high = "#C0392B", midpoint = 0,
                           limits = c(-1, 1), na.value = "grey88", name = "Relative weight\n(within outcome)") +
      labs(title = paste(omic_label, ": stable molecules across clinical outcomes"),
           subtitle = paste0("Numbers = % of ", B_stab, " subsamples selecting the molecule; grey = selected in < 20%"),
           x = NULL, y = NULL) +
      theme_minimal(base_size = 11) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"), panel.grid = element_blank())
    ggsave(file.path(out_dir, paste0(safe_name(omic_label), "_C_heatmap.pdf")), pC,
           width = 3 + 1.2 * length(results), height = 3 + 0.22 * length(stab_mols), limitsize = FALSE)
    
    
    ## ---------- 9. Plot D: selection frequency per outcome ------------------
    
    freq_df = do.call(rbind, lapply(results, function(r) {
      d = head(r$mol, 20)
      data.frame(outcome = outcome_labels[[r$name]], molecule = d$molecule, freq = d$selection_freq)
    }))
    freq_df$key = paste(freq_df$outcome, freq_df$molecule, sep = "___")
    freq_df$key = factor(freq_df$key, levels = unique(freq_df$key[order(freq_df$outcome, freq_df$freq)]))
    
    pD = ggplot(freq_df, aes(x = freq, y = key, fill = freq >= stable_cut)) +
      geom_col(width = 0.75) +
      geom_vline(xintercept = stable_cut, linetype = "dashed") +
      facet_wrap(~ outcome, scales = "free_y") +
      scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
      scale_x_continuous(limits = c(0, 1), labels = function(x) paste0(100 * x, "%")) +
      scale_fill_manual(values = c(`TRUE` = "#1F3A5F", `FALSE` = "grey70"),
                        labels = c(`TRUE` = "Stable", `FALSE` = "Not stable"), name = NULL) +
      labs(title = paste(omic_label, ": how often each molecule is selected by GSPCR"),
           subtitle = paste0("GSPCR rerun on ", B_stab, " subsamples of ", 100 * subsample_frac,
                             "% of patients; dashed line = ", 100 * stable_cut, "%"),
           x = "Selection frequency", y = NULL) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom", strip.text = element_text(face = "bold"))
    ggsave(file.path(out_dir, paste0(safe_name(omic_label), "_D_stability.pdf")), pD, width = 16, height = 12)
    
    cat("All results saved in", out_dir, "\n")
    cat("Exam", exam, "-", omic_label, "finished in",
        round(as.numeric(difftime(Sys.time(), t_run, units = "mins")), 1), "min\n")
    
  }   # end omic loop
}   # end exam loop