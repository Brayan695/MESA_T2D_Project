# Step 1c: one pooled logistic regression (discrete-time survival) per molecule, twice:
#   main: logit P(diabetes in the interval) = interval + interval length + molecule (per SD) + age + sex + race + site + batch
#   bmi:  the same with BMI at Exam 1 added
# Batch = Olink batch for proteins, metabolomics project for metabolites. Each model uses the rows with a value.
# Selection rule: main-model p below the Bonferroni threshold ALPHA / number of molecules. The BMI model does not
# select; it labels each selected molecule BMI-dependent (no longer below the threshold with BMI) or BMI-independent.
# Output: tables/step1_results.csv (one row per molecule), summary/3_fit_models.txt

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "1_molecule_selection")
})
if (!exists("Z")) source(file.path(here, "2_molecules.R"))
open_summary("3_fit_models")

say("## Model fits")
base <- function(with_bmi, batch_var) {
  f <- if (with_bmi) ~ factor(interval) + length + age + sex + race + site + bmi else ~ factor(interval) + length + age + sex + race + site
  B <- model.matrix(f, pp)
  cbind(B, model.matrix(~ b, data.table(b = pp[[batch_var]]))[, -1, drop = FALSE])   # batch dummies (Olink batch or project)
}
designs <- list(protein = list(main = base(FALSE, "obatch"), bmi = base(TRUE, "obatch")),
                metabolite = list(main = base(FALSE, "mproj"), bmi = base(TRUE, "mproj")))
y <- pp$event
fit_one <- function(j, B) {
  z <- Z[pp$idx, j]
  ok <- !is.na(z) & complete.cases(B)
  Xd <- cbind(B[ok, , drop = FALSE], molecule = z[ok])
  fit <- suppressWarnings(glm.fit(Xd, y[ok], family = binomial()))
  p <- fit$rank
  cf <- fit$coefficients
  vc <- chol2inv(fit$qr$qr[1:p, 1:p, drop = FALSE])      # as summary.glm, dispersion 1
  se <- rep(NA_real_, length(cf))
  se[fit$qr$pivot[1:p]] <- sqrt(diag(vc))
  k <- which(names(cf) == "molecule")
  c(beta = unname(cf[k]), se = se[k], n_rows = sum(ok), n_people = length(unique(pp$subject_id[ok])), events = sum(y[ok]),
    converged = as.integer(fit$converged))
}
run <- function(label) {
  t0 <- Sys.time()
  res <- rbindlist(lapply(c("protein", "metabolite"), function(pl) {
    cols <- feat[(platform == "protein") == (pl == "protein"), feature]
    B <- designs[[pl]][[label]]
    r <- mclapply(cols, fit_one, B = B, mc.cores = CORES)
    data.table(feature = cols, do.call(rbind, r))
  }))
  res[, p := 2 * pnorm(-abs(beta / se))]
  res[, fdr := p.adjust(p, "BH")]
  say(sprintf("fitted %d models (%s): %.1f min; not converged: %d", nrow(res), label, as.numeric(Sys.time() - t0, units = "mins"),
              sum(res$converged == 0)))
  res
}
main <- run("main")
bmi <- run("bmi")
setnames(bmi, c("beta", "se", "p", "fdr", "n_rows", "n_people", "events", "converged"),
         c("beta_bmi", "se_bmi", "p_bmi", "fdr_bmi", "n_rows_bmi", "n_people_bmi", "events_bmi", "converged_bmi"))
res <- merge(merge(feat, main, by = "feature"), bmi, by = "feature")
n_tests <- nrow(res)
bonf <- ALPHA / n_tests
res[, `:=`(OR = exp(beta), ci_low = exp(beta - 1.96 * se), ci_high = exp(beta + 1.96 * se),
           OR_bmi = exp(beta_bmi), direction = fifelse(beta > 0, "higher = more diabetes", "higher = less diabetes"),
           bonferroni_main = p < bonf, bonferroni_bmi = p_bmi < bonf,
           fdr5_main = fdr < FDR_CUT, fdr5_bmi = fdr_bmi < FDR_CUT,
           attenuation = round(beta_bmi / beta, 2))]
res[, selected := bonferroni_main]                 # the selection rule; swap in fdr5_main etc. to try another
res[, bmi_label := fifelse(!selected, "", fifelse(bonferroni_bmi, "BMI-independent", "BMI-dependent"))]
setorder(res, p)
save_table(res[, .(feature, platform, panel, name, missing_pct, n_people, n_rows, events, beta, se, OR, ci_low, ci_high, p, fdr,
                   beta_bmi, se_bmi, OR_bmi, p_bmi, fdr_bmi, attenuation, direction, selected, bmi_label,
                   bonferroni_main, bonferroni_bmi, fdr5_main, fdr5_bmi, converged, converged_bmi)], "step1_results")
say(sprintf("selection: main model p < %.2g (Bonferroni, %.2f / %d tests); selected %d; results in tables/step1_results.csv",
            bonf, ALPHA, n_tests, sum(res$selected)))
close_summary()
