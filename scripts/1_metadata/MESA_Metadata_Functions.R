#====================================================
# Clinical outcome tables for the MESA T2D project
# Exams 1, 5, 6 and adjudicated events through 2022.
#
# Variables are read by their MESA codes (definitions in the data dictionaries, data/*_DD.*);
# the output columns get plain names. Used by MESA_Metadata_Processing.R,
# MESA_Metadata_Processing_T2D_Only.R and _targets.R. Definitions: scripts/1_metadata/README.md
#
# Values are kept as measured: no outliers removed, no winsorizing, no transformation.
#====================================================

#----------------------------------------------------
# Reading
#----------------------------------------------------

# SHARe data file, flat (data/<file>) or nested (data/<package>/<file>)
share_path = function(data_dir, key) {
  f = paste0("SHARe_Mesa", key, "_DS.txt")
  p = file.path(data_dir, f)
  if (file.exists(p)) p else file.path(data_dir, paste0("SHARe_Mesa", key), f)
}

# Read only the needed columns; stop if one is missing
read_mesa = function(path, cols) {
  hdr = names(readr::read_tsv(path, n_max = 0, show_col_types = FALSE))
  miss = setdiff(cols, hdr)
  if (length(miss)) stop("not in ", basename(path), ": ", paste(miss, collapse = ", "))
  as.data.frame(readr::read_tsv(path, col_select = dplyr::all_of(cols), show_col_types = FALSE, progress = FALSE))
}

#----------------------------------------------------
# Coding helpers
#----------------------------------------------------

# 0 = no, 1 = yes; anything else (9 = don't know) becomes missing
yes_no = function(x) {
  x = suppressWarnings(as.numeric(x))
  ifelse(x %in% c(0, 1), x, NA)
}

# 1 if any source says yes; 0 if none says yes and at least one says no; otherwise missing
any_yes = function(...) {
  m = do.call(cbind, lapply(list(...), yes_no))
  ifelse(rowSums(m == 1, na.rm = TRUE) > 0, 1, ifelse(rowSums(m == 0, na.rm = TRUE) > 0, 0, NA))
}

# Diabetes at one exam, treated as type 2, and how it was identified (most specific first):
#   "glucose or HbA1c": fasting glucose >= 126 mg/dl, HbA1c >= 6.5%, or untreated diabetes by the MESA algorithm
#   "medication":       treated diabetes by the MESA algorithm (dm03xc = 3), glucose and HbA1c below the cut-offs
#   "report":           self-report or doctor's report only
# Cases found by glucose or HbA1c are more clearly type 2; medication or report alone cannot tell type 1 from type 2.
# dm: MESA 2003 ADA algorithm (0 normal, 1 IFG, 2 untreated diabetes, 3 treated diabetes)
diabetes_status = function(dm, glucose, hba1c = NULL, report = NULL, fasting = NULL) {
  dm = suppressWarnings(as.numeric(dm))
  g = suppressWarnings(as.numeric(glucose))
  if (!is.null(fasting)) g[suppressWarnings(as.numeric(fasting)) %in% 0] = NA   # glucose cut-off only in fasting samples
  a1c = if (is.null(hba1c)) rep(NA_real_, length(dm)) else suppressWarnings(as.numeric(hba1c))
  rep_yes = if (is.null(report)) rep(FALSE, length(dm)) else yes_no(report) %in% 1
  lab = (g >= 126) %in% TRUE | (a1c >= 6.5) %in% TRUE | dm %in% 2
  basis = ifelse(lab, "glucose or HbA1c", ifelse(dm %in% 3, "medication", ifelse(rep_yes, "report", NA)))
  known = !is.na(dm) | !is.na(g) | !is.na(a1c)
  list(diabetes = ifelse(!is.na(basis), 1, ifelse(known, 0, NA)), basis = basis)
}

#----------------------------------------------------
# One table per exam
#----------------------------------------------------

build_exam1 = function(data_dir) {
  d = read_mesa(share_path(data_dir, "Exam1Main"),
                c("subject_id", "sex1", "age1c", "bmi1c", "dm031c", "dmtype1c", "glucos1c", "inslnr1t", "kdnydis1", "diabet1", "dbpreg1"))
  report = ifelse(d$dbpreg1 %in% 1, 0, d$diabet1)          # diabetes only during pregnancy is not counted
  dx = diabetes_status(d$dm031c, d$glucos1c, report = report)
  data.frame(check.names = FALSE,
             `SHARE ID NUMBER` = d$subject_id,
             `SEX (0 = FEMALE, 1 = MALE)` = d$sex1,
             `AGE (YEARS)` = d$age1c,
             `BMI (KG/M^2)` = d$bmi1c,
             `DIABETES` = dx$diabetes,
             `DIABETES IDENTIFIED BY` = dx$basis,
             `MESA TYPE 1 DIABETES FLAG` = as.integer(d$dmtype1c %in% 1),
             `FASTING GLUCOSE, CALIBRATED (MG/DL)` = d$glucos1c,
             `FASTING INSULIN (MU/L, EXAM 5 SCALE)` = d$inslnr1t,
             `KIDNEY DISEASE` = any_yes(d$kdnydis1))
}

build_exam5 = function(data_dir) {
  d = read_mesa(share_path(data_dir, "Exam5Main"),
                c("subject_id", "sex1", "age5c", "bmi5c", "dm035c", "glucose5", "hba1c5", "insulin5", "kdnydis5", "kdnyf5", "diab5"))
  dx = diabetes_status(d$dm035c, d$glucose5, hba1c = d$hba1c5, report = d$diab5)
  data.frame(check.names = FALSE,
             `SHARE ID NUMBER` = d$subject_id,
             `SEX (0 = FEMALE, 1 = MALE)` = d$sex1,
             `AGE (YEARS)` = d$age5c,
             `BMI (KG/M^2)` = d$bmi5c,
             `DIABETES` = dx$diabetes,
             `DIABETES IDENTIFIED BY` = dx$basis,
             `FASTING GLUCOSE (MG/DL)` = d$glucose5,
             `HBA1C (%)` = d$hba1c5,
             `FASTING INSULIN (MU/L)` = d$insulin5,
             `KIDNEY DISEASE` = any_yes(d$kdnydis5, d$kdnyf5))
}

build_exam6 = function(data_dir) {
  d = read_mesa(share_path(data_dir, "Exam6Main"),
                c("subject_id", "sex1", "age6c", "bmi6c", "dm036c", "glucose6", "hba1c6", "insulin6", "fastingsample6", "kdnydis6", "kdnyf6", "diab6"))
  dx = diabetes_status(d$dm036c, d$glucose6, hba1c = d$hba1c6, report = d$diab6, fasting = d$fastingsample6)
  data.frame(check.names = FALSE,
             `SHARE ID NUMBER` = d$subject_id,
             `SEX (0 = FEMALE, 1 = MALE)` = d$sex1,
             `AGE (YEARS)` = d$age6c,
             `BMI (KG/M^2)` = d$bmi6c,
             `DIABETES` = dx$diabetes,
             `DIABETES IDENTIFIED BY` = dx$basis,
             `FASTING GLUCOSE (MG/DL)` = d$glucose6,
             `HBA1C (%)` = d$hba1c6,
             `FASTING INSULIN (MU/L)` = d$insulin6,
             `FASTING SAMPLE (8+ HOURS)` = yes_no(d$fastingsample6),
             `KIDNEY DISEASE` = any_yes(d$kdnydis6, d$kdnyf6))
}

build_events = function(data_dir) {
  d = read_mesa(share_path(data_dir, "EventsThruYear2022"),
                c("subject_id", "mi", "mitt", "chdh", "chdhtt", "chf", "chftt", "strk", "strktt", "dth", "dthtt"))
  data.frame(check.names = FALSE,
             `SHARE ID NUMBER` = d$subject_id,
             `MYOCARDIAL INFARCTION` = yes_no(d$mi),
             `CORONARY HEART DISEASE (HARD)` = yes_no(d$chdh),
             `CONGESTIVE HEART FAILURE` = yes_no(d$chf),
             `STROKE` = yes_no(d$strk),
             `DEATH` = yes_no(d$dth),
             `DAYS TO MYOCARDIAL INFARCTION OR END OF 2022` = d$mitt,
             `DAYS TO HARD CHD OR END OF 2022` = d$chdhtt,
             `DAYS TO CHF OR END OF 2022` = d$chftt,
             `DAYS TO STROKE OR END OF 2022` = d$strktt,
             `DAYS TO DEATH OR END OF 2022` = d$dthtt)
}

build_all_outcomes = function(data_dir) {
  list(exam1 = build_exam1(data_dir), exam5 = build_exam5(data_dir),
       exam6 = build_exam6(data_dir), events = build_events(data_dir))
}

#----------------------------------------------------
# Save
# Returns the paths so a target can use format = "file"
#----------------------------------------------------

OUTCOME_FILES = c(exam1 = "Exam_1_Patient_Outcomes", exam5 = "Exam_5_Patient_Outcomes",
                  exam6 = "Exam_6_Patient_Outcomes", events = "Thru_Year_2022_Patient_Outcomes")

write_outcomes = function(tables, out_dir, suffix = "") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  paths = file.path(out_dir, paste0(OUTCOME_FILES[names(tables)], suffix, ".csv"))
  for (i in seq_along(tables)) write.csv(tables[[i]], paths[i], row.names = FALSE)
  paths
}

# Counts only (no participant-level values), for a quick check after a run
summarize_outcomes = function(tables) {
  for (nm in names(tables)) {
    t = tables[[nm]]
    cat(sprintf("%s: %d people\n", nm, nrow(t)))
    for (v in setdiff(names(t), "SHARE ID NUMBER")) {
      x = t[[v]]
      if (is.character(x) || all(x %in% c(0, 1, NA))) {
        tab = table(x, useNA = "ifany")
        cat(sprintf("  %-45s %s\n", v, paste(names(tab), tab, sep = ": ", collapse = ", ")))
      } else {
        q = quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE)
        cat(sprintf("  %-45s n %d, missing %d, median %.1f (quartiles %.1f to %.1f)\n", v, sum(!is.na(x)), sum(is.na(x)),
                    q[2], q[1], q[3]))
      }
    }
  }
}
