#====================================================
# Omics sample selection and molecule filtering for the MESA T2D project
#
# The T2D group, as in Step 1 (molecule selection): the 746 with T2D at Exam 1 and the 608 new cases at Exam 5 or 6
# (t2d_cohort below). Once diabetic, diabetic at every later exam. For each exam (1, 5, 6) the people with T2D by that
# exam (Exam 1: the 746; Exam 5: + new at Exam 5; Exam 6: + new at Exam 6) who have a sample at that exam get one row
# with the OUTCOME_FAMILIES columns (same names at every exam), and their selected molecules (data/selected_proteins.csv, data/selected_metabolites.csv from Step 1) are written alongside.
#
# Stops, saying what is missing, when an exam.s samples or diabetes status cannot be found.
# Used by MESA_Metadata_Processing_T2D_Only.R and _targets.R. Definitions: scripts/1_metadata/README.md
#====================================================

OMICS_EXAMS = c(1, 5, 6)
METAB_METHODS = c("HILIC_Pos", "Amide_Neg", "C8_Pos", "C18_Neg")

find_one = function(dir, pattern) {
  f = list.files(dir, pattern = pattern, full.names = TRUE)
  if (length(f) != 1) stop("expected one file matching '", pattern, "' in ", dir, ", found ", length(f), call. = FALSE)
  f
}

# metabolomics folder for one method and exam, flat or nested layout; stops when missing
metab_dir = function(data_dir, method, exam) {
  d = file.path(data_dir, sprintf("MesaMetabolomics_PilotX01_%s_E%d", method, exam))
  if (!dir.exists(d)) d = file.path(data_dir, sprintf("MesaMetabolomics_PilotX01_Exam%d", exam), basename(d))
  if (!dir.exists(d)) stop("Exam ", exam, ": no ", method, " metabolomics folder (", basename(d), ") in ", data_dir,
                           ". Stopping: the samples for this exam cannot be determined.", call. = FALSE)
  d
}

#----------------------------------------------------
# Selected molecules (Step 1)
#----------------------------------------------------

read_selected = function(data_dir) {
  sp = data.table::fread(file.path(data_dir, "selected_proteins.csv"))
  sm = data.table::fread(file.path(data_dir, "selected_metabolites.csv"),
                         colClasses = list(character = c("compound_id", "hmdb_id")))
  sm[, key := paste(trimws(name), trimws(compound_id), sep = " | ")]
  list(proteins = sp, metabolites = sm)
}

#----------------------------------------------------
# Proteins: one Olink file holds all exams
#----------------------------------------------------

read_olink = function(data_dir, features) {
  f = find_one(file.path(data_dir, "Proteomics_Olink_3K_SIDNO_All_20251210"), "Protein_Clean.*\\.csv$")
  hdr = names(data.table::fread(f, nrows = 0))
  need = c("sidno", "Exam", "Batch")
  if (length(setdiff(need, hdr))) stop("Olink file has no ", paste(setdiff(need, hdr), collapse = ", "), " column", call. = FALSE)
  miss = setdiff(features, hdr)
  if (length(miss)) message("selected proteins not in the Olink file: ", paste(miss, collapse = ", "))
  ol = data.table::fread(f, select = c(need, intersect(features, hdr)), na.strings = c("NA", ""))
  data.table::setnames(ol, "sidno", "subject_id")
  ol[!is.na(subject_id)]
}

#----------------------------------------------------
# Metabolites: one folder per method and exam; matched by name + compound ID (row order differs between exams)
#----------------------------------------------------

read_metab_method = function(data_dir, method, exam, sm) {
  d = metab_dir(data_dir, method, exam)
  si = data.table::fread(find_one(d, "SampleInfo"), colClasses = list(character = "TOM_ID"))
  if (!all(c("TOM_ID", "subject_id") %in% names(si)))
    stop("Exam ", exam, " ", method, ": SampleInfo has no TOM_ID/subject_id; cannot link samples to people.", call. = FALSE)
  si = si[!is.na(subject_id)]                                  # QC and pooled samples have no subject_id
  f = find_one(d, "_Data_")
  scols = intersect(names(data.table::fread(f, nrows = 0)), si$TOM_ID)
  raw = data.table::fread(f, na.strings = c("NA", ""), colClasses = list(numeric = scols))
  idcol = intersect(c("Compound_ID_X01", "MRM_Transition"), names(raw))[1]
  nm = trimws(as.character(raw$Metabolite))
  key = paste(nm, trimws(if (is.na(idcol)) "" else as.character(raw[[idcol]])), sep = " | ")
  this_method = method
  want = sm[sm[["method"]] == this_method]
  hit = match(want$key, key)
  for (i in which(is.na(hit))) {                               # fall back to the name alone when unique in this file
    j = which(nm == trimws(want$name[i]))
    if (length(j) == 1) hit[i] = j
  }
  found = !is.na(hit)
  x = t(as.matrix(raw[hit[found], scols, with = FALSE]))
  storage.mode(x) = "double"
  x[x <= 0] = NA                                               # zero or negative = below detection
  x = log2(x)                                                  # as in Step 1
  colnames(x) = want$feature[found]
  ids = si$subject_id[match(scols, si$TOM_ID)]
  proj = if ("Project" %in% names(si)) as.character(si$Project[match(scols, si$TOM_ID)]) else NA_character_
  dt = data.table::data.table(subject_id = ids, x)
  list(data = dt[!duplicated(subject_id)], project = data.table::data.table(subject_id = ids, metab_project = proj),
       missing = want[!found, .(feature, name, method)])
}

#----------------------------------------------------
# One exam: everything with a sample, before selection
#----------------------------------------------------

read_exam_omics = function(data_dir, exam, sel, olink) {
  p = olink[Exam == exam][!duplicated(subject_id)]
  parts = list(); proj = list(); missing = list()
  for (m in METAB_METHODS) {
    r = read_metab_method(data_dir, m, exam, sel$metabolites)
    parts[[m]] = r$data; proj[[m]] = r$project; missing[[m]] = r$missing
  }
  metab = Reduce(function(a, b) merge(a, b, by = "subject_id", all = TRUE), parts)
  pr = data.table::rbindlist(proj)[order(is.na(metab_project))][!duplicated(subject_id)]
  samples = merge(p[, .(subject_id, olink_batch = as.character(Batch), has_proteins = 1L)],
                  pr[, .(subject_id, metab_project, has_metabolites = 1L)], by = "subject_id", all = TRUE)
  samples[is.na(has_proteins), has_proteins := 0L]
  samples[is.na(has_metabolites), has_metabolites := 0L]
  if (!nrow(samples)) stop("Exam ", exam, ": no proteomics or metabolomics samples found. Stopping.", call. = FALSE)
  p[, c("Exam", "Batch") := NULL]
  data.table::setnames(p, "subject_id", "sidno")
  missing = data.table::rbindlist(missing)
  if (nrow(missing)) missing = cbind(exam = exam, missing)
  list(proteins = p, metabolites = metab, samples = samples, missing = missing)
}

#----------------------------------------------------
# The T2D group (Step 1 definitions). Once diabetic, diabetic at every later exam.
#----------------------------------------------------

# the columns written for every exam, with their model families (same names at every exam)
OUTCOME_FAMILIES = c(`BMI (KG/M^2)` = "gaussian",
                     `FASTING GLUCOSE, CALIBRATED (MG/DL)` = "gaussian",
                     `FASTING INSULIN (MU/L, EXAM 5 SCALE)` = "gaussian",
                     `KIDNEY DISEASE` = "binomial",
                     `MYOCARDIAL INFARCTION` = "binomial",
                     `CORONARY HEART DISEASE (HARD)` = "binomial",
                     `CONGESTIVE HEART FAILURE` = "binomial",
                     `STROKE` = "binomial",
                     `DEATH` = "binomial")

# Step 1 (molecule selection) counts, used as a check
STEP1_PREVALENT = 746   # T2D at Exam 1 with both omics (5,925 with both omics - 5,179 without diabetes)
STEP1_NEW_CASES = 608   # new diabetes at Exam 5 or 6 among the 3,600 with follow-up status

# The T2D group exactly as in Step 1 (scripts/4_molecule_selection/load.R and 1_population.R):
#   both omics at Exam 1: Olink at Exam 1 and a sample in all four metabolomics methods at Exam 1
#   already T2D (first_seen 1): dm031c 2 or 3 (ADA 2003 fasting algorithm) and not MESA type 1 (dmtype1c != 1)
#   new cases: dm031c 0 or 1, a diabetes status at Exam 5 or 6, and dm035c 2 or 3 (first_seen 5),
#              otherwise dm036c 2 or 3 (first_seen 6)
t2d_cohort = function(data_dir, olink) {
  e1 = read_mesa(share_path(data_dir, "Exam1Main"), c("subject_id", "dm031c", "dmtype1c"))
  e5 = read_mesa(share_path(data_dir, "Exam5Main"), c("subject_id", "dm035c"))
  e6 = read_mesa(share_path(data_dir, "Exam6Main"), c("subject_id", "dm036c"))
  for (x in list(list(e1$dm031c, 1), list(e5$dm035c, 5), list(e6$dm036c, 6)))
    if (all(is.na(x[[1]]))) stop("Exam ", x[[2]], ": no diabetes status (dm03", x[[2]], "c). Stopping: the T2D group ",
                                 "cannot be determined.", call. = FALSE)
  both = unique(olink[Exam == 1, subject_id])
  for (m in METAB_METHODS) {
    si = data.table::fread(find_one(metab_dir(data_dir, m, 1), "SampleInfo"), select = "subject_id")
    both = intersect(both, si$subject_id[!is.na(si$subject_id)])
  }
  d = data.table::as.data.table(Reduce(function(a, b) merge(a, b, by = "subject_id", all.x = TRUE), list(e1, e5, e6)))
  d = d[subject_id %in% both]
  prev = d[dm031c %in% 2:3 & (is.na(dmtype1c) | dmtype1c != 1), subject_id]
  fu = d[dm031c %in% 0:1 & (!is.na(dm035c) | !is.na(dm036c))]
  fu[, first_seen := data.table::fcase(dm035c %in% 2:3, 5L, dm036c %in% 2:3, 6L, default = NA_integer_)]
  cohort = rbind(data.table::data.table(subject_id = prev, first_seen = 1L), fu[!is.na(first_seen), .(subject_id, first_seen)])
  n_prev = sum(cohort$first_seen == 1); n_new = sum(cohort$first_seen > 1)
  if (n_prev != STEP1_PREVALENT || n_new != STEP1_NEW_CASES)
    warning("T2D group differs from Step 1: ", n_prev, " already T2D (Step 1: ", STEP1_PREVALENT, "), ", n_new,
            " new cases (Step 1: ", STEP1_NEW_CASES, "). Check the data files match the Step 1 run.",
            call. = FALSE, immediate. = TRUE)
  cohort
}

#----------------------------------------------------
# The whole selection: the T2D group x samples at each exam
#----------------------------------------------------

select_t2d_with_samples = function(data_dir, outcome_tables) {
  sel = read_selected(data_dir)
  olink = read_olink(data_dir, sel$proteins$feature)
  cohort = t2d_cohort(data_dir, olink)
  ev = outcome_tables$events
  out = list(); omics = list(); counts = list(); not_found = list()
  for (e in OMICS_EXAMS) {
    om = read_exam_omics(data_dir, e, sel, olink)
    s = om$samples
    s[, t2d_first_seen_exam := cohort$first_seen[match(subject_id, cohort$subject_id)]]
    s = s[t2d_first_seen_exam <= e]               # T2D by this exam: Exam 1 group, plus new cases from this exam on
    ids = s$subject_id
    if (!length(ids)) stop("Exam ", e, ": no one with T2D by this exam has a sample. Stopping.", call. = FALSE)
    group = cohort[first_seen <= e]
    counts[[length(counts) + 1]] = data.table::data.table(
      exam = e, t2d_by_this_exam = nrow(group), with_sample_kept = length(ids),
      already_t2d_exam1 = sum(s$t2d_first_seen_exam == 1), of_exam1_group = sum(group$first_seen == 1),
      new_at_exam5 = sum(s$t2d_first_seen_exam == 5), of_new_exam5 = sum(group$first_seen == 5),
      new_at_exam6 = sum(s$t2d_first_seen_exam == 6), of_new_exam6 = sum(group$first_seen == 6),
      kept_with_proteins = sum(s$has_proteins), kept_with_metabolites = sum(s$has_metabolites),
      kept_with_both = sum(s$has_proteins == 1 & s$has_metabolites == 1))

    # one row per kept person: this exam's measurements + events through 2022, the listed columns only
    t = outcome_tables[[paste0("exam", e)]]
    names(t)[names(t) %in% c("FASTING GLUCOSE (MG/DL)")] = "FASTING GLUCOSE, CALIBRATED (MG/DL)"   # Exams 5, 6 are
    names(t)[names(t) %in% c("FASTING INSULIN (MU/L)")] = "FASTING INSULIN (MU/L, EXAM 5 SCALE)"   # the reference scale
    tab = merge(data.frame(`SHARE ID NUMBER` = ids, check.names = FALSE), t, by = "SHARE ID NUMBER", all.x = TRUE)
    tab = merge(tab, ev, by = "SHARE ID NUMBER", all.x = TRUE)
    out[[paste0("exam", e)]] = tab[, c("SHARE ID NUMBER", names(OUTCOME_FAMILIES))]
    omics[[as.character(e)]] = list(proteins = om$proteins[sidno %in% ids], metabolites = om$metabolites[subject_id %in% ids],
                                    samples = s)
    not_found[[as.character(e)]] = om$missing
  }
  all_ids = unique(unlist(lapply(omics, function(o) o$samples$subject_id)))
  out$events = ev[ev$`SHARE ID NUMBER` %in% all_ids, , drop = FALSE]
  list(outcomes = out, omics = omics, counts = data.table::rbindlist(counts),
       not_found = data.table::rbindlist(not_found), cohort = cohort, selected = sel)
}

#----------------------------------------------------
# Save the molecule files (same names as before) in data/filtered/ (participant-level; not in git)
#----------------------------------------------------

write_filtered = function(selection, filtered_dir) {
  dir.create(filtered_dir, recursive = TRUE, showWarnings = FALSE)
  paths = character()
  for (e in names(selection$omics)) {
    o = selection$omics[[e]]
    for (nm in c("proteins", "metabolites", "samples")) {
      p = file.path(filtered_dir, sprintf("%s_E%s.csv", nm, e))
      data.table::fwrite(o[[nm]], p)
      paths = c(paths, p)
    }
  }
  sp = selection$selected$proteins
  sm = selection$selected$metabolites
  key = rbind(sp[, .(feature, name, type = "protein", source = panel, bmi_label, direction, attenuation)],
              sm[, .(feature, name, type = "metabolite", source = method, bmi_label, direction, attenuation)])
  paths = c(paths, file.path(filtered_dir, "molecule_key.csv"))
  data.table::fwrite(key, paths[length(paths)])
  nf = file.path(filtered_dir, "not_found.csv")
  if (nrow(selection$not_found)) { data.table::fwrite(selection$not_found, nf); paths = c(paths, nf) }
  else if (file.exists(nf)) file.remove(nf)
  data.table::fwrite(selection$counts, file.path(filtered_dir, "selection_counts.csv"))
  c(paths, file.path(filtered_dir, "selection_counts.csv"))
}
