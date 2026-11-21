# Step 01: filter the MESA omics files to the molecules selected in Step 1 (data/selected_proteins.csv,
# data/selected_metabolites.csv), for Exams 1, 5 and 6.
#
# Writes to data/filtered/ (participant-level, not in git), one row per person, one column per molecule:
#   proteins_E<exam>.csv      sidno + selected Olink proteins (NPX, already log2)
#   metabolites_E<exam>.csv   subject_id + selected metabolites (zeros and negatives -> missing, then log2, as in Step 1)
#   samples_E<exam>.csv       subject_id, Olink batch, metabolomics project (removed in step 03)
#   molecule_key.csv          column ID -> name, type, panel or method, BMI label, direction
#   not_found.csv             only when a selected metabolite is missing from an exam's files
# Metabolites are matched by name + compound ID (Compound_ID_X01, or MRM_Transition for Amide_Neg), not by row
# number, because row order can differ between exams. Column names are the same in every exam.

if (!exists("S6_SETUP")) source("scripts/6_wgcna_selected/00_setup.R")
start_log("01_filter_molecules")

sp <- fread(file.path(DATA_DIR, "selected_proteins.csv"))
sm <- fread(file.path(DATA_DIR, "selected_metabolites.csv"), colClasses = list(character = c("compound_id", "hmdb_id")))
sm[, key := paste(trimws(name), trimws(compound_id), sep = " | ")]
say("selected: ", nrow(sp), " proteins, ", nrow(sm), " metabolites")

# ---- proteins (one file holds all exams)
pfile <- find1(file.path(DATA_DIR, "Proteomics_Olink_3K_SIDNO_All_20251210"), "Protein_Clean.*\\.csv$")
phdr <- names(fread(pfile, nrows = 0))
miss_p <- setdiff(sp$feature, phdr)
if (length(miss_p)) say("proteins not in the Olink file: ", paste(miss_p, collapse = ", "))
ol <- fread(pfile, select = c("sidno", "Exam", intersect("Batch", phdr), intersect(sp$feature, phdr)), na.strings = c("NA", ""))
if (!"Batch" %in% names(ol)) ol[, Batch := NA_character_]
batch <- list()
for (e in EXAMS) {
  x <- first_per_person(ol[Exam == e], "sidno")
  batch[[as.character(e)]] <- x[, .(subject_id = sidno, olink_batch = as.character(Batch))]
  x[, c("Exam", "Batch") := NULL]
  fwrite(x, file.path(FILTERED, sprintf("proteins_E%d.csv", e)))
  say("Exam ", e, " proteins: ", nrow(x), " people x ", ncol(x) - 1, " proteins")
}
rm(ol)

# ---- metabolites (one folder per method and exam)
read_method <- function(m, e) {
  d <- file.path(DATA_DIR, sprintf("MesaMetabolomics_PilotX01_%s_E%d", m, e))
  if (!dir.exists(d)) d <- file.path(DATA_DIR, sprintf("MesaMetabolomics_PilotX01_Exam%d", e), basename(d))   # nested layout
  if (!dir.exists(d)) { say("  missing folder: ", basename(d)); return(NULL) }
  si <- fread(find1(d, "SampleInfo"), colClasses = list(character = "TOM_ID"))
  f <- find1(d, "_Data_")
  scols <- intersect(names(fread(f, nrows = 0)), si$TOM_ID)
  raw <- fread(f, na.strings = c("NA", ""), colClasses = list(numeric = scols))
  idcol <- intersect(c("Compound_ID_X01", "MRM_Transition"), names(raw))[1]
  nm <- trimws(as.character(raw$Metabolite))
  key <- paste(nm, trimws(if (is.na(idcol)) "" else as.character(raw[[idcol]])), sep = " | ")
  want <- sm[method == m]
  hit <- match(want$key, key)
  for (i in which(is.na(hit))) {          # fall back to the name alone when it is unique in this file
    j <- which(nm == trimws(want$name[i]))
    if (length(j) == 1) hit[i] <- j
  }
  found <- !is.na(hit)
  x <- t(as.matrix(raw[hit[found], scols, with = FALSE]))
  storage.mode(x) <- "double"
  x[x <= 0] <- NA
  x <- log2(x)
  colnames(x) <- want$feature[found]
  ids <- si$subject_id[match(scols, si$TOM_ID)]
  proj <- if ("Project" %in% names(si)) as.character(si$Project[match(scols, si$TOM_ID)]) else NA_character_
  list(data = first_per_person(data.table(subject_id = ids, x), "subject_id"),
       project = data.table(subject_id = ids, metab_project = proj),
       missing = want[!found, .(feature, name, method)])
}

not_found <- list()
for (e in EXAMS) {
  parts <- list()
  proj <- list()
  for (m in METHODS) {
    r <- read_method(m, e)
    if (is.null(r)) next
    parts[[m]] <- r$data
    proj[[m]] <- r$project
    if (nrow(r$missing)) not_found[[paste(e, m)]] <- cbind(exam = e, r$missing)
    say("Exam ", e, " ", m, ": ", ncol(r$data) - 1, " of ", sum(sm$method == m), " selected metabolites found")
  }
  if (length(parts)) {
    x <- Reduce(function(a, b) merge(a, b, by = "subject_id", all = TRUE), parts)
    fwrite(x, file.path(FILTERED, sprintf("metabolites_E%d.csv", e)))
    say("Exam ", e, " metabolites: ", nrow(x), " people x ", ncol(x) - 1, " metabolites")
    pr <- rbindlist(proj)[!is.na(subject_id)]
    pr <- pr[order(is.na(metab_project))][!duplicated(subject_id)]   # first known project per person
  } else {
    pr <- data.table(subject_id = integer(), metab_project = character())
  }
  samples <- merge(batch[[as.character(e)]], pr, by = "subject_id", all = TRUE)
  fwrite(samples, file.path(FILTERED, sprintf("samples_E%d.csv", e)))
}

fwrite(rbind(sp[, .(feature, name, type = "protein", source = panel, bmi_label, direction, attenuation)],
             sm[, .(feature, name, type = "metabolite", source = method, bmi_label, direction, attenuation)]),
       file.path(FILTERED, "molecule_key.csv"))
if (length(not_found)) {
  nf <- rbindlist(not_found)
  fwrite(nf, file.path(FILTERED, "not_found.csv"))
  say(nrow(nf), " metabolite x exam combinations not found; see ", file.path(FILTERED, "not_found.csv"))
}
say("done: ", FILTERED)
