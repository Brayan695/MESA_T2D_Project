# Step 02: clinical outcomes from the CSVs made by scripts/1_metadata (TRAIT_FILES in 00_setup.R).
# Each file's columns are prefixed with its label (E1, E5, E6, Y2022) and the files are joined by SHARE ID NUMBER.
# The people in the first file are the network population (diabetes at Exam 1 with the default files).
#   - every outcome is read as a number (the MESA codes); text that is not a number becomes missing
#   - outcomes matching LOG2_TRAITS are log2-transformed (none by default: values as measured)
#   - outcomes matching DROP_TRAITS, with fewer than MIN_TRAIT_N people, or with one value only are left out
#   - an outcome with exactly two values is treated as yes/no, anything else as continuous
# Writes:
#   data/derived/wgcna/traits.csv                one row per person (participant-level, not in git)
#   output/wgcna_selected/tables/trait_definitions.csv    one row per outcome: file, column, type, n, range (counts only)

if (!exists("S6_SETUP")) source("scripts/6_wgcna_selected/00_setup.R")
start_log("02_clinical_traits")

read_outcomes <- function(label, file) {
  f <- file.path(OUTCOMES, file)
  need(f, "scripts/1_metadata (the outcome CSVs)")
  d <- fread(f, check.names = FALSE)
  id <- grep("^SHARE[ _.]ID[ _.]NUMBER$", names(d), value = TRUE, ignore.case = TRUE)
  if (length(id) != 1) stop("no SHARE ID NUMBER column in ", file)
  setnames(d, id, "subject_id")
  d <- d[!duplicated(subject_id)]
  cols <- setdiff(names(d), "subject_id")
  setnames(d, cols, paste(label, cols))
  say(label, ": ", file, " - ", nrow(d), " people, ", length(cols), " columns")
  d
}
parts <- Map(read_outcomes, names(TRAIT_FILES), TRAIT_FILES)
pop_ids <- parts[[1]]$subject_id
tr <- Reduce(function(a, b) merge(a, b, by = "subject_id", all.x = TRUE), parts)[subject_id %in% pop_ids]
say("network population (people in ", TRAIT_FILES[[1]], "): ", length(pop_ids))

cols <- setdiff(names(tr), "subject_id")
defs <- rbindlist(lapply(cols, function(v) {
  x <- suppressWarnings(as.numeric(tr[[v]]))
  u <- unique(x[!is.na(x)])
  data.table(trait = v, file = TRAIT_FILES[[sub(" .*", "", v)]], column = sub("^\\S+ ", "", v),
             n = sum(!is.na(x)), n_values = length(u),
             min = if (length(u)) min(u) else NA_real_, max = if (length(u)) max(u) else NA_real_)
}))
defs[, type := fifelse(n_values == 2, "binary", "continuous")]
defs[, log2 := type == "continuous" & grepl(LOG2_TRAITS, column, ignore.case = TRUE) & nzchar(LOG2_TRAITS)]
defs[, keep := n >= MIN_TRAIT_N & n_values >= 2 & !(nzchar(DROP_TRAITS) & grepl(DROP_TRAITS, trait, ignore.case = TRUE))]

for (v in cols) {
  x <- suppressWarnings(as.numeric(tr[[v]]))
  if (defs[trait == v, log2]) { x[!is.na(x) & x <= 0] <- NA; x <- log2(x) }
  set(tr, j = v, value = x)
}
dropped <- defs[keep == FALSE, trait]
if (length(dropped)) say("left out (too few people, one value, or DROP_TRAITS): ", paste(dropped, collapse = "; "))
say("binary outcomes with values other than 0/1 (check the coding): ",
    paste(defs[keep & type == "binary" & !(min == 0 & max == 1), trait], collapse = "; "))
say("outcomes used: ", sum(defs$keep), " (", sum(defs$keep & defs$type == "binary"), " yes/no, ",
    sum(defs$keep & defs$type == "continuous"), " continuous; log2: ",
    if (any(defs$keep & defs$log2)) paste(defs[keep & log2 == TRUE, trait], collapse = "; ") else "none, values as measured", ")")

fwrite(tr[, c("subject_id", defs[keep == TRUE, trait]), with = FALSE], file.path(DERIVED, "traits.csv"))
save_table(defs, "trait_definitions")
