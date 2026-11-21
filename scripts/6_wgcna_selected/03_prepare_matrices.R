# Step 03: one analysis matrix per omics type (people x molecules) for the network population at Exam 1.
#   1. keep the people in the first outcome file (step 02); for metabolites measured by two methods keep one
#      (DEDUP_METABOLITES)
#   2. drop molecules, then people, with more than MAX_MISSING missing. Remaining gaps stay missing (not filled in).
#   3. remove Olink batch (proteins) or metabolomics project (metabolites) with limma::removeBatchEffect
#   4. drop flagged molecules/people (WGCNA goodSamplesGenes) and outlying people (connectivity Z < OUTLIER_Z)
#   5. scale every molecule to mean 0, SD 1
# Writes data/derived/wgcna/input_<omics>.rds (participant-level) and counts to summary/03_prepare_matrices.txt.

if (!exists("S6_SETUP")) source("scripts/6_wgcna_selected/00_setup.R")
start_log("03_prepare_matrices")

need(file.path(DERIVED, "traits.csv"), "02_clinical_traits.R")
pop_ids <- as.character(fread(file.path(DERIVED, "traits.csv"), select = "subject_id")$subject_id)
samples <- fread(file.path(FILTERED, "samples_E1.csv"), colClasses = list(character = c("olink_batch", "metab_project")))
samples[, subject_id := as.character(subject_id)]
say("network population: ", length(pop_ids), " people")

for (omic in OMICS) {
  f <- file.path(FILTERED, sprintf("%s_E1.csv", omic))
  need(f, "01_filter_molecules.R")
  d <- fread(f)
  setnames(d, 1, "subject_id")                      # sidno for proteins, subject_id for metabolites
  d <- d[as.character(subject_id) %in% pop_ids]
  x <- as.matrix(d[, -1])
  rownames(x) <- as.character(d$subject_id)
  say("## ", omic)
  say("people with ", omic, " in the population: ", nrow(x), "; molecules: ", ncol(x))

  if (omic == "metabolites" && DEDUP_METABOLITES) {
    sm <- fread(file.path(DATA_DIR, "selected_metabolites.csv"))[feature %in% colnames(x)]
    dup <- sm[order(p)][duplicated(name), feature]
    if (length(dup)) {
      x <- x[, setdiff(colnames(x), dup), drop = FALSE]
      say("measured by two methods, second copy left out: ", length(dup), " (", paste(sm[feature %in% dup, name], collapse = ", "), ")")
    }
  }

  x <- x[, colMeans(is.na(x)) <= MAX_MISSING, drop = FALSE]
  x <- x[rowMeans(is.na(x)) <= MAX_MISSING, , drop = FALSE]
  say("after the missingness filter (", 100 * MAX_MISSING, "%): ", nrow(x), " people, ", ncol(x), " molecules; ",
      sum(is.na(x)), " values left missing (", round(100 * mean(is.na(x)), 2), "%)")

  if (REMOVE_BATCH) {
    b <- samples[match(rownames(x), subject_id), if (omic == "proteins") olink_batch else metab_project]
    if (anyNA(b)) {
      say("no batch/project for ", sum(is.na(b)), " people (dropped)")
      x <- x[!is.na(b), , drop = FALSE]
      b <- b[!is.na(b)]
    }
    if (length(unique(b)) > 1) {
      x <- t(suppressMessages(limma::removeBatchEffect(t(x), batch = factor(b))))   # missing values stay missing
      say("removed ", if (omic == "proteins") "Olink batch" else "metabolomics project", ": ",
          paste(names(table(b)), table(b), sep = " n=", collapse = ", "))
    } else say("one batch/project only; nothing removed")
  }

  gsg <- goodSamplesGenes(x, verbose = 0)
  if (!gsg$allOK) say("goodSamplesGenes dropped ", sum(!gsg$goodSamples), " people, ", sum(!gsg$goodGenes), " molecules")
  x <- x[gsg$goodSamples, gsg$goodGenes, drop = FALSE]

  if (!is.na(OUTLIER_Z)) {
    A <- adjacency(t(x), type = "distance")          # dist() uses the values both people have
    z <- as.numeric(scale(colSums(A) - 1))
    say("outlying people (connectivity Z < ", OUTLIER_Z, "): ", sum(z < OUTLIER_Z), " dropped")
    x <- x[z >= OUTLIER_Z, , drop = FALSE]
    rm(A)
  }

  x <- scale(x)
  saveRDS(x, file.path(DERIVED, sprintf("input_%s.rds", omic)))
  say("network input: ", nrow(x), " people x ", ncol(x), " molecules")
}
