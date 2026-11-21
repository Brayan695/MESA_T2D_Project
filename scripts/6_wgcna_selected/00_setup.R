# WGCNA on the Step 1 selected molecules, related to the clinical outcomes in output/patient_outcomes/: shared setup.
# Every step sources this file. Run from the project folder (open MESA_T2D_Project.Rproj, or cd there first).
#
#   whole pipeline:  Rscript scripts/6_wgcna_selected/run_all.R
#   one step:        Rscript scripts/6_wgcna_selected/05_module_traits.R   (each step reads what the earlier steps saved)
#
# Settings are all in this file. Participant-level files go to data/ (not in git); results to output/wgcna_selected/.
# Missing values are never filled in: correlations use the pairs available, and module scores average the molecules
# each person has.

suppressPackageStartupMessages({
  library(data.table)
  library(WGCNA)
  library(ggplot2)
})
options(stringsAsFactors = FALSE, width = 200)
invisible(enableWGCNAThreads(nThreads = max(1, parallel::detectCores() - 2)))

# ---------------------------------------------------------------- paths
PIPE     <- "scripts/6_wgcna_selected"
DATA_DIR <- Sys.getenv("MESA_DATA_DIR", "data")                          # MESA files + selected_*.csv
FILTERED <- file.path(DATA_DIR, "filtered")                              # step 01 output
DERIVED  <- file.path(DATA_DIR, "derived", "wgcna")                      # participant-level intermediates
OUTCOMES <- Sys.getenv("MESA_OUTCOMES_DIR", file.path("output", "patient_outcomes"))   # the clinical outcome CSVs
OUT      <- Sys.getenv("MESA_OUT_DIR", file.path("output", "wgcna_selected"))     # per-module / per-molecule results only
if (!dir.exists(DATA_DIR)) stop("data folder '", DATA_DIR, "' not found. Run from the project folder.")

# ---------------------------------------------------------------- settings
SEED <- 2026
EXAMS <- c(1, 5, 6)              # exams filtered in step 01; the networks use Exam 1 molecules
METHODS <- c("HILIC_Pos", "Amide_Neg", "C8_Pos", "C18_Neg")
OMICS <- c("proteins", "metabolites")

# step 02: clinical outcomes (made by scripts/1_metadata). The people in the first file are the network population:
# the 746 with T2D at Exam 1 and molecular samples. Only Exam 1 traits and events through 2022 are used.
TRAIT_FILES <- c(E1   = "Exam_1_Patient_Outcomes_T2D_Only.csv",
                 Y2022 = "Thru_Year_2022_Patient_Outcomes_T2D_Only.csv")
LOG2_TRAITS <- ""   # regex of continuous outcomes to log2-transform; "" = values as measured (bicor down-weights extremes)
# matched against "<file label> <column>": follow-up times, the sample-quality flag, how diabetes was found, the
# type 1 flag (not outcomes), and the repeat copies of sex
# the Exam 1 file repeats the 2022 events, so they are taken once, from the 2022 file
DROP_TRAITS <- "DAYS TO|FASTING SAMPLE|IDENTIFIED BY|TYPE 1 DIABETES FLAG|^E1 (MYOCARDIAL|CORONARY|CONGESTIVE|STROKE|DEATH)"

# step 03: preparation
MAX_MISSING  <- 0.20   # drop molecules, then people, with more than this share missing (nothing is filled in)
REMOVE_BATCH <- TRUE   # remove Olink batch (proteins) and metabolomics project (metabolites) with limma
OUTLIER_Z    <- -3     # drop people whose standardized network connectivity is below this; NA to skip
DEDUP_METABOLITES <- TRUE   # a metabolite measured by two methods enters once (the one with the smaller Step 1 p)

# step 04: networks
NETWORK_TYPE     <- "signed"   # "signed": a module's molecules rise and fall together; "unsigned" as in the experiments
MAX_P_OUTLIERS   <- 0.05       # bicor robustness
POWERS           <- c(1:10, seq(12, 30, by = 2))
R2_TARGET        <- 0.80       # scale-free fit wanted when picking the soft power
SOFT_POWER       <- c(proteins = NA, metabolites = NA)   # NA = pick automatically; a number overrides
MIN_MODULE_SIZE  <- 10
DEEP_SPLIT       <- 2
MERGE_CUT_HEIGHT <- 0.25       # merge modules whose scores correlate above 0.75
MIN_SCORE_SHARE  <- 0.5        # a person gets a module score only with at least this share of its molecules measured

# step 05: module-trait associations
MIN_TRAIT_N <- 20              # traits with fewer people (or a binary group under 10) are skipped
FDR_CUT     <- 0.05

# step 07: network figures
EDGE_SHARE  <- 0.03            # draw the strongest 3% of links (plus each molecule's strongest link)
LABEL_HUBS  <- 3               # name the most connected molecules of each group

# Modules are named by number, not by WGCNA colour (colour alone is hard to read and to refer to in the text):
# P1, P2, ... (proteins) and M1, M2, ... (metabolites), numbered from the largest; P0 / M0 = unassigned (WGCNA grey).
PREFIX <- c(proteins = "P", metabolites = "M")
unassigned <- function(omic) paste0(PREFIX[[omic]], "0")
# colour-blind-safe palette (Okabe-Ito) and point shapes, so a module can be told apart without colour
MODULE_PAL    <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000")
MODULE_SHAPES <- c(21, 22, 24, 23, 25)
module_pal    <- function(ids) setNames(rep_len(MODULE_PAL, length(ids)), ids)
module_shapes <- function(ids) setNames(rep_len(MODULE_SHAPES, length(ids)), ids)
MOLECULE_LABEL_CEX <- 0.35     # size of molecule names under the dendrogram

# ---------------------------------------------------------------- helpers
for (d in c(FILTERED, DERIVED, file.path(OUT, c("tables", "figures", "summary"))))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

log_file <- NULL
start_log <- function(name) {
  log_file <<- file.path(OUT, "summary", paste0(name, ".txt"))
  cat("", file = log_file)
}
say <- function(...) {
  msg <- paste0(...)
  message(msg)
  if (!is.null(log_file)) cat(msg, "\n", file = log_file, append = TRUE, sep = "")
}
need <- function(path, step) if (!file.exists(path)) stop(path, " not found; run ", step, " first")
save_table <- function(x, name) fwrite(x, file.path(OUT, "tables", paste0(name, ".csv")))
save_plot <- function(p, name, w, h) ggsave(file.path(OUT, "figures", paste0(name, ".png")), p, width = w, height = h,
                                            dpi = 200, bg = "white")
find1 <- function(dir, pattern) {
  f <- list.files(dir, pattern = pattern, full.names = TRUE)
  if (length(f) != 1) stop("expected one file matching '", pattern, "' in ", dir, ", found ", length(f))
  f
}
first_per_person <- function(dt, id) {
  n_dup <- sum(duplicated(dt[[id]]))
  if (n_dup) say("  ", n_dup, " repeat samples dropped (first kept)")
  dt[!duplicated(dt[[id]])]
}
# module score: average of the module's scaled molecules over those a person has (no filling in);
# missing when fewer than MIN_SCORE_SHARE of the module's molecules are measured
module_scores <- function(x, colors) {
  mods <- sort(unique(colors))
  s <- sapply(mods, function(m) {
    xm <- x[, colors == m, drop = FALSE]
    v <- rowMeans(xm, na.rm = TRUE)
    v[rowMeans(!is.na(xm)) < MIN_SCORE_SHARE] <- NA
    v
  })
  matrix(s, nrow = nrow(x), dimnames = list(rownames(x), mods))
}
# short, readable trait labels for figures, e.g. "E1 SEX (0 = FEMALE, 1 = MALE)" -> "Male sex (Exam 1)";
# the full MESA name, timing, coding and n go to tables/trait_key.csv (step 05)
trait_short <- function(v) {
  ex  <- sub(" .*", "", v)
  col <- toupper(sub("^\\S+ ", "", v))
  what <- fcase(grepl("^SEX", col), "Male sex",
                grepl("^AGE", col), "Age",
                grepl("^BMI|BODY MASS", col), "BMI",
                grepl("GLUCOSE", col), "Glucose",
                grepl("INSULIN", col), "Insulin",
                grepl("HBA1C", col), "HbA1c",
                grepl("KIDNEY", col), "Kidney disease",
                grepl("^DIABETES", col), "Diabetes",
                grepl("MYOCARDIAL", col), "Heart attack",
                grepl("CORONARY HEART DISEASE \\(HARD", col), "Hard coronary heart disease",
                grepl("CORONARY HEART DISEASE", col), "Coronary heart disease",
                grepl("HEART FAILURE", col), "Heart failure",
                grepl("STROKE", col), "Stroke",
                grepl("DEATH", col), "Death",
                default = tools::toTitleCase(tolower(col)))
  when <- c(E1 = "Exam 1", E5 = "Exam 5", E6 = "Exam 6", Y2022 = "by 2022")[ex]
  paste0(what, " (", ifelse(is.na(when), ex, when), ")")
}
S6_SETUP <- TRUE
