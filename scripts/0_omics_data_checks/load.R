# Multi-omics EDA, data: reads the Exam 1 clinical file, the Olink proteins and the four LC-MS metabolomics methods,
# then defines the EDA population, the covariates and the molecule sets that every section uses.
#
# People: both omics at Exam 1, and either no diabetes at Exam 1 (discovery) or T2D at Exam 1 with type 1 excluded
# (application). Molecule sets: proteins = the complete ones; metabolites = named, no internal standards, measured in
# all three projects (the working set); PCA set = working set with < 20% missing.
#
# Sourced automatically by each section script; can also be sourced on its own.

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "0_omics_data_checks")
})
if (!exists("EDA_SETUP")) source(file.path(here, "setup.R"))

# ------------------------------------------------------------------ raw files
e1 <- fread(in_root("SHARe_MesaExam1Main", "SHARe_MesaExam1Main_DS.txt"), na.strings = c("NA", ""),
            select = c("subject_id", "dm031c", "dmtype1c", "site1c", "age1c", "sex1", "race1c"))
e1[, population := fifelse(dm031c %in% 0:1, "discovery",
                           fifelse(dm031c %in% 2:3 & (is.na(dmtype1c) | dmtype1c != 1), "application", "other"))]

odir <- file.path(root, "Proteomics_Olink_3K_SIDNO_All_20251210")
ol <- fread(file.path(odir, "MESA_TOPMed_Protein_Clean_All_SIDNO_2025-11-11.csv"), na.strings = c("NA", ""))[Exam == 1]
stopifnot(!anyDuplicated(ol$sidno))
assays <- fread(file.path(odir, "MESA_TOPMed_Protein_Mapping_2025-11-11.csv"))
prot_cols <- setdiff(names(ol), c("sidno", "SampleID", "Exam", "Batch"))

metab <- list()
info <- list()
sinfo <- list()
for (m in METHODS) {
  d <- in_root("MesaMetabolomics_PilotX01_Exam1", paste0("MesaMetabolomics_PilotX01_", m, "_E1"))
  si <- fread(Sys.glob(file.path(d, "*SampleInfo*")), colClasses = list(character = "TOM_ID"))
  f <- Sys.glob(file.path(d, "*_Data_*"))
  scols <- intersect(names(fread(f, nrows = 0)), si$TOM_ID)    # sample columns are TOM_IDs
  # read peak areas as doubles: values above 2^31 otherwise come in as integer64 and are corrupted by as.matrix()
  raw <- fread(f, na.strings = c("NA", ""), colClasses = list(numeric = scols))
  fi <- raw[, setdiff(names(raw), scols), with = FALSE]
  nm <- trimws(fcoalesce(as.character(fi$Metabolite), ""))
  dbid <- fcoalesce(as.character(if ("HMDB_ID" %in% names(fi)) fi$HMDB_ID else fi$DB_ID), "")
  x <- t(as.matrix(raw[, scols, with = FALSE]))
  storage.mode(x) <- "double"
  rownames(x) <- si$subject_id[match(scols, si$TOM_ID)]
  colnames(x) <- paste0(m, "_", seq_len(nrow(fi)))
  metab[[m]] <- x
  info[[m]] <- data.table(feature = colnames(x), method = m, name = nm,
                          istd = grepl("[iSTD]", nm, fixed = TRUE) | grepl("internal standard", dbid, ignore.case = TRUE))
  si[, Date_injected := as.Date(Date_injected, format = "%m/%d/%Y")]
  si[, Injection_order := as.numeric(sub("^P", "", as.character(Injection_order)))]   # pilot samples are "P0004" etc.
  sinfo[[m]] <- si
}
info <- rbindlist(info)
info[, named := name != ""]

# ------------------------------------------------------------------ people and covariates
ids <- ol$sidno
for (m in METHODS) ids <- intersect(ids, sinfo[[m]]$subject_id)
ids <- sort(intersect(ids, e1[population %in% c("discovery", "application"), subject_id]))
n <- length(ids)
cv <- e1[match(ids, subject_id)]
pop <- cv$population
batch <- ol$Batch[match(ids, ol$sidno)]
P <- as.matrix(ol[match(ids, sidno), prot_cols, with = FALSE])
rm(ol)
invisible(gc())
X <- do.call(cbind, lapply(METHODS, function(m) metab[[m]][match(ids, rownames(metab[[m]])), , drop = FALSE]))
rownames(X) <- ids
proj <- sinfo$HILIC_Pos$Project[match(ids, sinfo$HILIC_Pos$subject_id)]
site <- unname(SITE[as.character(cv$site1c)])
race <- unname(RACE[as.character(cv$race1c)])
sex <- c("female", "male")[cv$sex1 + 1]
age <- cv$age1c
no_amide <- rowSums(!is.na(X[, info[method == "Amide_Neg", feature]])) == 0

# ------------------------------------------------------------------ molecule sets
# proteins
pmiss <- colMeans(is.na(P))
meas_b <- sapply(split(seq_len(n), batch), function(r) colSums(!is.na(P[r, , drop = FALSE])) > 0)   # protein x batch
b1only <- meas_b[, "Batch 1"] & rowSums(meas_b[, colnames(meas_b) != "Batch 1", drop = FALSE]) == 0
panel <- assays$Panel[match(colnames(P), assays$OlinkID)]
Pc <- P[, pmiss == 0]                                     # the complete proteins (used in sections 3 and 4)
# metabolites
use <- info[named & !istd, feature]                       # named, no internal standards
fm <- info[match(use, feature)]
Xu <- X[, use]
by_proj <- split(seq_len(n), proj)
meas <- sapply(by_proj, function(r) colSums(!is.na(Xu[r, , drop = FALSE])) > 0)   # metabolite x project
mall <- colMeans(is.na(Xu))
mproj <- sapply(by_proj, function(r) colMeans(is.na(Xu[r, , drop = FALSE])))
in_all <- rowSums(meas) == ncol(meas)
keep <- in_all                # working set: named, no internal standards, measured in all three projects
pca_set <- keep & mall < 0.2  # section 4 fills missing values with the median; a metabolite with many missing values would be mostly filled
Xk <- Xu[, keep]              # working set, raw peak areas
Lk <- Xk
Lk[which(Lk <= 0)] <- NA
Lk <- log2(Lk)                # log2, the same scale as NPX; skewness, standardized PCA and Spearman do not depend on the base

open_summary("0_overview")
say("# Multi-omics EDA, Exam 1")
say(sprintf("people with both omics, in the discovery or application population: %d (%d discovery, %d application)",
            n, sum(pop == "discovery"), sum(pop == "application")))
say(sprintf("of these, in the Amide_Neg sample file but with no Amide_Neg data: %d (kept; their Amide_Neg values are missing)",
            sum(no_amide)))
say(sprintf("molecule sets: proteins complete %d of %d; metabolite working set %d (named, no internal standards, in all three projects), of which %d with < 20%% missing for the PCA",
            ncol(Pc), ncol(P), sum(keep), sum(pca_set)))
close_summary()
EDA_LOADED <- TRUE
