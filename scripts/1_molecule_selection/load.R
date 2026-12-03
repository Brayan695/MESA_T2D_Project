# Step 1 molecule selection, data: reads the Exam 1, 5 and 6 clinical files and the omics (exactly as scripts/0_omics_data_checks/load.R
# does), then defines the molecule sets on the EDA population: proteins = the complete ones; metabolites = named, no
# internal standards, measured in all three projects.
#
# Sourced automatically by the step scripts; can also be sourced on its own.

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "1_molecule_selection")
})
if (!exists("S1_SETUP")) source(file.path(here, "setup.R"))

# ------------------------------------------------------------------ clinical data
share <- function(key, cols) fread(in_root(paste0("SHARe_Mesa", key), paste0("SHARe_Mesa", key, "_DS.txt")),
                                   na.strings = c("NA", ""), select = c("subject_id", cols))
e1 <- share("Exam1Main", c("dm031c", "dmtype1c", "site1c", "age1c", "sex1", "race1c", "bmi1c"))
e5 <- share("Exam5Main", c("dm035c", "insln5c", "ohga5c", "e15dyc"))
e6 <- share("Exam6Main", c("dm036c", "insln6c", "ohga6c", "e16dyc"))
# dm031c: 0 normal, 1 impaired fasting glucose, 2 untreated diabetes, 3 treated diabetes (2003 ADA fasting criteria)
e1[, population := fifelse(dm031c %in% 0:1, "discovery",
                           fifelse(dm031c %in% 2:3 & (is.na(dmtype1c) | dmtype1c != 1), "application", "other"))]

# ------------------------------------------------------------------ omics
odir <- file.path(root, "Proteomics_Olink_3K_SIDNO_All_20251210")
ol <- fread(file.path(odir, "MESA_TOPMed_Protein_Clean_All_SIDNO_2025-11-11.csv"), na.strings = c("NA", ""))[Exam == 1]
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
  idcol <- intersect(c("Compound_ID_X01", "MRM_Transition"), names(fi))[1]   # compound ID used to match later exams
  cid <- if (is.na(idcol)) rep("", nrow(fi)) else trimws(fcoalesce(as.character(fi[[idcol]]), ""))
  x <- t(as.matrix(raw[, scols, with = FALSE]))
  storage.mode(x) <- "double"
  rownames(x) <- si$subject_id[match(scols, si$TOM_ID)]
  colnames(x) <- paste0(m, "_", seq_len(nrow(fi)))
  metab[[m]] <- x
  info[[m]] <- data.table(feature = colnames(x), method = m, name = nm, compound_id = cid, hmdb_id = dbid,
                          istd = grepl("[iSTD]", nm, fixed = TRUE) | grepl("internal standard", dbid, ignore.case = TRUE))
  sinfo[[m]] <- si
}
info <- rbindlist(info)

# ------------------------------------------------------------------ molecule sets, defined on the EDA population
ids_all <- ol$sidno
for (m in METHODS) ids_all <- intersect(ids_all, sinfo[[m]]$subject_id)
ids_all <- sort(intersect(ids_all, e1[population %in% c("discovery", "application"), subject_id]))
P_all <- as.matrix(ol[match(ids_all, sidno), prot_cols, with = FALSE])
X_all <- do.call(cbind, lapply(METHODS, function(m) metab[[m]][match(ids_all, rownames(metab[[m]])), , drop = FALSE]))
proj_all <- sinfo$HILIC_Pos$Project[match(ids_all, sinfo$HILIC_Pos$subject_id)]
prot_keep <- prot_cols[colSums(is.na(P_all)) == 0]
meas <- sapply(sort(unique(proj_all)), function(pj) colSums(!is.na(X_all[proj_all == pj, , drop = FALSE])) > 0)
info[, in_all := rowSums(meas) == ncol(meas)]
metab_keep <- info[name != "" & !istd & in_all, feature]

open_summary("0_overview")
say("# Step 1: molecule selection by pooled logistic regression")
say(sprintf("molecule sets (defined on the %d people with both omics): proteins complete %d; metabolites named, no internal standards, in all three projects %d",
            length(ids_all), length(prot_keep), length(metab_keep)))
close_summary()
S1_LOADED <- TRUE
