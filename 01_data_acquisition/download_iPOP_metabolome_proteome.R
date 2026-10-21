# =============================================================================
# Download iPOP (Stanford HMP / prediabetes study) plasma METABOLOMICS and
# PROTEOMICS, plus the subject and clinical data needed to analyze them.
#
# Source portal: http://hmp2-data.stanford.edu  (open-access participants)
# Citation: Zhou W, et al. Nature 569:663-671 (2019)
#
# Output (in ./iPOP_HMP):
#   raw/        original downloaded files
#   iPOP_metabolome_proteome.rds   list with cleaned, matched data
#   metabolome_log2.csv, proteome_log2.csv, sample_info.csv
#
# Base R only. Run:  Rscript download_iPOP_metabolome_proteome.R
# =============================================================================

options(timeout = 1200)   # large files, slow server

out_dir = "iPOP_HMP"
raw_dir = file.path(out_dir, "raw")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

base_url = "http://ipop_public.gbsc.os.scg.stanford.edu/HMP/"
gh_url   = "https://raw.githubusercontent.com/gmiaslab/TemporalMultiomicsDiabetes/main/data/"

files = data.frame(
  name = c("metabolome_abundance.txt",
           "iPOP_Metablolite_Annotation.xlsx",
           "proteome_abundance.txt",
           "clinical_tests.txt",
           "SubjectInfo.csv",
           "SubjectClass.csv"),
  url  = c(paste0(base_url, "metabolome_abundance/metabolome_abundance.txt"),
           paste0(base_url, "metabolome_abundance/iPOP_Metablolite_Annotation.xlsx"),
           paste0(base_url, "proteome_abundance/proteome_abundance.txt"),
           paste0(base_url, "clinical_tests/clinical_tests.txt"),
           paste0(gh_url, "SubjectInfo.csv"),     # same as portal "subject" table
           paste0(gh_url, "SubjectClass.csv")),   # control / prediabetic / diabetic
  stringsAsFactors = FALSE
)

# ---- 1. Download (skips files already present) -------------------------------
for (i in seq_len(nrow(files))) {
  dest = file.path(raw_dir, files$name[i])
  if (file.exists(dest) && file.size(dest) > 0) {
    message("Already have ", files$name[i])
    next
  }
  message("Downloading ", files$name[i], " ...")
  ok = tryCatch({
    download.file(files$url[i], dest, mode = "wb", quiet = FALSE)
    TRUE
  }, error = function(e) {
    message("  FAILED: ", conditionMessage(e))
    if (file.exists(dest)) file.remove(dest)
    FALSE
  })
  if (ok) message("  saved (", round(file.size(dest) / 1e6, 1), " MB)")
}

# ---- 2. Readers ---------------------------------------------------------------
# Some iPOP files use old Mac line endings (\r) and a UTF-8 byte-order mark.
read_ipop = function(path, sep = "\t") {
  txt = readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(txt) == 1) txt = strsplit(txt, "\r", fixed = TRUE)[[1]]
  txt = sub("^﻿", "", txt)
  txt = gsub("\r", "", txt, fixed = TRUE)
  read.table(text = txt, sep = sep, header = TRUE, quote = "\"", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}

# Splits an abundance table into sample info (text columns) and a numeric matrix
split_abundance = function(df) {
  id_col = intersect(c("SampleID", "VisitID", "sample_id", "Sample"), names(df))[1]
  if (is.na(id_col)) id_col = names(df)[1]
  is_num = vapply(df, function(v) is.numeric(v) || all(is.na(suppressWarnings(as.numeric(v))) == is.na(v)),
                  logical(1))
  info_cols = unique(c(id_col, names(df)[!is_num]))
  feat_cols = setdiff(names(df), c(info_cols, "SubjectID", "CollectionDate", "Days_Since_Start"))
  feat_cols = setdiff(feat_cols, grep("^CL[0-9]$", feat_cols, value = TRUE))
  mat = as.matrix(sapply(df[feat_cols], function(v) suppressWarnings(as.numeric(v))))
  rownames(mat) = df[[id_col]]
  info = df[, setdiff(names(df), feat_cols), drop = FALSE]
  names(info)[names(info) == id_col] = "SampleID"
  if (!"SubjectID" %in% names(info)) info$SubjectID = sub("-.*$", "", info$SampleID)
  list(info = info, mat = mat)
}

# log2 transform (skips if data already look logged), drop sparse/constant features
clean_matrix = function(mat, min_present = 0.8) {
  mat[!is.finite(mat)] = NA
  if (max(mat, na.rm = TRUE) > 100) {
    mat[mat <= 0] = NA
    mat = log2(mat)
  }
  keep = colMeans(!is.na(mat)) >= min_present &
         apply(mat, 2, function(v) isTRUE(sd(v, na.rm = TRUE) > 0))
  mat[, keep, drop = FALSE]
}

# ---- 3. Read and clean --------------------------------------------------------
need = file.path(raw_dir, c("metabolome_abundance.txt", "proteome_abundance.txt"))
if (!all(file.exists(need))) stop("Metabolome or proteome download failed; rerun the script.")

met = split_abundance(read_ipop(need[1]))
pro = split_abundance(read_ipop(need[2]))

met_mat = clean_matrix(met$mat)
pro_mat = clean_matrix(pro$mat)

subj   = read_ipop(file.path(raw_dir, "SubjectInfo.csv"),  sep = ",")
sclass = read_ipop(file.path(raw_dir, "SubjectClass.csv"), sep = ",")
names(sclass)[names(sclass) == "Class"] = "GlycemicClass"
subj = merge(subj, sclass, by = "SubjectID", all.x = TRUE)
subj$IR_IS_classification[subj$IR_IS_classification == "Unknown"] = NA

clin = NULL
if (file.exists(file.path(raw_dir, "clinical_tests.txt"))) {
  clin = read_ipop(file.path(raw_dir, "clinical_tests.txt"))
  clin$SubjectID = sub("-.*$", "", clin$VisitID)   # SubjectID column in this file is a different code
}

# ---- 4. Match samples measured on BOTH platforms -----------------------------
common = intersect(rownames(met_mat), rownames(pro_mat))
sample_info = met$info[match(common, met$info$SampleID), , drop = FALSE]
sample_info = merge(sample_info, subj, by = "SubjectID", all.x = TRUE, sort = FALSE)
sample_info = sample_info[match(common, sample_info$SampleID), ]
if (!is.null(clin)) {
  lab_cols = intersect(c("VisitID", "A1C", "GLU", "INSF", "TGL", "HDL", "LDL", "HSCRP"), names(clin))
  sample_info = merge(sample_info, clin[, lab_cols], by.x = "SampleID", by.y = "VisitID",
                      all.x = TRUE, sort = FALSE)
  sample_info = sample_info[match(common, sample_info$SampleID), ]
}
rownames(sample_info) = sample_info$SampleID

met_matched = met_mat[common, , drop = FALSE]
pro_matched = pro_mat[common, , drop = FALSE]

# ---- 5. Save ------------------------------------------------------------------
annot_path = file.path(raw_dir, "iPOP_Metablolite_Annotation.xlsx")
ipop = list(metabolome  = met_matched,
            proteome    = pro_matched,
            sample_info = sample_info,
            subject     = subj,
            metabolome_all_samples = met_mat,
            proteome_all_samples   = pro_mat,
            metabolite_annotation_file = if (file.exists(annot_path)) annot_path else NA)
saveRDS(ipop, file.path(out_dir, "iPOP_metabolome_proteome.rds"))

write.csv(data.frame(SampleID = common, met_matched, check.names = FALSE),
          file.path(out_dir, "metabolome_log2.csv"), row.names = FALSE)
write.csv(data.frame(SampleID = common, pro_matched, check.names = FALSE),
          file.path(out_dir, "proteome_log2.csv"), row.names = FALSE)
write.csv(sample_info, file.path(out_dir, "sample_info.csv"), row.names = FALSE)

# ---- 6. Summary ---------------------------------------------------------------
cat("\n================ iPOP download summary ================\n")
cat("Metabolome: ", nrow(met_mat), "samples x", ncol(met_mat), "metabolites (after cleaning)\n")
cat("Proteome:   ", nrow(pro_mat), "samples x", ncol(pro_mat), "proteins (after cleaning)\n")
cat("Samples with BOTH:", length(common), "from", length(unique(sample_info$SubjectID)), "subjects\n")
cat("\nSubjects by insulin resistance (SSPG >= 150 = IR):\n")
print(table(subj$IR_IS_classification[subj$SubjectID %in% sample_info$SubjectID], useNA = "ifany"))
cat("\nSamples per subject (median):", median(table(sample_info$SubjectID)), "\n")
cat("\nLoad later with:  ipop = readRDS('iPOP_HMP/iPOP_metabolome_proteome.rds')\n")
# Metabolite annotation (names, HMDB/KEGG IDs): read with readxl::read_excel(ipop$metabolite_annotation_file)
