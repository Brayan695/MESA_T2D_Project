#----------------------------------------------------
# Reading
#----------------------------------------------------

# Read a data dictionary (.xls or .xlsx)
read_mesa_labels = function(path) {
  readxl::read_excel(path)
}

# Read a tab-separated MESA data file
read_mesa_data = function(path) {
  readr::read_tsv(path, show_col_types = FALSE)
}

#----------------------------------------------------
# Rename columns: variable name -> variable description
# key_col is the dictionary column that matches the data's column names
#----------------------------------------------------

rename_with_labels = function(data, labels, key_col = "VARNAME", desc_col = "VARDESC") {
  matched = match(colnames(data), labels[[key_col]])
  colnames(data) = labels[[desc_col]][matched]
  data
}

#----------------------------------------------------
# Outcome column lists
#----------------------------------------------------

exam1_columns = function() {
  c("SHARE ID NUMBER", "BIOLOGICAL SEX", "AGE", "AGE CATEGORIES",
    "KIDNEY DISEASE: SELF-REPORT", "BODY MASS INDEX (KG)/(M^2)",
    "BODY MASS INDEX, WHO CATEGORIES", "RHEUMATIC HEART DISEASE: SELF-REPORT")
}

exam5_columns = function() {
  c("SHARE ID NUMBER", "GENDER", "AGE AT EXAM 5", "AGE CATEGORIES EXAM 5",
    "KIDNEY DISEASE", "BODY MASS INDEX (KG/M^2)", "BODY MASS INDEX, WHO CATEGORIES",
    "FASTING GLUCOSE (MG/DL)", "SERUM HEMOGLOBIN A1C", "SERUM INSULIN (MU/L)")
}

exam6_columns = function() {
  c("SHARE ID NUMBER", "BIOLOGICAL SEX", "AGE AT EXAM 6", "AGE CATEGORIES EXAM 6",
    "DOCTOR EVER TOLD PPT THEY HAVE: KIDNEY DISEASE", "BODY MASS INDEX (kg/m^2)",
    "BODY MASS INDEX, WHO CATEGORIES", "FASTING GLUCOSE (mg/dl)", "SERUM HEMOGLOBIN A1C",
    "SERUM INSULIN (mU/L)", "FASTING SAMPLE (FASTING DURATION 8 HOURS OR MORE)")
}

events_columns = function() {
  c("SHARE ID NUMBER", "DEATH", "STROKE", "CORONARY HEART DISEASE (CHD), HARD",
    "CORONARY HEART DISEASE (CHD), ALL", "CARDIOVASCULAR DISEASE (CVD), HARD",
    "CARDIOVASCULAR DISEASE (CVD), ALL", "CORONARY REVASCULARIZATION",
    "CONGESTIVE HEART FAILURE (CHF)")
}

#----------------------------------------------------
# Extract outcomes
#----------------------------------------------------

select_outcomes = function(data, columns) {
  data[, columns]
}

#----------------------------------------------------
# Save
# Returns the path so the target can use format = "file"
#----------------------------------------------------

write_outcomes = function(data, path) {
  write.csv(data, path)
  path
}

#----------------------------------------------------
# One-step wrapper: read -> rename -> select
#----------------------------------------------------

process_mesa_exam = function(data_path, labels_path, columns, key_col = "VARNAME") {
  data   = read_mesa_data(data_path)
  labels = read_mesa_labels(labels_path)
  data   = rename_with_labels(data, labels, key_col = key_col)
  select_outcomes(data, columns)
}

