# Exam 1 clinical EDA

library(ggplot2)

safe_percent <- function(count, denominator) {
  percentage <- 100 * count / denominator
  denominator <- rep_len(denominator, length(percentage))
  percentage[is.na(denominator) | denominator <= 0] <- NA_real_
  return(percentage)
}

data_dir <- "/Users/mugeng/Desktop/Study/MSTAT/Code/STAT 555"
data_file <- file.path(data_dir, "SHARe_MesaExam1Main_DS.txt")
output_dir <- file.path(data_dir, "Exam_1_T2D_746_Full_EDA_Results")

columns <- c(
  ID = "subject_id",
  Sex = "sex1",
  Race = "race1c",
  Site = "site1c",
  Age = "age1c",
  Diabetes_Status = "dm031c",
  Diabetes_Type = "dmtype1c",
  Self_Reported_Diabetes = "diabet1",
  Diabetes_Meds_History = "diabhx1",
  Medication_Type_History = "dbhxtyp1",
  Pregnancy_Only_Diabetes = "dbpreg1",
  Diabetes_Meds_Assay = "diabins1",
  Insulin_Use = "insln1c",
  Oral_Drug_Use = "ohga1c",
  Smoking = "cig1c",
  BMI = "bmi1c",
  Kidney_Disease = "kdnydis1",
  Waist = "waistcm1",
  SBP = "sbp1c",
  DBP = "dbp1c",
  Glucose = "glucos1c",
  Insulin = "inslnr1t",
  HOMA_IR = "homair1c",
  Insulin_Missing_Flag = "insul1m",
  Triglycerides = "trig1",
  HDL = "hdl1",
  LDL = "ldl1",
  Cholesterol = "chol1",
  Creatinine = "creatin1t",
  eGFR = "egfrnrbcr1t",
  UACR = "ualbcre1"
)

header_data <- read.delim(
  data_file,
  nrows = 0,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = "",
  fileEncoding = "UTF-8-BOM"
)
header <- names(header_data)
column_types <- rep("NULL", length(header))
column_types[header %in% unname(columns)] <- "character"

raw <- read.delim(
  data_file,
  sep = "\t",
  colClasses = column_types,
  check.names = FALSE,
  quote = "",
  comment.char = "",
  na.strings = c("", "NA"),
  strip.white = TRUE,
  fill = FALSE,
  fileEncoding = "UTF-8-BOM"
)
raw <- raw[, unname(columns), drop = FALSE]
names(raw) <- names(columns)

for (variable in names(raw)) {
  values <- trimws(raw[[variable]])
  values[values == ""] <- NA_character_
  raw[[variable]] <- values
}

# Use the verified Exam 1 T2D cohort for this analysis.
cohort_ids <- read.csv(
  file.path(data_dir, "Exam_1_T2D_Cohort_SHARE_IDs.csv"),
  colClasses = "character"
)
baseline_ids <- unique(trimws(cohort_ids$subject_id))

raw <- raw[raw$ID %in% baseline_ids, , drop = FALSE]

label_category <- function(values, labels) {
  matched_codes <- match(values, names(labels))
  result <- unname(labels[matched_codes])
  result[!is.na(values) & is.na(result)] <- "Unrecognized"
  result[is.na(values)] <- "Missing"
  
  result <- factor(
    result,
    levels = c(unname(labels), "Missing", "Unrecognized")
  )
  return(result)
}

yes_no <- c("0" = "No", "1" = "Yes")
yes_no_unknown <- c(yes_no, "9" = "Don't know")

category_codes <- list(
  Kidney_Disease = yes_no_unknown,
  Sex = c("0" = "Female", "1" = "Male"),
  Race = c(
    "1" = "White",
    "2" = "Chinese",
    "3" = "Black",
    "4" = "Hispanic/Latino"
  ),
  Site = c(
    "3" = "WFU",
    "4" = "COL",
    "5" = "JHU",
    "6" = "UMN",
    "7" = "NWU",
    "8" = "UCLA"
  ),
  Diabetes_Status = c(
    "0" = "Normal",
    "1" = "IFG",
    "2" = "Untreated diabetes",
    "3" = "Treated diabetes"
  ),
  Diabetes_Type = c("1" = "Type 1", "2" = "Type 2"),
  Self_Reported_Diabetes = yes_no_unknown,
  Diabetes_Meds_History = yes_no,
  Medication_Type_History = c("1" = "Insulin", "2" = "Pills"),
  Pregnancy_Only_Diabetes = yes_no_unknown,
  Diabetes_Meds_Assay = c(yes_no, "9" = "Unknown"),
  Insulin_Use = yes_no,
  Oral_Drug_Use = yes_no,
  Smoking = c("0" = "Never", "1" = "Former", "2" = "Current"),
  Insulin_Missing_Flag = c("-333" = "Below measurement limit")
)

numeric_vars <- setdiff(names(raw), c("ID", names(category_codes)))
data <- raw

for (variable in names(category_codes)) {
  data[[variable]] <- label_category(raw[[variable]], category_codes[[variable]])
}

numeric_audit <- data.frame()
positive_variables <- c("Age", "BMI", "Waist", "SBP", "DBP", "Glucose", "Creatinine")

for (variable in numeric_vars) {
  values <- suppressWarnings(as.numeric(raw[[variable]]))
  conversion_invalid <- !is.na(raw[[variable]]) & !is.finite(values)
  range_invalid <- is.finite(values) & values < 0
  
  if (variable %in% positive_variables) {
    range_invalid <- range_invalid | (is.finite(values) & values == 0)
  }
  
  audit_row <- data.frame(
    variable = variable,
    conversion_or_nonfinite = sum(conversion_invalid),
    domain_invalid = sum(range_invalid)
  )
  numeric_audit <- rbind(numeric_audit, audit_row)
  
  invalid_values <- conversion_invalid | range_invalid | !is.finite(values)
  values[invalid_values] <- NA_real_
  data[[variable]] <- values
}

diabetes_status <- raw$Diabetes_Status
diabetes_type <- raw$Diabetes_Type
analysis_group <- rep("Unclassified", nrow(data))

normal_rows <- diabetes_status %in% "0" & is.na(diabetes_type)
ifg_rows <- diabetes_status %in% "1" & is.na(diabetes_type)
diabetes_rows <- diabetes_status %in% c("2", "3")
type2_rows <- diabetes_rows & diabetes_type %in% "2"
type1_rows <- diabetes_rows & diabetes_type %in% "1"
missing_type_rows <- diabetes_rows & is.na(diabetes_type)
discordant_rows <- diabetes_status %in% c("0", "1") &
  diabetes_type %in% c("1", "2")

analysis_group[normal_rows] <- "Normal"
analysis_group[ifg_rows] <- "IFG"
analysis_group[type2_rows] <- "Type 2 diabetes"
analysis_group[type1_rows] <- "Type 1 diabetes"
analysis_group[missing_type_rows] <- "Diabetes, type missing"
analysis_group[discordant_rows] <- "Discordant status/type"

data$Analysis_Group <- factor(
  analysis_group,
  levels = c(
    "Normal", "IFG", "Type 2 diabetes", "Type 1 diabetes",
    "Diabetes, type missing", "Discordant status/type", "Unclassified"
  )
)

age_band_labels <- c("<55", "55-64", "65-74", "75+")
data$Age_Band <- cut(
  data$Age,
  breaks = c(-Inf, 55, 65, 75, Inf),
  labels = age_band_labels,
  right = FALSE
)
data$Age_Band <- label_category(
  as.character(data$Age_Band),
  setNames(age_band_labels, age_band_labels)
)

quality <- data.frame(
  variable = names(raw),
  source_column = unname(columns),
  missing = colSums(is.na(raw)),
  unknown = 0L,
  invalid = 0L,
  row.names = NULL
)

for (row_number in seq_len(nrow(quality))) {
  variable <- quality$variable[row_number]
  
  if (variable %in% names(category_codes)) {
    quality$unknown[row_number] <- sum(data[[variable]] %in% c("Don't know", "Unknown"))
    quality$invalid[row_number] <- sum(data[[variable]] == "Unrecognized")
  }
  
  if (variable %in% numeric_vars) {
    invalid_values <- !is.na(raw[[variable]]) & is.na(data[[variable]])
    quality$invalid[row_number] <- sum(invalid_values)
  }
}

quality$missing_percent <- 100 * quality$missing / nrow(data)
quality$unknown_percent <- 100 * quality$unknown / nrow(data)
quality$invalid_percent <- 100 * quality$invalid / nrow(data)

ids <- raw$ID[!is.na(raw$ID)]
repeated_ids <- duplicated(ids) | duplicated(ids, fromLast = TRUE)

overview <- data.frame(
  metric = c(
    "Total records",
    "Unique nonmissing IDs",
    "Records with missing ID",
    "Records with repeated ID",
    "Extra repeated ID records",
    "Repeated rows across selected variables",
    "Diabetes with missing subtype",
    "Discordant diabetes status and type",
    "SBP below DBP (flagged; retained)",
    "Age outside 45-84 (flagged; retained)",
    "Insulin below-limit flags (not automatically linked to recoded assay)"
  ),
  value = c(
    nrow(data),
    length(unique(ids)),
    sum(is.na(raw$ID)),
    sum(repeated_ids),
    sum(duplicated(ids)),
    sum(duplicated(raw)),
    sum(analysis_group == "Diabetes, type missing"),
    sum(analysis_group == "Discordant status/type"),
    sum(data$SBP < data$DBP, na.rm = TRUE),
    sum(data$Age < 45 | data$Age > 84, na.rm = TRUE),
    sum(raw$Insulin_Missing_Flag %in% "-333")
  )
)

exam_label <- "Exam 1 T2D cohort"

data$Age_Group <- cut(
  data$Age,
  breaks = c(-Inf, 55, 65, 75, 85, Inf),
  labels = c("<55", "55-64", "65-74", "75-84", "85+"),
  right = FALSE
)
age_group <- as.character(data$Age_Group)
age_group[is.na(age_group)] <- "Missing"
data$Age_Group <- factor(
  age_group,
  levels = c("<55", "55-64", "65-74", "75-84", "85+", "Missing")
)

main_group <- "Diabetes_Status"
group_levels <- c("Normal", "IFG", "Untreated diabetes", "Treated diabetes")
data$Analysis_Stratum <- data[[main_group]]
category_vars <- unique(c(names(category_codes), "Age_Group"))
strata_vars <- c("Sex", "Race", "Age_Group", "Smoking")
outcome_vars <- c("Diabetes_Status", "Kidney_Disease")
outcome_known <- list(
  Diabetes_Status = group_levels,
  Kidney_Disease = c("No", "Yes")
)
outcome_positive <- list(
  Diabetes_Status = c("Untreated diabetes", "Treated diabetes"),
  Kidney_Disease = "Yes"
)
group_colors <- c(
  "Normal" = "#0072B2",
  "IFG" = "#E69F00",
  "Untreated diabetes" = "#D55E00",
  "Treated diabetes" = "#009E73"
)

association_data <- data
correlation_vars <- c(
  "Glucose", "Insulin", "BMI", "Waist", "Triglycerides",
  "HDL", "SBP", "DBP", "UACR"
)
selected_pairs <- list(
  c("BMI", "Glucose"),
  c("Waist", "Glucose"),
  c("Glucose", "Insulin"),
  c("Triglycerides", "HDL"),
  c("UACR", "Glucose")
)
binary_correlations <- FALSE

dataset_overview <- overview
quality_details <- quality

quality <- data.frame(
  variable = names(raw),
  missing = colSums(is.na(raw)),
  unknown = 0L,
  invalid = 0L,
  row.names = NULL
)

unknown_labels <- c(
  "Unknown", "Don't know", "Unsure", "Unknown stroke type",
  "Unknown: no death certificate", "Pending adjudication"
)

for (row_number in seq_len(nrow(quality))) {
  variable <- quality$variable[row_number]
  
  if (variable %in% category_vars) {
    quality$unknown[row_number] <- sum(data[[variable]] %in% unknown_labels)
    quality$invalid[row_number] <- sum(data[[variable]] == "Unrecognized")
  }
  
  if (variable %in% numeric_vars) {
    invalid_values <- !is.na(raw[[variable]]) & is.na(data[[variable]])
    quality$invalid[row_number] <- sum(invalid_values)
  }
}

quality$missing_percent <- 100 * quality$missing / nrow(data)
quality$unknown_percent <- 100 * quality$unknown / nrow(data)
quality$invalid_percent <- 100 * quality$invalid / nrow(data)

if ("ID" %in% names(raw)) {
  id_column <- "ID"
} else {
  id_column <- "subject_id"
}

ids <- raw[[id_column]]
ids <- ids[!is.na(ids)]
repeated_ids <- duplicated(ids) | duplicated(ids, fromLast = TRUE)

overview <- data.frame(
  metric = c(
    "Total records",
    "Unique nonmissing IDs",
    "Missing IDs",
    "Records with repeated IDs",
    "Extra ID occurrences",
    "Repeated rows across selected variables"
  ),
  value = c(
    nrow(data),
    length(unique(ids)),
    sum(is.na(raw[[id_column]])),
    sum(repeated_ids),
    sum(duplicated(ids)),
    sum(duplicated(raw))
  )
)

numeric_stats <- function(values) {
  values <- values[is.finite(values)]
  
  if (length(values) == 0) {
    return(data.frame(
      n = 0,
      mean = NA_real_,
      sd = NA_real_,
      min = NA_real_,
      q1 = NA_real_,
      median = NA_real_,
      q3 = NA_real_,
      max = NA_real_,
      iqr = NA_real_,
      iqr_outliers = NA_integer_
    ))
  }
  
  quartiles <- unname(quantile(values, c(0.25, 0.50, 0.75)))
  interquartile_range <- quartiles[3] - quartiles[1]
  lower_limit <- quartiles[1] - 1.5 * interquartile_range
  upper_limit <- quartiles[3] + 1.5 * interquartile_range
  outlier_count <- sum(values < lower_limit | values > upper_limit)
  
  result <- data.frame(
    n = length(values),
    mean = mean(values),
    sd = sd(values),
    min = min(values),
    q1 = quartiles[1],
    median = quartiles[2],
    q3 = quartiles[3],
    max = max(values),
    iqr = interquartile_range,
    iqr_outliers = outlier_count
  )
  
  return(result)
}

numeric_summary <- data.frame()
category_summary <- data.frame()
summary_groups <- c("All", levels(data$Analysis_Stratum))

for (group_name in summary_groups) {
  if (group_name == "All") {
    selected_rows <- rep(TRUE, nrow(data))
  } else {
    selected_rows <- data$Analysis_Stratum == group_name
  }
  
  for (variable in numeric_vars) {
    values <- data[[variable]][selected_rows]
    
    summary_row <- data.frame(
      group = group_name,
      variable = variable,
      n_records = sum(selected_rows),
      n_unavailable = sum(is.na(values)),
      numeric_stats(values)
    )
    
    numeric_summary <- rbind(numeric_summary, summary_row)
  }
  
  for (variable in category_vars) {
    category_counts <- table(data[[variable]][selected_rows])
    
    category_rows <- data.frame(
      group = group_name,
      variable = variable,
      category = names(category_counts),
      n = as.integer(category_counts),
      n_records = sum(selected_rows),
      percent = safe_percent(as.integer(category_counts), sum(selected_rows))
    )
    
    category_summary <- rbind(category_summary, category_rows)
  }
}

outcome_frequency <- data.frame()

for (variable in outcome_vars) {
  for (grouping in c("Overall", strata_vars)) {
    if (grouping == "Overall") {
      groups <- "All"
    } else {
      groups <- levels(data[[grouping]])
    }
    
    for (group_name in groups) {
      if (grouping == "Overall") {
        selected_rows <- rep(TRUE, nrow(data))
      } else {
        selected_rows <- data[[grouping]] == group_name
      }
      
      responses <- as.character(data[[variable]][selected_rows])
      known_count <- sum(responses %in% outcome_known[[variable]])
      positive_count <- sum(responses %in% outcome_positive[[variable]])
      
      frequency_row <- data.frame(
        outcome = variable,
        grouping = grouping,
        group = group_name,
        n_records = sum(selected_rows),
        n_positive = positive_count,
        n_known = known_count,
        n_unclassified = sum(selected_rows) - known_count,
        percent_positive = safe_percent(positive_count, known_count)
      )
      
      outcome_frequency <- rbind(outcome_frequency, frequency_row)
    }
  }
}

cross_tabs <- data.frame()
comparison_variables <- setdiff(category_vars, c(main_group, "Analysis_Stratum"))

for (variable in comparison_variables) {
  counts <- table(
    group = data$Analysis_Stratum,
    category = data[[variable]]
  )
  frequency_table <- as.data.frame(counts, stringsAsFactors = FALSE)
  names(frequency_table)[3] <- "n"
  frequency_table$variable <- variable
  frequency_table$n_group <- ave(
    frequency_table$n,
    frequency_table$group,
    FUN = sum
  )
  frequency_table$percent <- safe_percent(
    frequency_table$n,
    frequency_table$n_group
  )
  
  cross_tabs <- rbind(cross_tabs, frequency_table)
}

correlation_rows <- function(pair, group) {
  if (group == "All") {
    selected_rows <- rep(TRUE, nrow(data))
  } else {
    selected_rows <- data$Analysis_Stratum == group
  }
  
  first_variable <- pair[1]
  second_variable <- pair[2]
  complete_pairs <- is.finite(association_data[[first_variable]]) &
    is.finite(association_data[[second_variable]])
  selected_rows <- selected_rows & complete_pairs
  
  if ("Glucose" %in% pair && "Fasting_Sample" %in% names(data)) {
    fasting_rows <- data$Fasting_Sample == "At least 8 hours"
    selected_rows <- selected_rows & fasting_rows
  }
  
  return(selected_rows)
}

pair_stats <- function(pair, group) {
  selected_rows <- correlation_rows(pair, group)
  first_values <- association_data[[pair[1]]][selected_rows]
  second_values <- association_data[[pair[2]]][selected_rows]
  correlation <- NA_real_
  
  if (length(first_values) >= 3 &&
      length(unique(first_values)) > 1 &&
      length(unique(second_values)) > 1) {
    correlation <- cor(first_values, second_values, method = "spearman")
  }
  
  result <- data.frame(
    group = group,
    variable_x = pair[1],
    variable_y = pair[2],
    n_pairs = length(first_values),
    spearman_rho = correlation
  )
  
  return(result)
}

overall_correlations <- data.frame()
all_pairs <- combn(correlation_vars, 2, simplify = FALSE)

for (pair in all_pairs) {
  correlation_row <- pair_stats(pair, "All")
  overall_correlations <- rbind(overall_correlations, correlation_row)
}

grouped_correlations <- data.frame()

for (group_name in c("All", group_levels)) {
  for (pair in selected_pairs) {
    correlation_row <- pair_stats(pair, group_name)
    grouped_correlations <- rbind(grouped_correlations, correlation_row)
  }
}

t2d_summary <- data.frame()
classified_groups <- c("Normal", "IFG", "Type 2 diabetes")

for (grouping in c("Overall", "Sex", "Race", "Age_Band", "Smoking")) {
  if (grouping == "Overall") {
    groups <- "All"
  } else {
    groups <- levels(data[[grouping]])
  }
  
  for (group_name in groups) {
    if (grouping == "Overall") {
      selected_rows <- rep(TRUE, nrow(data))
    } else {
      selected_rows <- data[[grouping]] == group_name
    }
    
    diagnoses <- data$Analysis_Group[selected_rows]
    known_count <- sum(diagnoses %in% classified_groups)
    type2_count <- sum(diagnoses == "Type 2 diabetes")
    type1_count <- sum(diagnoses == "Type 1 diabetes")
    unresolved_count <- sum(
      !diagnoses %in% c(classified_groups, "Type 1 diabetes")
    )
    
    summary_row <- data.frame(
      grouping = grouping,
      group = group_name,
      n_records = sum(selected_rows),
      n_t2d = type2_count,
      n_classified_non_type1 = known_count,
      n_type1_excluded = type1_count,
      n_other_unresolved = unresolved_count,
      percent_t2d_among_classified_non_type1 = safe_percent(type2_count, known_count),
      percent_recorded_t2d_of_all_records = safe_percent(type2_count, sum(selected_rows))
    )
    t2d_summary <- rbind(t2d_summary, summary_row)
  }
}

concordance <- data.frame()
medication_variables <- c(
  "Self_Reported_Diabetes",
  "Diabetes_Meds_History",
  "Diabetes_Meds_Assay",
  "Insulin_Use",
  "Oral_Drug_Use"
)

for (variable in medication_variables) {
  counts <- table(
    algorithm_status = data$Diabetes_Status,
    response = data[[variable]]
  )
  frequency_table <- as.data.frame(counts, stringsAsFactors = FALSE)
  frequency_table$variable <- variable
  names(frequency_table)[3] <- "n"
  concordance <- rbind(concordance, frequency_table)
}

status_type_counts <- table(
  algorithm_status = data$Diabetes_Status,
  recorded_type = data$Diabetes_Type
)
status_type <- as.data.frame(status_type_counts)

supplemental_tables <- list(
  "09_type2_frequency.csv" = t2d_summary,
  "09_status_type.csv" = status_type,
  "09_medication_crosstabs.csv" = concordance,
  "09_dataset_overview.csv" = dataset_overview,
  "09_quality_details.csv" = quality_details
)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

tables <- list(
  "01_overview.csv" = overview,
  "02_data_quality.csv" = quality,
  "03_numeric_summary.csv" = numeric_summary,
  "04_categorical_frequencies.csv" = category_summary,
  "05_outcome_frequency.csv" = outcome_frequency,
  "06_categorical_crosstabs.csv" = cross_tabs,
  "07_overall_correlations.csv" = overall_correlations,
  "08_grouped_correlations.csv" = grouped_correlations
)
tables <- c(tables, supplemental_tables)

for (filename in names(tables)) {
  write.csv(
    tables[[filename]],
    file = file.path(output_dir, filename),
    row.names = FALSE
  )
}

save_plot <- function(plot, filename, width = 10, height = 6) {
  print(plot)
  
  ggsave(
    filename = file.path(output_dir, filename),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

variable_labels <- c(
  ID = "Participant ID",
  Kidney_Disease = "Kidney disease",
  Sex = "Sex",
  Race = "Race/ethnicity",
  Site = "Study site",
  Age = "Age",
  Diabetes_Status = "Diabetes classification",
  Diabetes_Type = "Recorded diabetes type",
  Self_Reported_Diabetes = "Self-reported diabetes",
  Diabetes_Meds_History = "Self-reported diabetes medication",
  Medication_Type_History = "Diabetes medication type",
  Pregnancy_Only_Diabetes = "Pregnancy-only diabetes",
  Diabetes_Meds_Assay = "Diabetes medication at blood draw",
  Insulin_Use = "Insulin medication",
  Oral_Drug_Use = "Oral diabetes medication",
  Smoking = "Smoking status",
  BMI = "BMI",
  Waist = "Waist circumference",
  SBP = "Systolic BP",
  DBP = "Diastolic BP",
  Glucose = "Calibrated fasting glucose",
  Insulin = "Insulin",
  HOMA_IR = "HOMA-IR",
  Insulin_Missing_Flag = "Insulin below-limit flag",
  Triglycerides = "Triglycerides",
  HDL = "HDL cholesterol",
  LDL = "LDL cholesterol",
  Cholesterol = "Total cholesterol",
  Creatinine = "Creatinine",
  eGFR = "eGFR",
  UACR = "UACR",
  Age_Group = "Age group"
)

axis_labels <- variable_labels
axis_labels["Age"] <- "Age (years)"
axis_labels["BMI"] <- "BMI (kg/m^2)"
axis_labels["Waist"] <- "Waist circumference (cm)"
axis_labels["SBP"] <- "Systolic BP (mmHg)"
axis_labels["DBP"] <- "Diastolic BP (mmHg)"
axis_labels["Insulin"] <- "Insulin (mU/L)"
axis_labels["Triglycerides"] <- "Triglycerides (mg/dL)"
axis_labels["HDL"] <- "HDL cholesterol (mg/dL)"
axis_labels["LDL"] <- "LDL cholesterol (mg/dL)"
axis_labels["Cholesterol"] <- "Total cholesterol (mg/dL)"
axis_labels["Creatinine"] <- "Creatinine (mg/dL)"
axis_labels["eGFR"] <- "eGFR (mL/min/1.73 m^2)"
axis_labels["UACR"] <- "UACR (mg/g)"

outcome_labels <- c(Diabetes_Status = "Diabetes", Kidney_Disease = "Kidney disease")

category_axis_labels <- function(values) {
  labels <- values
  labels[values %in% c("Don't know", "Unsure")] <- "Unknown"
  labels[values == "No diabetes (normal/IFG)"] <- "Normal or IFG"
  return(labels)
}

theme_set(
  theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      legend.position = "top",
      legend.title = element_blank()
    )
)

percent_breaks <- function(limits) {
  breaks <- pretty(limits)
  breaks <- breaks[breaks >= 0 & breaks <= 100]
  return(breaks)
}

percent_labels <- function(values) {
  return(paste0(values, "%"))
}

quality_plot_data <- data.frame(
  variable = rep(quality$variable, 3),
  status = rep(c("Missing", "Unknown / pending", "Invalid"), each = nrow(quality)),
  n = c(quality$missing, quality$unknown, quality$invalid)
)
quality_plot_data$variable <- factor(
  quality_plot_data$variable,
  levels = rev(names(raw))
)
quality_plot_data$percent <- safe_percent(quality_plot_data$n, nrow(data))

quality_plot <- ggplot(
  quality_plot_data,
  aes(variable, percent, fill = status)
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  coord_flip() +
  scale_x_discrete(labels = variable_labels) +
  scale_y_continuous(
    limits = c(0, max(1, quality_plot_data$percent) * 1.1),
    breaks = percent_breaks,
    labels = percent_labels
  ) +
  scale_fill_manual(
    values = c(
      "Missing" = "#999999",
      "Unknown / pending" = "#E69F00",
      "Invalid" = "#333333"
    )
  ) +
  labs(
    title = paste(exam_label, "Data quality", sep = ": "),
    x = NULL,
    y = "Percent of records"
  )

save_plot(
  quality_plot,
  "01_data_quality.png",
  width = 12,
  height = max(9, nrow(quality) * 0.32)
)

for (variable in category_vars) {
  selected_rows <- category_summary$group == "All" &
    category_summary$variable == variable &
    category_summary$n > 0
  plot_data <- category_summary[selected_rows, ]
  
  if (nrow(plot_data) == 0) {
    next
  }
  
  plot_data$category <- factor(
    plot_data$category,
    levels = rev(levels(data[[variable]]))
  )
  plot_data$label <- sprintf("%.1f%%", plot_data$percent)
  variable_label <- variable_labels[[variable]]
  
  plot <- ggplot(plot_data, aes(category, percent)) +
    geom_col(fill = "#0072B2", width = 0.65) +
    geom_text(aes(label = label), hjust = -0.1, size = 3.3) +
    coord_flip() +
    scale_x_discrete(labels = category_axis_labels) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.15)),
      breaks = percent_breaks,
      labels = percent_labels
    ) +
    labs(
      title = paste(exam_label, variable_label, sep = ": "),
      x = NULL,
      y = "Percent of records"
    )
  
  filename <- paste0("02_category_", variable, ".png")
  save_plot(plot, filename)
}

for (variable in numeric_vars) {
  values <- data[[variable]]
  values <- values[is.finite(values)]
  
  if (length(values) == 0) {
    next
  }
  
  if (length(unique(values)) > 1) {
    bin_count <- nclass.FD(values)
    bin_count <- min(80, max(1, bin_count))
  } else {
    bin_count <- 1
  }
  
  plot_data <- data.frame(value = values)
  variable_label <- variable_labels[[variable]]
  
  plot <- ggplot(plot_data, aes(value)) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = bin_count,
      fill = "#56B4E9",
      color = "white"
    ) +
    labs(
      title = paste(exam_label, variable_label, sep = ": "),
      x = axis_labels[[variable]],
      y = "Density"
    )
  
  if (length(unique(values)) > 1) {
    plot <- plot + geom_density(color = "#0072B2", linewidth = 0.8)
  }
  
  filename <- paste0("03_distribution_", variable, ".png")
  save_plot(plot, filename)
}

for (variable in numeric_vars) {
  selected_rows <- data$Analysis_Stratum %in% group_levels &
    is.finite(data[[variable]])
  
  if (!any(selected_rows)) {
    next
  }
  
  plot_data <- data.frame(
    group = factor(data$Analysis_Stratum[selected_rows], levels = group_levels),
    value = data[[variable]][selected_rows]
  )
  variable_label <- variable_labels[[variable]]
  
  plot <- ggplot(plot_data, aes(group, value, fill = group)) +
    geom_boxplot(width = 0.5, outlier.alpha = 0.3) +
    scale_fill_manual(values = group_colors, guide = "none") +
    scale_x_discrete(drop = FALSE, labels = category_axis_labels) +
    labs(
      title = paste(exam_label, paste(variable_label, "by group"), sep = ": "),
      x = NULL,
      y = axis_labels[[variable]]
    )
  
  filename <- paste0("04_by_group_", variable, ".png")
  save_plot(plot, filename, width = 12)
}

for (variable in outcome_vars) {
  selected_rows <- outcome_frequency$outcome == variable &
    outcome_frequency$grouping != "Overall" &
    !outcome_frequency$group %in% c("Missing", "Unrecognized")
  plot_data <- outcome_frequency[selected_rows, ]
  
  if (nrow(plot_data) == 0) {
    next
  }
  
  plot_data$label <- sprintf("%.1f%%", plot_data$percent_positive)
  plot_data$label[plot_data$n_known == 0] <- "NA"
  plot_data$label_position <- plot_data$percent_positive
  plot_data$label_position[is.na(plot_data$label_position)] <- 0
  variable_label <- outcome_labels[[variable]]
  
  plot <- ggplot(plot_data, aes(group, percent_positive)) +
    geom_col(fill = "#D55E00", width = 0.65, na.rm = TRUE) +
    geom_text(
      aes(y = label_position, label = label),
      vjust = -0.4,
      size = 3
    ) +
    facet_wrap(
      ~grouping,
      scales = "free_x",
      ncol = 2,
      labeller = labeller(grouping = variable_labels)
    ) +
    scale_x_discrete(labels = category_axis_labels) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.15)),
      breaks = percent_breaks,
      labels = percent_labels
    ) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1)) +
    labs(
      title = paste(exam_label, paste(variable_label, "by group"), sep = ": "),
      x = NULL,
      y = "Percent among known records"
    )
  
  filename <- paste0("05_frequency_", variable, ".png")
  save_plot(plot, filename, width = 12, height = 8)
}

for (pair in selected_pairs) {
  selected_rows <- correlation_rows(pair, "All")
  
  if (!any(selected_rows)) {
    next
  }
  
  plot_data <- data.frame(
    x = association_data[[pair[1]]][selected_rows],
    y = association_data[[pair[2]]][selected_rows]
  )
  pair_label <- paste(variable_labels[pair], collapse = " / ")
  
  plot <- ggplot(plot_data, aes(x, y)) +
    labs(
      title = paste(exam_label, pair_label, sep = ": "),
      x = axis_labels[[pair[1]]],
      y = axis_labels[[pair[2]]]
    )
  
  if (binary_correlations) {
    plot <- plot +
      geom_count(color = "#0072B2", alpha = 0.6) +
      labs(size = "Count") +
      theme(legend.title = element_text()) +
      scale_x_continuous(breaks = c(0, 1), labels = c("No", "Yes")) +
      scale_y_continuous(breaks = c(0, 1), labels = c("No", "Yes"))
  } else {
    plot <- plot + geom_point(color = "#0072B2", alpha = 0.25, size = 1)
  }
  
  filename <- paste0("06_pair_", paste(pair, collapse = "_"), ".png")
  save_plot(plot, filename)
}

reversed_correlations <- overall_correlations
reversed_correlations$variable_x <- overall_correlations$variable_y
reversed_correlations$variable_y <- overall_correlations$variable_x
correlation_plot_data <- rbind(overall_correlations, reversed_correlations)
correlation_plot_data$label <- sprintf("%.2f", correlation_plot_data$spearman_rho)
correlation_plot_data$label[is.na(correlation_plot_data$spearman_rho)] <- "NA"

correlation_plot <- ggplot(
  correlation_plot_data,
  aes(variable_x, variable_y, fill = spearman_rho)
) +
  geom_tile(color = "white") +
  geom_text(aes(label = label), size = 3) +
  scale_x_discrete(limits = correlation_vars, labels = variable_labels) +
  scale_y_discrete(limits = rev(correlation_vars), labels = variable_labels) +
  scale_fill_gradient2(
    low = "#0072B2",
    mid = "white",
    high = "#D55E00",
    midpoint = 0,
    limits = c(-1, 1),
    na.value = "grey90",
    name = "Spearman rho"
  ) +
  coord_equal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text()
  ) +
  labs(
    title = paste(exam_label, "Spearman correlations", sep = ": "),
    x = NULL,
    y = NULL
  )

save_plot(correlation_plot, "07_overall_correlations.png", width = 13, height = 11)

grouped_plot_data <- grouped_correlations
grouped_plot_data$pair <- paste(
  variable_labels[grouped_plot_data$variable_x],
  variable_labels[grouped_plot_data$variable_y],
  sep = " / "
)
grouped_plot_data$pair <- factor(
  grouped_plot_data$pair,
  levels = rev(unique(grouped_plot_data$pair))
)
grouped_plot_data$group <- factor(
  grouped_plot_data$group,
  levels = c("All", group_levels)
)
grouped_plot_data$label <- sprintf("%.2f", grouped_plot_data$spearman_rho)
grouped_plot_data$label[is.na(grouped_plot_data$spearman_rho)] <- "NA"

grouped_plot <- ggplot(
  grouped_plot_data,
  aes(group, pair, fill = spearman_rho)
) +
  geom_tile(color = "white") +
  geom_text(aes(label = label), size = 3.2) +
  scale_fill_gradient2(
    low = "#0072B2",
    mid = "white",
    high = "#D55E00",
    midpoint = 0,
    limits = c(-1, 1),
    na.value = "grey90",
    name = "Spearman rho"
  ) +
  scale_x_discrete(labels = category_axis_labels) +
  theme(legend.title = element_text()) +
  labs(
    title = paste(exam_label, "Spearman correlations by group", sep = ": "),
    x = NULL,
    y = NULL
  )

save_plot(grouped_plot, "08_grouped_correlations.png", width = 13, height = 9)


