library(ggplot2)

safe_percent <- function(count, denominator) {
  percentage <- 100 * count / denominator
  denominator <- rep_len(denominator, length(percentage))
  percentage[is.na(denominator) | denominator <= 0] <- NA_real_
  return(percentage)
}

data_dir <- "data"   # run from the project folder
data_file <- file.path(data_dir, "SHARe_MesaExam6Main_DS.txt")
output_dir <- file.path("output", "metadata_eda", "Exam_6_T2D_EDA_Results")

columns <- c(
  ID = "subject_id",
  Sex = "sex1",
  Race = "race1c",
  Age = "age6c",
  BMI = "bmi6c",
  BMI_Category = "bmicat6c",
  Waist = "waistcm6",
  Glucose = "glucose6",
  HbA1c = "hba1c6",
  Insulin = "insulin6",
  Fasting_Sample = "fastingsample6",
  Diabetes_Status = "dm036c",
  Diabetes_Binary_Source = "dm036t",
  Self_Reported_Diabetes = "diab6",
  Diabetes_Medicine = "diabhx6",
  Medicine_Type = "dbhxtyp6",
  Insulin_Medication = "insln6c",
  Biguanide_Medication = "bgnd6c",
  Smoking = "cig6c",
  SBP = "sbp6c",
  DBP = "dbp6c",
  HDL = "hdl6",
  Triglycerides = "trig6",
  Creatinine = "creatin6",
  UACR = "ualbcre6",
  Undetectable_Albumin = "ualbumn6m",
  Kidney_Disease = "kdnydis6",
  Physical_Activity = "pamvcm6c"
)

header <- names(read.delim(
  file = data_file,
  nrows = 0,
  check.names = FALSE,
  quote = "",
  comment.char = "",
  fileEncoding = "UTF-8-BOM"
))

column_types <- rep("NULL", length(header))
column_types[header %in% unname(columns)] <- "character"

raw <- read.delim(
  file = data_file,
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
  raw[[variable]] <- trimws(raw[[variable]])
  raw[[variable]][raw[[variable]] == ""] <- NA_character_
}

data <- raw

label_category <- function(x, codes, labels) {
  result <- as.character(factor(x, levels = codes, labels = labels))
  result[is.na(result) & !is.na(x)] <- "Unrecognized"
  result[is.na(x)] <- "Missing"

  factor(
    result,
    levels = c(labels, "Missing", "Unrecognized")
  )
}

diabetes_levels <- c(
  "Normal",
  "IFG",
  "Untreated diabetes",
  "Treated diabetes"
)

category_specs <- list(
  Sex = list(
    codes = c(0, 1),
    labels = c("Female", "Male")
  ),
  Race = list(
    codes = 1:4,
    labels = c("White", "Chinese", "Black", "Hispanic/Latino")
  ),
  BMI_Category = list(
    codes = 1:4,
    labels = c(
      "Normal",
      "Grade 1 overweight",
      "Grade 2 overweight",
      "Grade 3 overweight"
    )
  ),
  Fasting_Sample = list(
    codes = c(0, 1),
    labels = c("Less than 8 hours", "At least 8 hours")
  ),
  Diabetes_Status = list(
    codes = 0:3,
    labels = diabetes_levels
  ),
  Diabetes_Binary_Source = list(
    codes = c(0, 1),
    labels = c("Normal or IFG", "Diabetes")
  ),
  Self_Reported_Diabetes = list(
    codes = c(0, 1, 9),
    labels = c("No", "Yes", "Don't know")
  ),
  Diabetes_Medicine = list(
    codes = c(0, 1, 9),
    labels = c("No", "Yes", "Unsure")
  ),
  Medicine_Type = list(
    codes = 1:4,
    labels = c("Pills", "Insulin", "Insulin and pills", "Other injections")
  ),
  Insulin_Medication = list(
    codes = c(0, 1),
    labels = c("No", "Yes")
  ),
  Biguanide_Medication = list(
    codes = c(0, 1),
    labels = c("No", "Yes")
  ),
  Smoking = list(
    codes = 0:2,
    labels = c("Never", "Former", "Current")
  ),
  Undetectable_Albumin = list(
    codes = -333,
    labels = "Undetectable albumin"
  ),
  Kidney_Disease = list(
    codes = c(0, 1, 9),
    labels = c("No", "Yes", "Don't know")
  )
)

for (variable in names(category_specs)) {
  codes <- category_specs[[variable]]$codes
  labels <- category_specs[[variable]]$labels
  data[[variable]] <- label_category(raw[[variable]], codes, labels)
}

numeric_vars <- c(
  "Age", "BMI", "Waist", "Glucose", "HbA1c", "Insulin",
  "SBP", "DBP", "HDL", "Triglycerides", "Creatinine",
  "UACR", "Physical_Activity"
)

positive_vars <- c(
  "Age", "BMI", "Waist", "Glucose", "HbA1c",
  "SBP", "DBP", "HDL", "Creatinine"
)

quality <- data.frame(
  variable = names(raw),
  n_records = nrow(raw),
  missing = colSums(is.na(raw)),
  unknown = 0L,
  unrecognized = 0L,
  numeric_parse_failure = 0L,
  impossible_lower_bound = 0L,
  usable_for_numeric_summary = NA_integer_,
  row.names = NULL
)

numeric_issues <- data.frame(
  variable = character(),
  token = character(),
  reason = character(),
  n = integer()
)

for (variable in names(category_specs)) {
  quality_row <- match(variable, quality$variable)
  quality$unknown[quality_row] <- sum(
    data[[variable]] %in% c("Don't know", "Unsure")
  )
  quality$unrecognized[quality_row] <- sum(
    data[[variable]] == "Unrecognized"
  )
}

for (variable in numeric_vars) {
  values <- suppressWarnings(as.numeric(raw[[variable]]))
  parse_failure <- !is.na(raw[[variable]]) & !is.finite(values)

  if (variable %in% positive_vars) {
    bad_bound <- is.finite(values) & values <= 0
  } else {
    bad_bound <- is.finite(values) & values < 0
  }

  quality_row <- match(variable, quality$variable)
  quality$numeric_parse_failure[quality_row] <- sum(parse_failure)
  quality$impossible_lower_bound[quality_row] <- sum(bad_bound)

  for (reason in c("Non-numeric or non-finite", "Outside physical lower bound")) {
    if (reason == "Non-numeric or non-finite") {
      problem_rows <- parse_failure
    } else {
      problem_rows <- bad_bound
    }

    if (any(problem_rows)) {
      token_counts <- table(raw[[variable]][problem_rows])

      problem_summary <- data.frame(
        variable = variable,
        token = names(token_counts),
        reason = reason,
        n = as.integer(token_counts)
      )

      numeric_issues <- rbind(numeric_issues, problem_summary)
    }
  }

  values[!is.finite(values) | bad_bound] <- NA_real_
  data[[variable]] <- values
  quality$usable_for_numeric_summary[quality_row] <- sum(!is.na(values))
}

quality$missing_percent <- 100 * quality$missing / nrow(data)


diabetes_binary <- rep(NA_character_, nrow(data))
diabetes_binary[raw$Diabetes_Status %in% c("0", "1")] <- "0"
diabetes_binary[raw$Diabetes_Status %in% c("2", "3")] <- "1"

data$Diabetes_Binary <- label_category(
  x = diabetes_binary,
  codes = c(0, 1),
  labels = c("Normal or IFG", "Diabetes")
)

data$Diabetes_Binary[data$Diabetes_Status == "Unrecognized"] <- "Unrecognized"

known_diabetes <- data$Diabetes_Status %in% diabetes_levels
ids <- raw$ID[!is.na(raw$ID)]

diabetes_counts <- integer(length(diabetes_levels))
for (group_index in seq_along(diabetes_levels)) {
  group_name <- diabetes_levels[group_index]
  diabetes_counts[group_index] <- sum(data$Diabetes_Status == group_name)
}

overview <- data.frame(
  metric = c(
    "Total records",
    "Unique nonmissing IDs",
    "Missing IDs",
    "Records with repeated IDs",
    "Repeated rows across selected columns",
    "Known diabetes classifications",
    "Normal",
    "IFG",
    "Untreated diabetes",
    "Treated diabetes",
    "Confirmed fasting sample at least 8h",
    "Undetectable urine albumin flag (-333)",
    "Systolic BP below diastolic BP"
  ),
  n = c(
    nrow(data),
    length(unique(ids)),
    sum(is.na(raw$ID)),
    sum(duplicated(ids) | duplicated(ids, fromLast = TRUE)),
    sum(duplicated(raw)),
    sum(known_diabetes),
    diabetes_counts,
    sum(data$Fasting_Sample == "At least 8 hours"),
    sum(data$Undetectable_Albumin == "Undetectable albumin"),
    sum(data$SBP < data$DBP, na.rm = TRUE)
  ),
  row.names = NULL
)

exam_label <- "Exam 6"

age_breaks <- c(-Inf, 55, 65, 75, 85, Inf)
age_labels <- c("<55", "55-64", "65-74", "75-84", "85+")

data$Age_Group <- cut(
  x = data$Age,
  breaks = age_breaks,
  labels = age_labels,
  right = FALSE
)

age_group <- as.character(data$Age_Group)
age_group[is.na(age_group)] <- "Missing"
data$Age_Group <- factor(age_group, levels = c(age_labels, "Missing"))

main_group <- "Diabetes_Status"
group_levels <- diabetes_levels
data$Analysis_Stratum <- data[[main_group]]

category_vars <- unique(c(names(category_specs), "Age_Group"))
strata_vars <- c("Sex", "Race", "Age_Group", "Smoking")
outcome_vars <- "Diabetes_Status"

outcome_known <- list(
  Diabetes_Status = group_levels
)

outcome_positive <- list(
  Diabetes_Status = c("Untreated diabetes", "Treated diabetes")
)

group_colors <- c(
  Normal = "#0072B2",
  IFG = "#E69F00",
  "Untreated diabetes" = "#D55E00",
  "Treated diabetes" = "#009E73"
)

association_data <- data

correlation_vars <- c(
  "Glucose", "HbA1c", "Insulin", "BMI", "Waist",
  "Triglycerides", "HDL", "SBP", "DBP", "UACR"
)
correlation_vars <- intersect(correlation_vars, numeric_vars)

selected_pairs <- list(
  c("Glucose", "HbA1c"),
  c("BMI", "Glucose"),
  c("Waist", "Glucose"),
  c("Glucose", "Insulin"),
  c("Triglycerides", "HDL"),
  c("UACR", "Glucose"),
  c("UACR", "HbA1c")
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

fasting_summary <- data.frame()

for (fasting_group in levels(data$Fasting_Sample)) {
  group_rows <- data$Fasting_Sample == fasting_group

  for (variable in c("Glucose", "Insulin", "HbA1c", "Triglycerides")) {
    group_summary <- data.frame(
      fasting_status = fasting_group,
      variable = variable,
      n_records = sum(group_rows),
      numeric_stats(data[[variable]][group_rows])
    )

    fasting_summary <- rbind(fasting_summary, group_summary)
  }
}

cross_tab <- function(x, y, x_name, y_name) {
  result <- as.data.frame(table(x, y), stringsAsFactors = FALSE)
  names(result) <- c(x_name, y_name, "n")

  result$denominator_first_variable <- ave(
    result$n,
    result[[1]],
    FUN = sum
  )

  result$row_percent <- rep(NA_real_, nrow(result))
  valid_denominator <- result$denominator_first_variable > 0
  result$row_percent[valid_denominator] <-
    100 * result$n[valid_denominator] /
    result$denominator_first_variable[valid_denominator]

  result
}

self_report_table <- cross_tab(
  x = data$Diabetes_Status,
  y = data$Self_Reported_Diabetes,
  x_name = "diabetes_classification",
  y_name = "self_report"
)

treatment_table <- cross_tab(
  x = data$Diabetes_Status,
  y = data$Diabetes_Medicine,
  x_name = "diabetes_classification",
  y_name = "current_medicine"
)

recode_table <- cross_tab(
  x = data$Diabetes_Binary,
  y = data$Diabetes_Binary_Source,
  x_name = "derived_from_dm036c",
  y_name = "provided_dm036t"
)

checked <- known_diabetes &
  data$Diabetes_Binary_Source %in% c("Normal or IFG", "Diabetes")

derived_diabetes <- as.character(data$Diabetes_Binary[checked])
provided_diabetes <- as.character(data$Diabetes_Binary_Source[checked])

recode_check <- data.frame(
  n_comparable = sum(checked),
  n_disagree = sum(derived_diabetes != provided_diabetes)
)

medicine_type_table <- cross_tab(
  x = data$Diabetes_Medicine,
  y = data$Medicine_Type,
  x_name = "current_medicine",
  y_name = "reported_type"
)

drug_table <- data.frame()

for (variable in c("Insulin_Medication", "Biguanide_Medication")) {
  medication_table <- cross_tab(
    x = data$Diabetes_Status,
    y = data[[variable]],
    x_name = "diabetes_classification",
    y_name = "response"
  )

  medication_table <- cbind(medication = variable, medication_table)
  drug_table <- rbind(drug_table, medication_table)
}

urine_summary <- data.frame()

for (albumin_group in levels(data$Undetectable_Albumin)) {
  group_rows <- data$Undetectable_Albumin == albumin_group

  group_summary <- data.frame(
    albumin_flag = albumin_group,
    n_records = sum(group_rows),
    numeric_stats(data$UACR[group_rows])
  )

  urine_summary <- rbind(urine_summary, group_summary)
}

supplemental_tables <- list(
  "09_glycemia_by_fasting.csv" = fasting_summary,
  "09_recode_agreement.csv" = recode_check,
  "09_medication_types.csv" = medicine_type_table,
  "09_albumin_flag.csv" = urine_summary,
  "09_self_report.csv" = self_report_table,
  "09_treatment.csv" = treatment_table,
  "09_drug_classes.csv" = drug_table
)

supplemental_tables[["09_dataset_overview.csv"]] <- dataset_overview
supplemental_tables[["09_quality_details.csv"]] <- quality_details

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
  Sex = "Sex",
  Race = "Race/ethnicity",
  Age = "Age",
  BMI = "BMI",
  BMI_Category = "BMI category",
  Waist = "Waist circumference",
  Glucose = "Fasting glucose",
  HbA1c = "HbA1c",
  Insulin = "Insulin",
  Fasting_Sample = "Fasting duration",
  Diabetes_Status = "Diabetes classification",
  Diabetes_Binary_Source = "Diabetes classification (binary)",
  Self_Reported_Diabetes = "Self-reported diabetes",
  Diabetes_Medicine = "Self-reported diabetes medication",
  Medicine_Type = "Diabetes medication type",
  Insulin_Medication = "Insulin medication",
  Biguanide_Medication = "Biguanide medication",
  Smoking = "Smoking status",
  SBP = "Systolic BP",
  DBP = "Diastolic BP",
  HDL = "HDL cholesterol",
  Triglycerides = "Triglycerides",
  Creatinine = "Creatinine",
  UACR = "UACR",
  Undetectable_Albumin = "Undetectable urine albumin",
  Kidney_Disease = "Self-reported kidney disease",
  Physical_Activity = "Moderate/vigorous physical activity",
  Age_Group = "Age group"
)

axis_labels <- variable_labels
axis_labels["Age"] <- "Age (years)"
axis_labels["BMI"] <- "BMI (kg/m^2)"
axis_labels["Waist"] <- "Waist circumference (cm)"
axis_labels["SBP"] <- "Systolic BP (mmHg)"
axis_labels["DBP"] <- "Diastolic BP (mmHg)"
axis_labels["Glucose"] <- "Fasting glucose (mg/dL)"
axis_labels["Insulin"] <- "Insulin (mU/L)"
axis_labels["Triglycerides"] <- "Triglycerides (mg/dL)"
axis_labels["HDL"] <- "HDL cholesterol (mg/dL)"
axis_labels["Creatinine"] <- "Creatinine (mg/dL)"
axis_labels["UACR"] <- "UACR (mg/g)"
axis_labels["Physical_Activity"] <- "Moderate/vigorous physical activity (MET-min/week)"

outcome_labels <- c(Diabetes_Status = "Diabetes")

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
