library(ggplot2)

safe_percent <- function(count, denominator) {
  percentage <- 100 * count / denominator
  denominator <- rep_len(denominator, length(percentage))
  percentage[is.na(denominator) | denominator <= 0] <- NA_real_
  return(percentage)
}

data_dir <- "data"   # run from the project folder
output_dir <- file.path("output", "metadata_eda", "Exam_5_T2D_EDA_Results")
data_file <- file.path(data_dir, "SHARe_MesaExam5Main_DS.txt")

columns <- c(
  ID = "subject_id",
  Sex = "sex1",
  Race = "race1c",
  Age = "age5c",
  Diabetes_Status = "dm035c",
  Diabetes_Binary = "dm035t",
  Diabetes_Without_IFG = "dm035t2",
  BMI = "bmi5c",
  Waist = "waistcm5",
  Glucose = "glucose5",
  HbA1c = "hba1c5",
  Insulin = "insulin5",
  Triglycerides = "trig5",
  HDL = "hdl5",
  SBP = "sbp5c",
  DBP = "dbp5c",
  UACR = "ualbcre5",
  Reported_Since_Last_Visit = "diab5",
  Reported_Medication = "diabhx5",
  Reported_Medication_Type = "dbhxtyp5",
  Phlebotomy_Diabetes_Medication = "diabins5",
  Insulin_Medication = "insln5c",
  Biguanide_Medication = "bgnd5c",
  Smoking = "cig5c",
  Physical_Activity = "pamvcm5c"
)

header <- names(
  read.delim(
    file = data_file,
    nrows = 0,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    fileEncoding = "UTF-8-BOM"
  )
)

column_classes <- rep("NULL", length(header))
column_classes[header %in% unname(columns)] <- "character"

raw <- read.delim(
  file = data_file,
  colClasses = column_classes,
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

data <- raw

label_category <- function(x, codes, labels) {
  result <- as.character(
    factor(x, levels = codes, labels = labels)
  )
  result[is.na(result) & !is.na(x)] <- "Unrecognized"
  result[is.na(x)] <- "Missing"
  
  factor(
    result,
    levels = unique(c(labels, "Missing", "Unrecognized"))
  )
}

category_spec <- list(
  Sex = list(
    codes = c("0", "1"),
    labels = c("Female", "Male")
  ),
  Race = list(
    codes = c("1", "2", "3", "4"),
    labels = c("White", "Chinese", "Black", "Hispanic/Latino")
  ),
  Diabetes_Status = list(
    codes = c("0", "1", "2", "3"),
    labels = c("Normal", "IFG", "Untreated diabetes", "Treated diabetes")
  ),
  Diabetes_Binary = list(
    codes = c("0", "1"),
    labels = c("Normal or IFG", "Diabetes")
  ),
  Diabetes_Without_IFG = list(
    codes = c("0", "1"),
    labels = c("Normal", "Diabetes")
  ),
  Reported_Since_Last_Visit = list(
    codes = c("0", "1", "9"),
    labels = c("No", "Yes", "Unknown")
  ),
  Reported_Medication = list(
    codes = c("1", "2", "9"),
    labels = c("Yes", "No", "Unknown")
  ),
  Reported_Medication_Type = list(
    codes = c("1", "2", "3", "4"),
    labels = c("Pills", "Insulin", "Insulin and pills", "Other injections")
  ),
  Phlebotomy_Diabetes_Medication = list(
    codes = c("0", "1", "9"),
    labels = c("No", "Yes", "Unknown")
  ),
  Insulin_Medication = list(
    codes = c("0", "1"),
    labels = c("No", "Yes")
  ),
  Biguanide_Medication = list(
    codes = c("0", "1"),
    labels = c("No", "Yes")
  ),
  Smoking = list(
    codes = c("0", "1", "2"),
    labels = c("Never", "Former", "Current")
  )
)

for (variable in names(category_spec)) {
  data[[variable]] <- label_category(
    x = raw[[variable]],
    codes = category_spec[[variable]]$codes,
    labels = category_spec[[variable]]$labels
  )
}

category_vars <- names(category_spec)

numeric_vars <- c(
  "Age", "BMI", "Waist", "Glucose", "HbA1c", "Insulin",
  "Triglycerides", "HDL", "SBP", "DBP", "UACR", "Physical_Activity"
)

numeric_parse_invalid <- setNames(
  integer(length(numeric_vars)),
  numeric_vars
)

numeric_domain_invalid <- setNames(
  integer(length(numeric_vars)),
  numeric_vars
)

positive_variables <- c(
  "Age", "BMI", "Waist", "Glucose", "HbA1c",
  "Triglycerides", "HDL", "SBP", "DBP"
)

for (variable in numeric_vars) {
  values <- suppressWarnings(as.numeric(raw[[variable]]))
  conversion_invalid <- !is.na(raw[[variable]]) & !is.finite(values)
  domain_invalid <- is.finite(values) & values < 0
  
  if (variable %in% positive_variables) {
    domain_invalid <- domain_invalid | (is.finite(values) & values == 0)
  }
  
  numeric_parse_invalid[variable] <- sum(conversion_invalid)
  numeric_domain_invalid[variable] <- sum(domain_invalid)
  
  values[conversion_invalid | domain_invalid | !is.finite(values)] <- NA_real_
  data[[variable]] <- values
}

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

diabetes_codes <- raw$Diabetes_Status
diabetes_group_codes <- diabetes_codes
diabetes_group_codes[diabetes_codes %in% c("0", "1")] <- "0"
diabetes_group_codes[diabetes_codes %in% c("2", "3")] <- "1"

data$Diabetes_Group <- label_category(
  x = diabetes_group_codes,
  codes = c("0", "1"),
  labels = c("No diabetes (normal/IFG)", "Diabetes")
)

diabetes_levels <- category_spec$Diabetes_Status$labels


quality <- data.frame(
  variable = names(raw),
  missing = colSums(is.na(raw)),
  unknown = 0L,
  invalid = 0L,
  finite_value_flag = 0L,
  row.names = NULL
)

for (row_index in seq_len(nrow(quality))) {
  variable <- quality$variable[row_index]
  
  if (variable %in% category_vars) {
    quality$unknown[row_index] <- sum(data[[variable]] == "Unknown")
    quality$invalid[row_index] <- sum(data[[variable]] == "Unrecognized")
  }
  
  if (variable %in% numeric_vars) {
    quality$invalid[row_index] <- numeric_parse_invalid[variable]
    quality$finite_value_flag[row_index] <- numeric_domain_invalid[variable]
  }
}

quality$missing_percent <- safe_percent(quality$missing, nrow(data))
quality$unknown_percent <- safe_percent(quality$unknown, nrow(data))
quality$invalid_percent <- safe_percent(quality$invalid, nrow(data))

ids <- raw$ID[!is.na(raw$ID)]
repeated_ids <- duplicated(ids) | duplicated(ids, fromLast = TRUE)

overview <- data.frame(
  metric = c(
    "Total records",
    "Unique nonmissing IDs",
    "Records with missing ID",
    "Records with repeated ID",
    "Extra records beyond first occurrence of ID",
    "Repeated rows across selected variables",
    "Known diabetes status",
    "SBP below DBP",
    "Noninteger age"
  ),
  value = c(
    nrow(data),
    length(unique(ids)),
    sum(is.na(raw$ID)),
    sum(repeated_ids),
    sum(duplicated(ids)),
    sum(duplicated(raw)),
    sum(diabetes_codes %in% c("0", "1", "2", "3")),
    sum(data$SBP < data$DBP, na.rm = TRUE),
    sum(data$Age != floor(data$Age), na.rm = TRUE)
  )
)

exam_label <- "Exam 5"

main_group <- "Diabetes_Status"
group_levels <- c("Normal", "IFG", "Untreated diabetes", "Treated diabetes")
data$Analysis_Stratum <- data[[main_group]]

category_vars <- unique(c(names(category_spec), "Age_Group"))
strata_vars <- c("Sex", "Race", "Age_Group", "Smoking")

outcome_vars <- "Diabetes_Status"
outcome_known <- list(Diabetes_Status = group_levels)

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

correlation_vars <- intersect(
  c(
    "Glucose", "HbA1c", "Insulin", "BMI", "Waist",
    "Triglycerides", "HDL", "SBP", "DBP", "UACR"
  ),
  numeric_vars
)

selected_pairs <- list(
  c("Glucose", "HbA1c"),
  c("BMI", "Glucose"),
  c("Waist", "Glucose"),
  c("Glucose", "Insulin"),
  c("Triglycerides", "HDL"),
  c("UACR", "Glucose"),
  c("UACR", "HbA1c")
)

available_pairs <- logical(length(selected_pairs))

for (pair_index in seq_along(selected_pairs)) {
  available_pairs[pair_index] <- all(
    selected_pairs[[pair_index]] %in% correlation_vars
  )
}

selected_pairs <- selected_pairs[available_pairs]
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

recode_checks <- data.frame()

expected_binary <- rep(NA_character_, length(diabetes_codes))
expected_binary[diabetes_codes %in% c("0", "1")] <- "0"
expected_binary[diabetes_codes %in% c("2", "3")] <- "1"

expected_without_ifg <- rep(NA_character_, length(diabetes_codes))
expected_without_ifg[diabetes_codes %in% "0"] <- "0"
expected_without_ifg[diabetes_codes %in% c("2", "3")] <- "1"

for (variable in c("Diabetes_Binary", "Diabetes_Without_IFG")) {
  if (variable == "Diabetes_Binary") {
    expected <- expected_binary
  } else {
    expected <- expected_without_ifg
  }
  
  eligible <- !is.na(expected)
  observed_valid <- raw[[variable]] %in% c("0", "1")
  checked <- eligible & observed_valid
  
  recode_result <- data.frame(
    recode = unname(columns[variable]),
    n_expected = sum(eligible),
    n_checked = sum(checked),
    n_mismatch = sum(raw[[variable]][checked] != expected[checked]),
    n_missing_when_expected = sum(eligible & is.na(raw[[variable]])),
    n_invalid_when_expected = sum(
      eligible & !is.na(raw[[variable]]) & !observed_valid
    ),
    n_recorded_in_IFG = sum(
      diabetes_codes %in% "1" & !is.na(raw[[variable]])
    )
  )
  
  recode_checks <- rbind(recode_checks, recode_result)
}

medication_crosstabs <- data.frame()

medication_variables <- c(
  "Reported_Since_Last_Visit",
  "Reported_Medication",
  "Reported_Medication_Type",
  "Phlebotomy_Diabetes_Medication",
  "Insulin_Medication",
  "Biguanide_Medication"
)

for (variable in medication_variables) {
  medication_table <- as.data.frame(
    table(
      diabetes_status = data$Diabetes_Status,
      response = data[[variable]]
    ),
    stringsAsFactors = FALSE
  )
  
  names(medication_table)[3] <- "n"
  medication_table$variable <- variable
  
  group_totals <- ave(
    medication_table$n,
    medication_table$diabetes_status,
    FUN = sum
  )
  
  medication_table$percent_within_status <- safe_percent(
    medication_table$n,
    group_totals
  )
  
  medication_crosstabs <- rbind(medication_crosstabs, medication_table)
}

supplemental_tables <- list(
  "09_recode_consistency.csv" = recode_checks,
  "09_medication_crosstabs.csv" = medication_crosstabs,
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
  Sex = "Sex",
  Race = "Race/ethnicity",
  Age = "Age",
  Diabetes_Status = "Diabetes classification",
  Diabetes_Binary = "Diabetes classification (binary)",
  Diabetes_Without_IFG = "Diabetes classification (excluding IFG)",
  BMI = "BMI",
  Waist = "Waist circumference",
  Glucose = "Fasting glucose",
  HbA1c = "HbA1c",
  Insulin = "Insulin",
  Triglycerides = "Triglycerides",
  HDL = "HDL cholesterol",
  SBP = "Systolic BP",
  DBP = "Diastolic BP",
  UACR = "UACR",
  Reported_Since_Last_Visit = "Diabetes since last visit",
  Reported_Medication = "Self-reported diabetes medication",
  Reported_Medication_Type = "Diabetes medication type",
  Phlebotomy_Diabetes_Medication = "Diabetes medication at blood draw",
  Insulin_Medication = "Insulin medication",
  Biguanide_Medication = "Biguanide medication",
  Smoking = "Smoking status",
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
