# Clinical events through 2022

library(ggplot2)

safe_percent <- function(count, denominator) {
  percentage <- 100 * count / denominator
  denominator <- rep_len(denominator, length(percentage))
  percentage[is.na(denominator) | denominator <= 0] <- NA_real_
  return(percentage)
}

data_dir <- "/Users/mugeng/Desktop/Study/MSTAT/Code/STAT 555"
output_dir <- file.path(data_dir, "Through_2022_T2D_746_Full_EDA_Results")
data_file <- file.path(data_dir, "SHARe_MesaEventsThruYear2022_DS.txt")
separator <- "\t"

# Use the verified Exam 1 T2D cohort for this analysis.
cohort_ids <- read.csv(
  file.path(data_dir, "Exam_1_T2D_Cohort_SHARE_IDs.csv"),
  colClasses = "character"
)
baseline_ids <- unique(trimws(cohort_ids$subject_id))

endpoints <- data.frame(
  variable = c(
    "mi", "rca", "ang", "ptca", "cbg", "othrev", "chf", "pvd",
    "strk", "tia", "dth", "chdh", "chda", "cvdh", "cvda", "revc"
  ),
  time_variable = c(
    "mitt", "rcatt", "angtt", "ptcatt", "cbgtt", "othrevtt", "chftt",
    "pvdtt", "strktt", "tiatt", "dthtt", "chdhtt", "chdatt",
    "cvdhtt", "cvdatt", "revctt"
  ),
  label = c(
    "Myocardial infarction",
    "Resuscitated cardiac arrest",
    "Angina",
    "PTCA, coronary stent or atherectomy",
    "Coronary bypass graft",
    "Other revascularization",
    "Congestive heart failure",
    "Peripheral vascular disease",
    "Stroke",
    "Transient ischemic attack",
    "All-cause death",
    "Hard coronary heart disease",
    "All coronary heart disease",
    "Hard cardiovascular disease",
    "All cardiovascular disease",
    "Coronary revascularization"
  ),
  stringsAsFactors = FALSE
)

columns <- c(
  "subject_id",
  "fuptt",
  "prebase",
  "exall",
  "expvd",
  endpoints$variable,
  endpoints$time_variable,
  "strktype",
  "dthtype"
)

header <- names(read.table(
  file = data_file,
  header = TRUE,
  sep = separator,
  nrows = 0,
  check.names = FALSE,
  quote = "",
  comment.char = "",
  fileEncoding = "UTF-8-BOM"
))

column_classes <- rep("NULL", length(header))
column_classes[header %in% columns] <- "character"

raw <- read.table(
  file = data_file,
  header = TRUE,
  sep = separator,
  colClasses = column_classes,
  check.names = FALSE,
  quote = "",
  comment.char = "",
  na.strings = c("", "NA"),
  strip.white = TRUE,
  fill = FALSE,
  fileEncoding = "UTF-8-BOM"
)

raw <- raw[, columns, drop = FALSE]

for (variable in names(raw)) {
  raw[[variable]] <- trimws(raw[[variable]])
  raw[[variable]][raw[[variable]] == "" & !is.na(raw[[variable]])] <- NA_character_
}

event_ids <- unique(raw$subject_id[!is.na(raw$subject_id)])
linked_ids <- intersect(baseline_ids, event_ids)
n_baseline <- length(baseline_ids)
n_linked <- length(linked_ids)
n_without_event_row <- n_baseline - n_linked

raw <- raw[raw$subject_id %in% linked_ids, , drop = FALSE]
raw <- unique(raw)
id_matching <- data.frame(
  group = c(
    "Exam 1 T2D cohort",
    "Cohort participants with an events record",
    "Cohort participants without an events record"
  ),
  n_ids = c(n_baseline, n_linked, n_without_event_row)
)

pca_events <- c(
  mi = "Myocardial infarction",
  chdh = "Hard coronary heart disease",
  chf = "Congestive heart failure",
  strk = "Stroke",
  dth = "All-cause death"
)
pca_event_summary <- data.frame()
for (variable in names(pca_events)) {
  status <- raw[[variable]]
  n_yes <- sum(status %in% "1")
  n_no <- sum(status %in% "0")
  n_known <- n_yes + n_no
  n_blank <- sum(is.na(status))
  n_invalid <- sum(!is.na(status) & !status %in% c("0", "1"))
  
  event_row <- data.frame(
    variable = variable,
    outcome = unname(pca_events[variable]),
    n_baseline_matched = n_baseline,
    n_with_event_row = n_linked,
    n_without_event_row = n_without_event_row,
    n_missing_status_in_event_rows = n_blank,
    n_invalid_status_in_event_rows = n_invalid,
    n_known = n_known,
    n_no = n_no,
    n_yes = n_yes,
    percent_yes_among_known = safe_percent(n_yes, n_known)
  )
  pca_event_summary <- rbind(pca_event_summary, event_row)
}

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(id_matching, file.path(output_dir, "00_id_matching.csv"), row.names = FALSE)
write.csv(pca_event_summary, file.path(output_dir, "00_pca_event_summary.csv"), row.names = FALSE)

data <- raw

binary_vars <- c("exall", "expvd", endpoints$variable)
numeric_vars <- c("fuptt", endpoints$time_variable)
category_vars <- c(binary_vars, "strktype", "dthtype")

label_category <- function(x, codes, labels) {
  result <- as.character(factor(x, levels = codes, labels = labels))
  result[!is.na(x) & is.na(result)] <- "Unrecognized"
  result[is.na(x)] <- "Missing"
  result <- factor(
    result,
    levels = c(labels, "Missing", "Unrecognized")
  )
  return(result)
}

for (variable in binary_vars) {
  data[[variable]] <- label_category(
    raw[[variable]],
    codes = c("0", "1"),
    labels = c("No", "Yes")
  )
}

stroke_labels <- c(
  "Subarachnoid hemorrhage",
  "Intraparenchymal hemorrhage",
  "Other hemorrhage",
  "Brain infarction",
  "Other stroke type",
  "Unknown stroke type"
)

data$strktype <- label_category(
  raw$strktype,
  codes = c("1", "2", "3", "4", "5", "9"),
  labels = stroke_labels
)

death_labels <- c(
  "Atherosclerotic coronary heart disease",
  "Stroke",
  "Other atherosclerotic disease",
  "Other cardiovascular disease",
  "Non-cardiovascular disease",
  "Unknown: no death certificate",
  "Non-cardiovascular: ineligible for review",
  "Pending adjudication"
)

data$dthtype <- label_category(
  raw$dthtype,
  codes = c("1", "2", "3", "4", "5", "6", "9", "999"),
  labels = death_labels
)

quality <- data.frame(
  variable = names(raw),
  missing = colSums(is.na(raw)),
  unrecognized_code = 0L,
  explicit_unknown_or_pending = 0L,
  nonnumeric_or_nonfinite = 0L,
  negative_days = 0L,
  noninteger_days = 0L,
  row.names = NULL
)

for (variable in category_vars) {
  quality_row <- match(variable, quality$variable)
  quality$unrecognized_code[quality_row] <- sum(
    data[[variable]] == "Unrecognized"
  )
}

stroke_row <- match("strktype", quality$variable)
death_row <- match("dthtype", quality$variable)
quality$explicit_unknown_or_pending[stroke_row] <- sum(
  raw$strktype == "9",
  na.rm = TRUE
)
quality$explicit_unknown_or_pending[death_row] <- sum(
  raw$dthtype %in% c("6", "999")
)

for (variable in numeric_vars) {
  values <- suppressWarnings(as.numeric(raw[[variable]]))
  quality_row <- match(variable, quality$variable)
  
  conversion_invalid <- !is.na(raw[[variable]]) & !is.finite(values)
  negative_days <- is.finite(values) & values < 0
  noninteger_days <- is.finite(values) &
    values >= 0 &
    values != floor(values)
  
  quality$nonnumeric_or_nonfinite[quality_row] <- sum(conversion_invalid)
  quality$negative_days[quality_row] <- sum(negative_days)
  quality$noninteger_days[quality_row] <- sum(noninteger_days)
  
  invalid_values <- !is.finite(values) |
    values < 0 |
    values != floor(values)
  
  values[invalid_values] <- NA_real_
  data[[variable]] <- values
}

quality$invalid <- quality$unrecognized_code +
  quality$nonnumeric_or_nonfinite +
  quality$negative_days +
  quality$noninteger_days

quality$missing_percent <- 100 * quality$missing / nrow(data)
quality$invalid_percent <- 100 * quality$invalid / nrow(data)

ids <- raw$subject_id[!is.na(raw$subject_id)]
duplicate_rows <- duplicated(ids) | duplicated(ids, fromLast = TRUE)

overview <- data.frame(
  metric = c(
    "Total records",
    "Unique nonmissing IDs",
    "Records with missing ID",
    "Records with repeated ID",
    "Extra occurrences of an ID",
    "Repeated rows across selected variables",
    "exall=0",
    "exall=1",
    "exall missing or invalid",
    "expvd=0",
    "expvd=1",
    "expvd missing or invalid"
  ),
  value = c(
    nrow(data),
    length(unique(ids)),
    sum(is.na(raw$subject_id)),
    sum(duplicate_rows),
    sum(duplicated(ids)),
    sum(duplicated(raw)),
    sum(data$exall == "No"),
    sum(data$exall == "Yes"),
    sum(!data$exall %in% c("No", "Yes")),
    sum(data$expvd == "No"),
    sum(data$expvd == "Yes"),
    sum(!data$expvd %in% c("No", "Yes"))
  )
)

exam_label <- "Events through 2022 in the Exam 1 T2D cohort"
main_group <- "exall"
group_levels <- c("No exclusion", "Excluded")

data$Analysis_Stratum <- label_category(
  raw$exall,
  codes = c("0", "1"),
  labels = group_levels
)

strata_vars <- c("exall", "expvd")
outcome_vars <- endpoints$variable

outcome_known <- list()
outcome_positive <- list()

for (variable in outcome_vars) {
  outcome_known[[variable]] <- c("No", "Yes")
  outcome_positive[[variable]] <- "Yes"
}

group_colors <- c(
  "No exclusion" = "#0072B2",
  Excluded = "#D55E00"
)


correlation_vars <- c("mi", "strk", "chf", "pvd", "cvdh", "dth")

association_data <- data.frame(row.names = seq_len(nrow(raw)))

for (variable in correlation_vars) {
  values <- rep(NA_real_, nrow(raw))
  values[raw[[variable]] %in% "0"] <- 0
  values[raw[[variable]] %in% "1"] <- 1
  association_data[[variable]] <- values
}

selected_pairs <- list(
  c("mi", "strk"),
  c("mi", "chf"),
  c("strk", "chf"),
  c("pvd", "cvdh"),
  c("cvdh", "dth"),
  c("chf", "dth")
)

binary_correlations <- TRUE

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

followup_summary <- data.frame(
  variable = "fuptt",
  units = "days",
  numeric_stats(data$fuptt)
)

frequency_table <- function(x, variable, denominator_label) {
  counts <- table(x, useNA = "no")
  number_of_records <- length(x)
  
  if (number_of_records > 0) {
    percentages <- 100 * as.integer(counts) / number_of_records
  } else {
    percentages <- NA_real_
  }
  
  result <- data.frame(
    variable = variable,
    category = names(counts),
    n = as.integer(counts),
    denominator = number_of_records,
    percent = percentages,
    denominator_label = denominator_label,
    row.names = NULL
  )
  
  return(result)
}

prebase <- raw$prebase
prebase[is.na(prebase)] <- "Missing"

baseline_summary <- rbind(
  frequency_table(data$exall, "exall", "All records"),
  frequency_table(data$expvd, "expvd", "All records"),
  frequency_table(prebase, "prebase", "All records")
)

event_summary <- data.frame()
time_summary <- data.frame()
consistency <- data.frame()

for (i in seq_len(nrow(endpoints))) {
  event_variable <- endpoints$variable[i]
  time_variable <- endpoints$time_variable[i]
  endpoint_label <- endpoints$label[i]
  
  status <- data[[event_variable]]
  event_time <- data[[time_variable]]
  
  included_records <- data$exall == "No"
  
  if (event_variable == "pvd") {
    included_records <- included_records & data$expvd == "No"
    subset_label <- "exall=0 and expvd=0"
  } else {
    subset_label <- "exall=0"
  }
  
  for (scope in c("All records", subset_label)) {
    if (scope == "All records") {
      rows <- rep(TRUE, nrow(data))
    } else {
      rows <- included_records
    }
    
    counts <- table(status[rows])
    number_no <- as.integer(counts["No"])
    number_yes <- as.integer(counts["Yes"])
    number_known <- number_no + number_yes
    
    if (number_known > 0) {
      percent_yes <- 100 * number_yes / number_known
    } else {
      percent_yes <- NA_real_
    }
    
    event_row <- data.frame(
      variable = event_variable,
      endpoint = endpoint_label,
      scope = scope,
      n_records = sum(rows),
      no = number_no,
      yes = number_yes,
      missing = as.integer(counts["Missing"]),
      invalid = as.integer(counts["Unrecognized"]),
      n_known = number_known,
      percent_yes_among_known = percent_yes
    )
    
    event_summary <- rbind(event_summary, event_row)
  }
  
  for (event_status in levels(status)) {
    rows <- status == event_status
    
    if (event_status == "Yes") {
      time_interpretation <- "Time to event among recorded events"
    } else {
      time_interpretation <- paste(
        "Supplied endpoint time;",
        "do not assume complete observation"
      )
    }
    
    time_row <- data.frame(
      endpoint = endpoint_label,
      time_variable = time_variable,
      event_status = event_status,
      n_records = sum(rows),
      units = "days",
      interpretation = time_interpretation,
      numeric_stats(event_time[rows])
    )
    
    time_summary <- rbind(time_summary, time_row)
  }
  
  yes_without_time <- sum(status == "Yes" & is.na(event_time))
  no_without_time <- sum(status == "No" & is.na(event_time))
  yes_at_day_zero <- sum(
    status == "Yes" & event_time == 0,
    na.rm = TRUE
  )
  event_followup_pairs <- sum(
    status == "Yes" &
      !is.na(event_time) &
      !is.na(data$fuptt)
  )
  event_after_followup <- sum(
    status == "Yes" & event_time > data$fuptt,
    na.rm = TRUE
  )
  
  if (event_variable == "dth") {
    event_death_pairs <- NA_integer_
    event_after_death <- NA_integer_
  } else {
    event_death_pairs <- sum(
      status == "Yes" &
        data$dth == "Yes" &
        !is.na(event_time) &
        !is.na(data$dthtt)
    )
    event_after_death <- sum(
      status == "Yes" &
        data$dth == "Yes" &
        event_time > data$dthtt,
      na.rm = TRUE
    )
  }
  
  consistency_row <- data.frame(
    endpoint = endpoint_label,
    yes_without_valid_time = yes_without_time,
    no_without_valid_time = no_without_time,
    yes_at_day_zero = yes_at_day_zero,
    event_and_followup_pairs = event_followup_pairs,
    event_after_most_recent_followup = event_after_followup,
    nondeath_event_and_death_pairs = event_death_pairs,
    nondeath_event_after_death = event_after_death
  )
  
  consistency <- rbind(consistency, consistency_row)
}

type_summary <- rbind(
  frequency_table(
    data$strktype[data$strk == "Yes"],
    "strktype",
    "Records with strk=1"
  ),
  frequency_table(
    data$dthtype[data$dth == "Yes"],
    "dthtype",
    "Records with dth=1"
  )
)

type_consistency <- data.frame(
  check = c(
    "Stroke type present with strk=0",
    "Death type present with dth=0",
    "Stroke recorded but stroke type missing",
    "Death recorded but death type missing"
  ),
  n = c(
    sum(data$strk == "No" & !is.na(raw$strktype)),
    sum(data$dth == "No" & !is.na(raw$dthtype)),
    sum(data$strk == "Yes" & is.na(raw$strktype)),
    sum(data$dth == "Yes" & is.na(raw$dthtype))
  )
)

focus_vars <- c("mi", "strk", "chf", "pvd", "cvdh", "dth")
cooccurrence <- data.frame()
endpoint_pairs <- combn(focus_vars, 2, simplify = FALSE)

for (pair in endpoint_pairs) {
  status_a <- data[[pair[1]]]
  status_b <- data[[pair[2]]]
  
  known_records <- status_a %in% c("No", "Yes") &
    status_b %in% c("No", "Yes")
  
  number_known <- sum(known_records)
  number_both_yes <- sum(
    known_records &
      status_a == "Yes" &
      status_b == "Yes"
  )
  
  if (number_known > 0) {
    percent_both_yes <- 100 * number_both_yes / number_known
  } else {
    percent_both_yes <- NA_real_
  }
  
  cooccurrence_row <- data.frame(
    endpoint_a = pair[1],
    endpoint_b = pair[2],
    n_both_known = number_known,
    n_both_yes = number_both_yes,
    percent_both_yes = percent_both_yes
  )
  
  cooccurrence <- rbind(cooccurrence, cooccurrence_row)
}

supplemental_tables <- list(
  "09_followup.csv" = followup_summary,
  "09_exclusions.csv" = baseline_summary,
  "09_events.csv" = event_summary,
  "09_event_times.csv" = time_summary,
  "09_timing_flags.csv" = consistency,
  "09_event_types.csv" = type_summary,
  "09_type_flags.csv" = type_consistency,
  "09_cooccurrence.csv" = cooccurrence
)

supplemental_tables[["09_dataset_overview.csv"]] <- dataset_overview
supplemental_tables[["09_quality_details.csv"]] <- quality_details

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
  subject_id = "Participant ID",
  fuptt = "Follow-up time",
  prebase = "Pre-baseline event type",
  exall = "Pre-baseline event exclusion",
  expvd = "Pre-baseline PVD exclusion",
  strktype = "Stroke type",
  dthtype = "Cause of death"
)
variable_labels[endpoints$variable] <- endpoints$label
variable_labels[endpoints$time_variable] <- paste(endpoints$label, "follow-up")

axis_labels <- variable_labels
axis_labels["fuptt"] <- "Time to most recent follow-up (days)"
axis_labels[endpoints$time_variable] <- paste(
  "Time to", endpoints$label, "or end of 2022 (days)"
)

outcome_labels <- variable_labels[endpoints$variable]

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

