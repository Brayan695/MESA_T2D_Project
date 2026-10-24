# Created by use_targets().
# Follow the comments below to fill in this target script.
# Then follow the manual to check and run the pipeline:
#   https://books.ropensci.org/targets/walkthrough.html#inspect-the-pipeline

# Load packages required to define the pipeline:
library(targets)
# library(tarchetypes) # Load other packages as needed.

# Set target options:
tar_option_set(
  packages = c("tibble", 'readr', 'readxl', 'dplyr') # Packages that your targets need for their tasks.
  # format = "qs", # Optionally set the default storage format. qs is fast.
  #
  # Pipelines that take a long time to run may benefit from
  # optional distributed computing. To use this capability
  # in tar_make(), supply a {crew} controller
  # as discussed at https://books.ropensci.org/targets/crew.html.
  # Choose a controller that suits your needs. For example, the following
  # sets a controller that scales up to a maximum of two workers
  # which run as local R processes. Each worker launches when there is work
  # to do and exits if 60 seconds pass with no tasks to run.
  #
  #   controller = crew::crew_controller_local(workers = 2, seconds_idle = 60)
  #
  # Alternatively, if you want workers to run on a high-performance computing
  # cluster, select a controller from the {crew.cluster} package.
  # For the cloud, see plugin packages like {crew.aws.batch}.
  # The following example is a controller for Sun Grid Engine (SGE).
  #
  #   controller = crew.cluster::crew_controller_sge(
  #     # Number of workers that the pipeline can scale up to:
  #     workers = 10,
  #     # It is recommended to set an idle time so workers can shut themselves
  #     # down if they are not running tasks.
  #     seconds_idle = 120,
  #     # Many clusters install R as an environment module, and you can load it
  #     # with the script_lines argument. To select a specific verison of R,
  #     # you may need to include a version string, e.g. "module load R/4.3.2".
  #     # Check with your system administrator if you are unsure.
  #     script_lines = "module load R"
  #   )
  #
  # Set other options as needed.
)

# Run the R scripts in the R/ folder with your custom functions:
tar_source("MESA_Metadata_Functions.R")
# tar_source("other_functions.R") # Source other scripts as needed.

# Replace the target list below with your own:
list(
  
  # Exam 1
  tar_target(exam1_file, "./Datasets/SHARe_MesaExam1Main_DS.txt", format = "file"),
  tar_target(exam1_dd, "./Datasets/SHARe_MesaExam1Main_DD.xlsx", format = "file"),
  tar_target(exam1_outcomes,
             process_mesa_exam(exam1_file, exam1_dd, exam1_columns())),
  tar_target(exam1_csv,
             write_outcomes(exam1_outcomes, "./Exam_1_Patient_Outcomes.csv"),
             format = "file"),
  
  # Exam 5
  tar_target(exam5_file, "./Datasets/SHARe_MesaExam5Main_DS.txt", format = "file"),
  tar_target(exam5_dd, "./Datasets/SHARe_MesaExam5Main_DD.xlsx", format = "file"),
  tar_target(exam5_outcomes,
             process_mesa_exam(exam5_file, exam5_dd, exam5_columns(), key_col = "DS")),
  tar_target(exam5_csv,
             write_outcomes(exam5_outcomes, "./Exam_5_Patient_Outcomes.csv"),
             format = "file"),
  
  # Exam 6
  tar_target(exam6_file, "./Datasets/SHARe_MesaExam6Main_DS.txt", format = "file"),
  tar_target(exam6_dd, "./Datasets/SHARe_MesaExam6Main_DD.xls", format = "file"),
  tar_target(exam6_outcomes,
             process_mesa_exam(exam6_file, exam6_dd, exam6_columns())),
  tar_target(exam6_csv,
             write_outcomes(exam6_outcomes, "./Exam_6_Patient_Outcomes.csv"),
             format = "file"),
  
  # Other (events through 2022)
  tar_target(events_file, "./Datasets/SHARe_MesaEventsThruYear2022_DS.txt", format = "file"),
  tar_target(events_dd, "./Datasets/SHARe_MesaEventsThruYear2022_DD.xlsx", format = "file"),
  tar_target(events_outcomes,
             process_mesa_exam(events_file, events_dd, events_columns())),
  tar_target(events_csv,
             write_outcomes(events_outcomes, "./Thru_Year_2022_Patient_Outcomes.csv"),
             format = "file")
  
)
