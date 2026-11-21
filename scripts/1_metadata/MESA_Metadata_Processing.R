#====================================================
# Clinical outcome tables, all participants
# Run from the project folder: Rscript scripts/1_metadata/MESA_Metadata_Processing.R
# Writes output/patient_outcomes/{Exam_1,Exam_5,Exam_6,Thru_Year_2022}_Patient_Outcomes.csv
# Definitions: scripts/1_metadata/README.md
#====================================================

source("scripts/1_metadata/MESA_Metadata_Functions.R")

data_dir = Sys.getenv("MESA_DATA_DIR", "data")
out_dir = Sys.getenv("MESA_OUTCOMES_DIR", file.path("output", "patient_outcomes"))

tables = build_all_outcomes(data_dir)
summarize_outcomes(tables)
print(write_outcomes(tables, out_dir))
