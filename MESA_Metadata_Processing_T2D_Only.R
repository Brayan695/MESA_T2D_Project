library(readxl)
library(readr)
library(dplyr)

#====================================================
# Read MESA Data
#====================================================

exam1_labels = read_xlsx("./Datasets/SHARe_MesaExam1Main_DD.xlsx")
exam5_labels = read_xlsx("./Datasets/SHARe_MesaExam5Main_DD.xlsx")
exam6_labels = read_xls("./Datasets/SHARe_MesaExam6Main_DD.xls")
other_labels = read_xlsx("./Datasets/SHARe_MesaEventsThruYear2022_DD.xlsx")

exam1txt = read_tsv("./Datasets/SHARe_MesaExam1Main_DS.txt")
exam5txt = read_tsv("./Datasets/SHARe_MesaExam5Main_DS.txt")
exam6txt = read_tsv("./Datasets/SHARe_MesaExam6Main_DS.txt")
othertxt = read_tsv("./Datasets/SHARe_MesaEventsThruYear2022_DS.txt")

#====================================================
# Change Column Names
# Converts Variable Name to Variable Description
#====================================================

matched_names_1 = match(colnames(exam1txt), exam1_labels$VARNAME)
colnames(exam1txt) = exam1_labels$VARDESC[matched_names_1]

matched_names_5 = match(colnames(exam5txt), exam5_labels$DS)
colnames(exam5txt) = exam5_labels$VARDESC[matched_names_5]

matched_names_6 = match(colnames(exam6txt), exam6_labels$VARNAME)
colnames(exam6txt) = exam6_labels$VARDESC[matched_names_6]

matched_names = match(colnames(othertxt), other_labels$VARNAME)
colnames(othertxt) = other_labels$VARDESC[matched_names]

#====================================================
# Extract Outcomes of Interest
#====================================================

# T2D Participants Only

exam1txt = subset(exam1txt, `DIABETES TYPE` == 2)

exam5txt = subset(exam5txt, `SHARE ID NUMBER` %in% exam1txt$`SHARE ID NUMBER`)

exam6txt = subset(exam6txt, `SHARE ID NUMBER` %in% exam1txt$`SHARE ID NUMBER`)

othertxt = subset(othertxt, `SHARE ID NUMBER` %in% exam1txt$`SHARE ID NUMBER`)

# Outcomes of Interest

columns_exam_1 = c("SHARE ID NUMBER", "BIOLOGICAL SEX", "AGE", "AGE CATEGORIES",
                   "KIDNEY DISEASE: SELF-REPORT", "BODY MASS INDEX (KG)/(M^2)",
                   "BODY MASS INDEX, WHO CATEGORIES", "RHEUMATIC HEART DISEASE: SELF-REPORT")

columns_exam_5 = c("SHARE ID NUMBER", "GENDER", "AGE AT EXAM 5", "AGE CATEGORIES EXAM 5",
                   "KIDNEY DISEASE", "BODY MASS INDEX (KG/M^2)", "BODY MASS INDEX, WHO CATEGORIES",
                   "FASTING GLUCOSE (MG/DL)", "SERUM HEMOGLOBIN A1C", "SERUM INSULIN (MU/L)")

columns_exam_6 = c("SHARE ID NUMBER", "BIOLOGICAL SEX", "AGE AT EXAM 6", "AGE CATEGORIES EXAM 6",
                   "DOCTOR EVER TOLD PPT THEY HAVE: KIDNEY DISEASE", "BODY MASS INDEX (kg/m^2)",
                   "BODY MASS INDEX, WHO CATEGORIES", "FASTING GLUCOSE (mg/dl)", "SERUM HEMOGLOBIN A1C",
                   "SERUM INSULIN (mU/L)", "FASTING SAMPLE (FASTING DURATION 8 HOURS OR MORE)")

columns_other = c("SHARE ID NUMBER", "DEATH", "STROKE", "CORONARY HEART DISEASE (CHD), HARD",
                  "CORONARY HEART DISEASE (CHD), ALL", "CARDIOVASCULAR DISEASE (CVD), HARD",
                  "CARDIOVASCULAR DISEASE (CVD), ALL", "CORONARY REVASCULARIZATION",
                  "CONGESTIVE HEART FAILURE (CHF)")

exam1_outcomes = exam1txt[,columns_exam_1]

exam5_outcomes = exam5txt[,columns_exam_5]

exam6_outcomes = exam6txt[,columns_exam_6]

other_outcomes = othertxt[,columns_other]

#====================================================
# Save Outcome Files
#====================================================

write.csv(exam1_outcomes, "./Exam_1_Patient_Outcomes_T2D_Only.csv", row.names = F)

write.csv(exam5_outcomes, "./Exam_5_Patient_Outcomes_T2D_Only.csv", row.names = F)

write.csv(exam6_outcomes, "./Exam_6_Patient_Outcomes_T2D_Only.csv", row.names = F)

write.csv(other_outcomes, "./Thru_Year_2022_Patient_Outcomes_T2D_Only.csv", row.names = F)



