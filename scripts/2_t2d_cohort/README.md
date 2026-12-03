# Clinical outcome tables and T2D omics selection

Run from the project folder, after Step 1 (`scripts/1_molecule_selection`) has written `data/selected_proteins.csv`
and `data/selected_metabolites.csv`. Here `data/` means the MESA data folder: `data/` in the project, or
`$MESA_DATA_DIR` if set (see "Getting the data" in the top-level README.md):

```bash
Rscript scripts/2_t2d_cohort/build_t2d_cohort.R
```

Outcome tables go to `output/patient_outcomes/`, molecule files to
`data/filtered/` (both participant-level, not in git). Outcome definitions live in `MESA_Metadata_Functions.R`, the
sample selection and molecule filtering in `MESA_Omics_Functions.R`. Variables are read by their MESA codes.

## T2D selection (build_t2d_cohort.R)

**The T2D group** follows Step 1 (molecule selection) exactly, so the counts match its logs:

- **Already T2D at Exam 1 (746):** MESA ADA status `dm031c` 2 or 3, not flagged type 1 (`dmtype1c` != 1), with Olink
  and all four metabolomics methods at Exam 1.
- **New cases (608):** `dm031c` 0 or 1 with the same omics at Exam 1, a diabetes status at Exam 5 or 6, and `dm035c`
  2 or 3 (new at Exam 5) or else `dm036c` 2 or 3 (new at Exam 6).

Once someone has T2D they count as having it at every later exam: the Exam 1 files hold the 746, Exam 5 adds the new
cases at Exam 5, and Exam 6 adds the new cases at Exam 6. Each exam keeps those **with a proteomics or metabolomics
sample at that exam** (`selection_counts.csv` says how many of each group that is). The script warns if the group
differs from Step 1's 746 and 608. The broader `DIABETES` definition below is computed for every participant
but does not select anyone here.
Each exam's outcome table and molecule files hold the same people.

Every exam's outcome table has the same columns, set by `OUTCOME_FAMILIES` in `MESA_Omics_Functions.R`:

| Column | Family | Source at that exam |
|---|---|---|
| `BMI (KG/M^2)` | gaussian | `bmi1c`, `bmi5c`, `bmi6c` |
| `FASTING GLUCOSE, CALIBRATED (MG/DL)` | gaussian | `glucos1c` (calibrated to Exams 5/6), `glucose5`, `glucose6` |
| `FASTING INSULIN (MU/L, EXAM 5 SCALE)` | gaussian | `inslnr1t` (rescaled to Exam 5), `insulin5`, `insulin6` |
| `KIDNEY DISEASE` | binomial | that exam's kidney disease (below) |
| `MYOCARDIAL INFARCTION`, `CORONARY HEART DISEASE (HARD)`, `CONGESTIVE HEART FAILURE`, `STROKE`, `DEATH` | binomial | events through 2022 (the same in every exam's table) |

Exams 5 and 6 glucose and insulin carry the Exam 1 names because they are the reference scale the Exam 1 values were
calibrated to, so the three exams are comparable.

| File | Contents |
|---|---|
| `output/patient_outcomes/Exam_<1,5,6>_Patient_Outcomes_T2D_Only.csv` | `SHARE ID NUMBER` + the columns above, people kept at that exam |
| `output/patient_outcomes/Thru_Year_2022_Patient_Outcomes_T2D_Only.csv` | events with days to event, everyone kept at any exam |
| `data/filtered/proteins_E<exam>.csv` | `sidno` + the 375 selected Olink proteins (NPX, already log2); people with proteins |
| `data/filtered/metabolites_E<exam>.csv` | `subject_id` + the 273 selected metabolites (zeros/negatives missing, log2); people with metabolites |
| `data/filtered/samples_E<exam>.csv` | `subject_id`, Olink batch, metabolomics project, has_proteins, has_metabolites, `t2d_first_seen_exam` (1, 5 or 6) |
| `data/filtered/molecule_key.csv` | molecule ID -> name, type, panel/method, Step 1 BMI label and direction |
| `data/filtered/selection_counts.csv` | per exam: T2D by that exam and how many kept (with a sample), split into the Exam 1 group and the new cases at Exams 5 and 6; kept with proteins / metabolites / both |
| `data/filtered/not_found.csv` | only if a selected metabolite is missing from an exam's files |

Metabolites are matched by name + compound ID (row order differs between exams). QC and pooled samples (no
`subject_id`) are left out. Missing values stay missing; nothing is filled in.

The script **stops** and says what is missing if, for any exam, a metabolomics folder or sample-info file is absent, the
sample info cannot link samples to people, there is no diabetes status, or no one in the T2D group has a sample.

Values are kept as measured: no outliers removed, no winsorizing, no transformation.

## Outcomes

| Outcome | Exam 1 | Exam 5 | Exam 6 |
|---|---|---|---|
| Sex (0 = female, 1 = male) | `sex1` | `sex1` | `sex1` |
| Age (years) | `age1c` | `age5c` | `age6c` |
| BMI (kg/m2) | `bmi1c` | `bmi5c` | `bmi6c` |
| Fasting glucose (mg/dl) | `glucos1c`, calibrated to the later exams | `glucose5` | `glucose6` |
| HbA1c (%) | not measured | `hba1c5` | `hba1c6` |
| Fasting insulin (mU/L) | `inslnr1t`, rescaled to the Exam 5 assay | `insulin5` | `insulin6` |
| Kidney disease | `kdnydis1` (self-report) | `kdnydis5` or kidney failure `kdnyf5` | `kdnydis6` (doctor told) or kidney failure `kdnyf6` |
| Diabetes, and how identified | see below | see below | see below |

Age and BMI are kept as numbers; their category versions were dropped.
Glucose, HbA1c and insulin are kept as separate columns: they don't always agree, and the patterns may be informative.
Kidney disease is 1 if any source says yes (self-reported or doctor-diagnosed), 0 if none says yes and one says no,
and missing for "don't know" (code 9) only.
Exam 6 also has `FASTING SAMPLE (8+ HOURS)`: glucose and insulin from a non-fasting sample are kept, so use this
column to leave them out if needed.

Events through 2022 (adjudicated), each a yes/no column plus days to the event (or to the end of 2022):

| Outcome | Variable | Note |
|---|---|---|
| Myocardial infarction | `mi` | |
| Coronary heart disease, hard | `chdh` | MI, resuscitated cardiac arrest, CHD death. Overlaps MI. |
| Congestive heart failure | `chf` | |
| Stroke | `strk` | kept apart from the heart outcomes |
| Death | `dth` | all causes, its own outcome |

The broad cardiovascular-disease composites (`cvdh`, `cvda`), all-CHD (`chda`) and revascularization were dropped to
keep the heart outcomes specific.

## Diabetes

Diabetes is treated as type 2 (imperfect, but reasonable here). At each exam a person has diabetes if any of these
holds, and `DIABETES IDENTIFIED BY` records the most specific one:

1. `glucose or HbA1c`: fasting glucose >= 126 mg/dl, HbA1c >= 6.5% (Exams 5, 6), or untreated diabetes by the MESA
   2003 ADA algorithm (`dm03xc` = 2). These are the most clearly type 2.
2. `medication`: treated diabetes by the MESA algorithm (`dm03xc` = 3) with glucose and HbA1c below the cut-offs.
3. `report`: self-report (Exam 1 `diabet1`, not counting diabetes only during pregnancy; Exam 5 `diab5`, diabetes since
   the last visit) or doctor's report (Exam 6 `diab6`).

Medication or report alone cannot tell type 1 from type 2. `MESA TYPE 1 DIABETES FLAG` (Exam 1, `dmtype1c` = 1) is
kept so those people can be left out in a sensitivity analysis. At Exam 6 the glucose cut-off only applies to fasting
samples.

The T2D group uses these rules at Exams 1, 5 and 6 and keeps the earliest exam where diabetes is seen. This replaces
the earlier rules (`DIABETES TYPE == 2` at Exam 1; then diabetes at Exam 1 only; then diabetes at each exam
separately).
