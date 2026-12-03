# Multi-Omics Approach to Identify Etiological Subtypes of Type 2 Diabetes in MESA

Code for the report *Multi-Omics Approach to Identify Etiological Subtypes of Type 2 Diabetes in MESA*
(Gutierrez, Wang, Geng; client Dr. Alexis Wood; December 2026).

The analysis has two parts:

1. **Molecule selection** (report Sections 3.1, 4.1). Among 3,463 MESA participants without diabetes at Exam 1, one
   pooled logistic regression per molecule (3,729 proteins and metabolites) relates its Exam 1 level to new diabetes
   at Exam 5 or 6. Molecules with p < 0.05 / 3,729 are selected: 648 (375 proteins, 273 metabolites).
2. **Supervised PCA** (report Sections 3.2, 4.2). In participants with T2D at Exams 1, 5 and 6, supervised principal
   component regression (R package `gspcr`) relates the selected molecules to nine outcomes, separately for proteins
   and metabolites: 3 exams x 2 molecule types x 9 outcomes = 54 models, evaluated by nested cross-validation.

## Quick start

```bash
Rscript install_packages.R     # once
Rscript run_all.R              # whole analysis, from the project folder (needs the MESA data: see Getting the data)
```

Or open `MESA_T2D_Project.Rproj` in RStudio (this sets the working directory to the project folder) and source
`run_all.R`. **Every script assumes the project folder is the working directory.**
`Rscript run_all.R --checks` also runs the optional descriptive data checks (step 0).

## Pipeline

| Step | Script(s) | Reads | Writes | Report |
|---|---|---|---|---|
| 0 (optional) | `scripts/0_omics_data_checks/run_all.R` | raw MESA files | `output/omics_data_checks/` (batches, missingness, skewness, PCA vs technical factors) | background for Section 2.2.2 |
| 1 | `scripts/1_molecule_selection/run_all.R` | raw MESA files | `output/molecule_selection/` (per-molecule results, counts, figures); `selected_proteins.csv`, `selected_metabolites.csv` in the data folder | Sections 3.1, 4.1; Tables 2, 4, 5, 6; Figure 2 |
| 2 | `scripts/2_t2d_cohort/build_t2d_cohort.R` | raw MESA files + step 1 lists | `output/patient_outcomes/*_T2D_Only.csv` (9 outcomes per exam); `filtered/` in the data folder (selected molecules per exam, T2D participants) | Section 2.2.1 |
| 3a | `scripts/3_supervised_pca/run_supervised_pca.R` | step 2 files | `output/supervised_pca/exam_<1,5,6>_<proteomics,metabolomics>/` | Sections 3.2, 4.2; Figure 4 (weights, stability) |
| 3b | `scripts/3_supervised_pca/summarize_models.R` | step 3a summaries | `output/supervised_pca/model_performance*.csv`, `model_performance.png` | Table 7, Figure 3, the 26-of-54 count |

Each step folder has its own README with details (definitions, file contents, how to rerun one part).

- **Step 1** (`scripts/1_molecule_selection/`): `load.R` reads the data and defines the 3,729 tested molecules;
  `1_population.R` builds the 3,463-person, 5,609-row interval data; `2_molecules.R` log2-transforms metabolites and
  standardizes; `3_fit_models.R` fits the models (Equation 1) and applies the Bonferroni rule; `4_summaries.R` and
  `5_figures.R` make the tables and the volcano plot; `6_export_selected.R` writes the two selection lists for step 2.
  Results: `output/molecule_selection/tables/step1_results.csv` (one row per molecule) and `step1_summary.txt`.
- **Step 2** (`scripts/2_t2d_cohort/`): the outcome definitions are in `MESA_Metadata_Functions.R`, the T2D group
  (746 at Exam 1 plus later new cases) and the per-exam molecule files in `MESA_Omics_Functions.R`.
- **Step 3a** settings (exams, outcomes, missing-data cutoff of 20%, 5-fold inner CV, 10 thresholds, 1-3 PCs,
  2 x 5-fold outer CV, 100 stability subsamples of 80%, stability cut 70%) are in the SETTINGS block at the top of
  `run_supervised_pca.R`.

## Getting the data

**No data are included in this repository.** MESA clinical, proteomic and metabolomic data are sensitive
participant-level data, released only to approved researchers under a MESA data use agreement (DUA). Each person who
runs this code needs their own approved access; do not copy the files to anyone not covered by the DUA, and never
commit them to git.

### 1. Request access

- **Clinical data and events** (SHARe files): through the MESA Coordinating Center (https://www.mesa-nhlbi.org,
  "Research with MESA") or NHLBI BioLINCC / dbGaP (MESA SHARe, phs000209).
- **Olink proteomics and LC-MS metabolomics** (TOPMed omics in MESA): through the MESA Coordinating Center's omics
  data request (the Olink 3K release of 2025-12-10 and the "PilotX01" metabolomics release were used here).

### 2. Files needed

| What | File(s) | Used by | MESA variables read |
|---|---|---|---|
| Exam 1 clinical | `SHARe_MesaExam1Main_DS.txt` | steps 0-2 | `subject_id`, `sex1`, `age1c`, `race1c`, `site1c`, `bmi1c`, `dm031c`, `dmtype1c`, `glucos1c`, `inslnr1t`, `kdnydis1`, `diabet1`, `dbpreg1` |
| Exam 5 clinical | `SHARe_MesaExam5Main_DS.txt` | steps 1-2 | `subject_id`, `sex1`, `age5c`, `bmi5c`, `dm035c`, `glucose5`, `hba1c5`, `insulin5`, `insln5c`, `ohga5c`, `e15dyc`, `kdnydis5`, `kdnyf5`, `diab5` |
| Exam 6 clinical | `SHARe_MesaExam6Main_DS.txt` | steps 1-2 | `subject_id`, `sex1`, `age6c`, `bmi6c`, `dm036c`, `glucose6`, `hba1c6`, `insulin6`, `insln6c`, `ohga6c`, `e16dyc`, `fastingsample6`, `kdnydis6`, `kdnyf6`, `diab6` |
| Events through 2022 | `SHARe_MesaEventsThruYear2022_DS.txt` | step 2 | `subject_id`, `mi`, `chdh`, `chf`, `strk`, `dth` and their days-to-event `*tt` |
| Olink proteins (all exams) | `Proteomics_Olink_3K_SIDNO_All_20251210/MESA_TOPMed_Protein_Clean_All_SIDNO_2025-11-11.csv` and `.../MESA_TOPMed_Protein_Mapping_2025-11-11.csv` | steps 0-2 | `sidno`, `Exam`, `Batch`, one NPX column per OlinkID; mapping: `OlinkID`, `Assay`, `Panel` |
| Metabolomics, 4 methods x Exams 1, 5, 6 | 12 folders `MesaMetabolomics_PilotX01_<method>_E<exam>/` (method: `HILIC_Pos`, `Amide_Neg`, `C8_Pos`, `C18_Neg`), each with a `*_Data_*` file and a `*SampleInfo*` file | steps 0-2 | data: `Metabolite`, `Compound_ID_X01` (or `MRM_Transition`), `HMDB_ID`, one column per sample `TOM_ID`; sample info: `TOM_ID`, `subject_id`, `Project` |

The `.txt` files are the tab-separated `_DS` (data set) files exactly as MESA delivers them; keep the delivered file
and folder names. The data dictionaries (`*_DD.*`) are not needed to run the code but explain every variable.

### 3. Put the files in one folder

Either inside the project as `data/` (git-ignored), or, preferably for sensitive data, anywhere outside the project:

```
<MESA data folder>/
  SHARe_MesaExam1Main_DS.txt
  SHARe_MesaExam5Main_DS.txt
  SHARe_MesaExam6Main_DS.txt
  SHARe_MesaEventsThruYear2022_DS.txt
  Proteomics_Olink_3K_SIDNO_All_20251210/
      MESA_TOPMed_Protein_Clean_All_SIDNO_2025-11-11.csv
      MESA_TOPMed_Protein_Mapping_2025-11-11.csv
  MesaMetabolomics_PilotX01_HILIC_Pos_E1/   ..._Amide_Neg_E1/   ..._C8_Pos_E1/   ..._C18_Neg_E1/
  MesaMetabolomics_PilotX01_HILIC_Pos_E5/   ..._Amide_Neg_E5/   ..._C8_Pos_E5/   ..._C18_Neg_E5/
  MesaMetabolomics_PilotX01_HILIC_Pos_E6/   ..._Amide_Neg_E6/   ..._C8_Pos_E6/   ..._C18_Neg_E6/
```

The folder layout MESA ships also works: each SHARe file in its own folder (`SHARe_MesaExam1Main/SHARe_MesaExam1Main_DS.txt`)
and the Exam 1 metabolomics folders inside `MesaMetabolomics_PilotX01_Exam1/`.

### 4. Point the code at the folder

If the files are in `data/` inside the project, nothing to set. Otherwise set `MESA_DATA_DIR` before running:

```bash
MESA_DATA_DIR=/secure/path/to/mesa Rscript run_all.R
```

In RStudio, run `Sys.setenv(MESA_DATA_DIR = "/secure/path/to/mesa")` before sourcing `run_all.R`.
`run_all.R` stops with a message if the folder does not exist, and each step stops and names the file it cannot find.

### Files the pipeline creates

These hold participant-level or derived data. They are git-ignored; keep them where your DUA allows and delete
them when no longer needed.

| File | Where | Contents |
|---|---|---|
| `selected_proteins.csv`, `selected_metabolites.csv` | data folder | the 648 selected molecules (molecule list only) |
| `filtered/` | data folder | selected molecules for each T2D participant at Exams 1, 5, 6 |
| `*_T2D_Only.csv` | `output/patient_outcomes/` (or `$MESA_OUTCOMES_DIR`) | the nine outcomes per T2D participant |
| everything else in `output/` | `output/` | per-molecule and per-model results, figures, counts; no participant rows |

To keep the outcome tables outside the project too, also set `MESA_OUTCOMES_DIR` to a folder next to the data.

## Software

R 4.6.1 with data.table 1.18.6.1, ggplot2 4.0.3, patchwork 1.3.2, irlba 2.4.1 (step 0 only), gspcr 0.9.5,
readr 2.2.0, dplyr 1.2.1, and parallel (base R). `install_packages.R` installs whatever is missing and prints the
versions in use; `run_all.R` writes the full session details to `output/sessionInfo.txt`. Other recent versions
should give the same results; `gspcr` is the one most worth pinning.

The model fits use `parallel::mclapply`, which forks processes; on Windows the scripts fall back to one core
(slower, same results for step 1).

## Reproducibility notes

- **Step 1 is deterministic** (no random numbers). Its fits take about a minute on 8 cores.
  A correct run reproduces the report's counts, which `output/molecule_selection/step1_summary.txt` lists: 3,463
  people, 5,609 rows, 571 new cases (372 + 199), 3,729 molecules tested, 648 selected (375 proteins, 273
  metabolites), all 3,729 models converged.
- **Step 3a uses random numbers** (CV folds, subsamples) with a fixed seed (`seed = 4`, set before each exam x omic
  run, with `RNGkind("L'Ecuyer-CMRG")`). The held-out R2/AUC and the final models are reproducible on any machine. The
  stability frequencies are computed in parallel and can differ slightly with the number of cores; to make them
  identical across machines set the same core count everywhere, e.g. `MESA_CORES=7 Rscript run_all.R`.
  Step 3a is by far the slowest step (mostly the 100 stability refits per model).
- No values are imputed anywhere; each step documents which participants and molecules it drops and why.
- Rerunning step 1 replaces `selected_*.csv` in the data folder; the previous lists are kept as `selected_*.previous.csv`.

## Report items not produced by these scripts

The following report items were computed outside the scripts in this repository and are not regenerated by
`run_all.R`. The inputs they need are produced by the pipeline:

- Table 1 (baseline medians and event percentages in the 746 T2D participants): from
  `output/patient_outcomes/Exam_1_Patient_Outcomes_T2D_Only.csv` and `Thru_Year_2022_Patient_Outcomes_T2D_Only.csv`.
- Figure 1 and the skewness/missingness figures in Section 2.2.2, and Table 3 (batch characteristics), restricted to
  the 3,463-person screening sample. Step 0 computes the same quantities on the wider 5,925-person sample, so its
  numbers differ slightly from the report.
- Figure 4b (death model odds ratios compared between Exams 1 and 5): from the
  `Proteomics_DEATH_molecules.csv` files of `exam_1_proteomics` and `exam_5_proteomics`.
- The shuffled-outcome check (held-out AUC 0.49).

## Layout

```
run_all.R               runs the pipeline
install_packages.R      installs the R packages
scripts/
  0_omics_data_checks/  optional descriptive checks of the Exam 1 omics data
  1_molecule_selection/ step 1
  2_t2d_cohort/         step 2
  3_supervised_pca/     step 3
data/                   optional place for the MESA files (not in git; see Getting the data)
output/                 created by the run (not in git)
```
