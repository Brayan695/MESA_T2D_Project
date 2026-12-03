# Step 1: molecule selection

One pooled logistic regression per molecule, relating its Exam 1 level to new diabetes at Exam 5 or 6 among MESA
participants without diabetes at Exam 1. The model without BMI selects (Bonferroni threshold); the model with BMI
labels each selected molecule BMI-dependent or BMI-independent. Every script writes per-molecule tables, counts and
figures only; no participant-level data leave R.

3,729 molecules tested (2,882 Olink proteins, 847 named metabolites), 3,463 people, 571 new cases.
648 selected: 375 proteins, 273 metabolites.

Method: pooled logistic regression for interval data, D'Agostino et al., Stat Med 1990;9:1501-15.
Diabetes = glucose >= 126 mg/dl or diabetes medication, as in Bertoni et al., Diabetes Care 2010;33:804-10
(the dm03xc variables in the MESA files). Branched-chain amino acids are the positive control
(Wang et al., Nat Med 2011;17:448-53).

| File | What it does | Writes |
|---|---|---|
| `setup.R` | packages, arguments, constants (`ALPHA` = 0.05 for Bonferroni, `FDR_CUT` = 0.05 for the reference count), helpers | output folders |
| `load.R` | reads Exam 1, 5, 6 clinical files and the omics (same reader as the EDA); molecule sets on the EDA population: complete proteins (2,882), metabolites named, no internal standards, in all three projects (847) | `summary/0_overview.txt` |
| `1_population.R` | Step 1 population (3,463 people, 571 new cases) and the person-interval rows (5,609): intervals Exam 1 to 5 and Exam 5 to 6, length, event, Exam 1 covariates, batch | `summary/1_population.txt` |
| `2_molecules.R` | molecule matrix for the Step 1 people: NPX as is; metabolites zeros/negatives to missing, log2; standardized per SD; per-molecule description table | `summary/2_molecules.txt` |
| `3_fit_models.R` | fits the main model and the BMI model for every molecule; p, FDR, OR, CI, Bonferroni flags, selection and BMI label | `tables/step1_results.csv`, `summary/3_fit_models.txt` |
| `4_summaries.R` | counts by data type and method, attenuation, top 20 lists, branched-chain amino acid check, proteins by panel | `tables/step1_counts.csv`, `summary/4_summaries.txt` |
| `5_figures.R` | volcano plot and top-25 plots | `figures/step1_volcano.png`, `figures/step1_top25.png` |
| `6_export_selected.R` | the selected molecules as two lists for Step 2 (metabolites with the compound IDs needed to find them at Exams 5 and 6); an existing list is kept as `*.previous.csv` | `<data>/selected_proteins.csv`, `<data>/selected_metabolites.csv` |
| `run_all.R` | runs everything above in order and joins the summaries | `step1_summary.txt` |

## Run

Whole pipeline (from the project folder; the fits take about a minute on 8 cores):

```bash
Rscript scripts/1_molecule_selection/run_all.R data output/molecule_selection
```

Steps 4 and 5 can be rerun on their own from the saved results, without refitting:

```bash
Rscript scripts/1_molecule_selection/5_figures.R data output/molecule_selection
```

Steps 1 to 3 run on their own too; each loads what it needs first.

## Changing the selection rule

`3_fit_models.R` sets `res[, selected := bonferroni_main]`. The table also carries `fdr5_main`, `fdr5_bmi` and
`bonferroni_bmi`, so another rule is a one-line change there, then rerun steps 4 and 5.

## Needs

R with `data.table`, `ggplot2`, `patchwork`, `parallel`. Input files: see "Data" in the top-level README.md (flat or nested layouts both work).

## Output (in `output/molecule_selection/`)

    tables/step1_results.csv   one row per molecule: n, beta, SE, OR, 95% CI, p, FDR; the same with BMI;
                               attenuation (beta with BMI / beta without), selected, bmi_label
    tables/step1_counts.csv    selected by data type
    figures/step1_volcano.png  all molecules, red = selected (report Figure 2)
    figures/step1_top25.png    top 25 proteins and metabolites, OR with and without BMI
    step1_summary.txt          population counts, fits, top 20 lists, BCAA check, selected proteins by panel
    sessionInfo.txt            R and package versions of the run

`output/molecule_selection_reference/` holds the run used for the report (R 4.6.1, made in the earlier standalone
`MESA_molecule_selection` folder with the same model code). A rerun writes to `output/molecule_selection/` and should
give the same tables and figures (only the timings in the summary change), so the two can be compared directly.

The MESA input files are under the data use agreement. Pass them on only to people covered by it.

