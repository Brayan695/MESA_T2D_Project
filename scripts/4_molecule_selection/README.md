# Step 1: molecule selection

One pooled logistic regression (discrete-time survival) per molecule on the discovery population with follow-up,
selection by the Bonferroni threshold in the model without BMI, and a BMI-dependent / BMI-independent label from the
model with BMI. One script per step. Every script writes per-molecule tables, counts and figures only; no
participant-level data leave R.

| File | What it does | Writes |
|---|---|---|
| `setup.R` | packages, arguments, constants (`ALPHA` = 0.05 for Bonferroni, `FDR_CUT` = 0.05 for the reference count), helpers | output folders |
| `load.R` | reads Exam 1, 5, 6 clinical files and the omics (same reader as the EDA); molecule sets on the EDA population: complete proteins (2,882), metabolites named, no internal standards, in all three projects (847) | `summary/0_overview.txt` |
| `1_population.R` | Step 1 population (3,463 people, 571 new cases) and the person-interval rows (5,609): intervals Exam 1 to 5 and Exam 5 to 6, length, event, Exam 1 covariates, batch | `summary/1_population.txt` |
| `2_molecules.R` | molecule matrix for the Step 1 people: NPX as is; metabolites zeros/negatives to missing, log2; standardized per SD; per-molecule description table | `summary/2_molecules.txt` |
| `3_fit_models.R` | fits the main model and the BMI model for every molecule; p, FDR, OR, CI, Bonferroni flags, selection and BMI label | `tables/step1_results.csv`, `summary/3_fit_models.txt` |
| `4_summaries.R` | counts by data type and method, attenuation, top 20 lists, branched-chain amino acid check, proteins by panel | `tables/step1_counts.csv`, `summary/4_summaries.txt` |
| `5_figures.R` | volcano plot and top-25 plots | `figures/step1_volcano.png`, `figures/step1_top25.png` |
| `run_all.R` | runs everything above in order and joins the summaries | `step1_summary.txt` |

## Run

Whole pipeline (from the project folder; the fits take about a minute on 8 cores):

```bash
Rscript scripts/4_molecule_selection/run_all.R data output/molecule_selection
```

Steps 4 and 5 can be rerun on their own from the saved results, without refitting:

```bash
Rscript scripts/4_molecule_selection/5_figures.R data output/molecule_selection
```

Steps 1 to 3 run on their own too; each loads what it needs first.

## Changing the selection rule

`3_fit_models.R` sets `res[, selected := bonferroni_main]`. The table also carries `fdr5_main`, `fdr5_bmi` and
`bonferroni_bmi`, so another rule is a one-line change there, then rerun steps 4 and 5.

## Needs

R with `data.table`, `ggplot2`, `patchwork`, `parallel`. Input folders under the project folder: `SHARe_MesaExam1Main`,
`SHARe_MesaExam5Main`, `SHARe_MesaExam6Main`, `Proteomics_Olink_3K_SIDNO_All_20251210`, `MesaMetabolomics_PilotX01_Exam1`.
