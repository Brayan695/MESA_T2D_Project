# Multi-omic Approach to Type 2 Diabetes (STAT 555 consulting project)

Code for the Rice University STAT 555 consulting project with Dr. Wood: finding subtypes of type 2 diabetes from blood **metabolomics** and **proteomics**, and testing whether they predict complications.

The real study data (MESA, via TOPMed) is not in this repository and none of the code here has been run on it. Until access is granted, we:

1. practiced the methods on the public **Stanford iPOP** data (about 100 people; Zhou et al. 2019, *Nature*), and
2. built the full analysis pipeline for the real study and tested it on **simulated data** shaped like it.

All code is R and uses only base R plus packages that ship with R (`cluster`, `survival`, `nlme`).

## Repository layout

| Folder | What it does | Main outputs |
| --- | --- | --- |
| `01_data_acquisition/` | Downloads iPOP plasma metabolome and proteome from the Stanford portal, plus subject, visit and clinical tables | `iPOP_HMP/metabolome_log2.csv`, `iPOP_HMP/proteome_log2.csv`, `data/meta/` |
| `02_metabolome_cleaning/` | Cleans the metabolome: placeholder values set to missing, bad samples dropped, scaling, PCA, person-level medians of healthy visits, first look at insulin resistance (SSPG) | `results/metabolome_log2_clean.csv` |
| `03_suzuki_style_clustering/` | Clusters molecules (metabolites and proteins together) by their partial-correlation fingerprints across 12 clinical traits, after Suzuki et al. 2024; gap statistic, silhouette, bootstrap stability; labeled figures | `results/suzuki_style_results.rds`, `results/index_features_labeled.csv` |
| `04_followup_checks/` | Checks requested by Dr. Wood: with vs without BMI, missing-value methods, standardizing and weighting each omic layer, robustness of groups, PCA (elbow vs 75%) vs metaboprep sentinel reduction | `results/summary.txt`, `results/*.csv`, `results/followup_figures.pdf` |
| `05_mesa_pipeline_simulation/` | `mesa_pipeline.R`: pipeline functions for the real study (missingness report, median fill, standardize, equal layer weights, feature selection by incident diabetes, PCA, clustering people, Cox models, mixed-effects glucose trajectories, cross-validated prediction). `run_simulation.R`: tests the pipeline on two simulated worlds (hidden subtypes vs smooth gradient) | `results/summary.txt`, `results/simulation_summary.csv`, `results/simulation_figures.pdf` |
| `extra/ipop_exercise_subset/` | First exploration of the smaller open-access iPOP exercise subset (36 people; proteomics, metabolomics, lipidomics) | `processed/`, `results/` |
| `archive/snf_clustering/` | Early similarity network fusion (SNF) clustering of people. Set aside and not used in our results | `results_SNF/` |
| `run_all.R` | Runs steps 1 to 5 in order, copying each step's inputs into place | |

## How to run

From the repository root:

```bash
Rscript run_all.R
```

Or run one step from inside its folder (for example `cd 05_mesa_pipeline_simulation && Rscript run_simulation.R`). Step 5 needs no downloaded data. Steps 2 to 4 need the step 1 outputs placed as described at the top of each script; `run_all.R` does this for you.

The Stanford portal (`hmp2-data.stanford.edu`) uses plain http and can be slow. If a download fails, download the files in a browser into `01_data_acquisition/iPOP_HMP/raw/` and rerun; the script skips files it already has.

## Main modeling choices

- **One profile per person:** median of each person's healthy visits (sick and other visits excluded).
- **Insulin resistance screen:** per-molecule linear regression, SSPG ~ molecule + age + sex (and + BMI), Benjamini-Hochberg FDR.
- **Missing values:** values more than 10 log2 units below a feature's median are treated as missing; half-minimum or median fill.
- **Combining layers:** each molecule standardized, then each layer divided by the square root of its number of molecules so metabolites and proteins carry equal weight.
- **Simulation (step 5):** people newly diagnosed by exam 4 or 5; molecules selected by predicting incident diabetes (logistic regression, FDR < 0.05); k-means on PCA scores; clusters tested with Cox regression (heart disease, kidney disease, death) and a mixed-effects model of glucose over time; supervised alternative = 5-fold cross-validated logistic regression AUC.

## Data sources and credits

- Stanford iPOP: Zhou W, et al. *Nature* 569:663-671 (2019). Open-access participants, hmp2-data.stanford.edu.
- Subject, visit and exercise-subset tables redistributed by Zheng et al. (2022) *Scientific Reports*, github.com/gmiaslab/TemporalMultiomicsDiabetes (MIT license; see `01_data_acquisition/TemporalMultiomicsDiabetes_LICENSE.txt`).
- `04_followup_checks/tree_and_independent_features.R` is copied unchanged from metaboprep (MRC IEU, MIT license; see `METABOPREP_LICENSE.md`).
- Suzuki K, et al. Genetic drivers of heterogeneity in type 2 diabetes pathophysiology. *Nature* 627:347-357 (2024).

No data files are committed (see `.gitignore`). Do not commit MESA or any other controlled-access data to this repository.
