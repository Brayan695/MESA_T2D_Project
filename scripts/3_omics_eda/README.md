# Multi-omics EDA (Exam 1 proteins and metabolites)

One script per section of the report. Every script writes summaries, tables and figures only; no participant IDs or
row-level values leave R.

| File | What it does | Writes |
|---|---|---|
| `setup.R` | packages, arguments, constants, helpers (`say`, `show`, `save_table`, `save_plot`) | output folders |
| `load.R` | reads the Exam 1 clinical file, Olink proteins and the four metabolomics methods; defines the EDA population (5,925 people), covariates and molecule sets (complete proteins; metabolite working set = named, no internal standards, in all three projects; PCA set = working set with < 20% missing); log2 of the metabolites | `summary/0_overview.txt` |
| `1_samples_batches.R` | Olink batch vs metabolomics project vs population; batch characteristics (age, sex, race, site) | `tables/1_*.csv`, `figures/1_batches.png` |
| `2_missingness.R` | proteins only in Batch 1; metabolites not reported in every project; missingness per metabolite and per person | `tables/2_metab_features_by_method.csv`, `figures/2_missingness.png` |
| `3_distributions.R` | skewness before and after log2, zeros and negatives, pooled value histograms; per-molecule tables | `tables/2_3_proteins.csv`, `tables/2_3_metabolites.csv`, `figures/3_skewness.png`, `figures/3_distributions.png` |
| `4_technical_factors.R` | PCA per platform; R2 of PC1-5 with batch, project, site, age, sex, race, column, injection month; drift; six PCA scatter plots; R2 heat map | `tables/4_*.csv`, `figures/4_pca.png`, `figures/4_pc_r2.png`, `figures/4_injection_order.png` |
| `run_all.R` | runs everything above in order and joins the summaries | `eda_summary.txt` |

## Run

Whole pipeline (from the project folder, where the MESA data folders are):

```bash
Rscript scripts/3_omics_eda/run_all.R data output/omics_eda
```

One section on its own (it loads the data itself if needed):

```bash
Rscript scripts/3_omics_eda/4_technical_factors.R data output/omics_eda
```

Each section writes its own `summary/<section>.txt`; `run_all.R` joins them into `eda_summary.txt`.

## Needs

R with `data.table`, `ggplot2`, `patchwork`, `irlba`. Input folders under the project folder: `SHARe_MesaExam1Main`,
`Proteomics_Olink_3K_SIDNO_All_20251210`, `MesaMetabolomics_PilotX01_Exam1`.

The compact R2 heat map used in the team report is made from `tables/4_pc_r2.csv` by `eda/report/fig_team_r2.R`.
