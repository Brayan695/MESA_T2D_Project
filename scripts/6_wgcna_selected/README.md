# WGCNA on the selected molecules

Networks of the molecules selected in Step 1 (375 proteins, 273 metabolites): one for proteins, one for all four
metabolomics methods together. Each group of molecules (module) is related to the clinical outcomes in
`output/patient_outcomes/`. Run from the project folder:

```bash
Rscript scripts/6_wgcna_selected/run_all.R
```

or open `MESA_T2D_Project.Rproj` in RStudio and source `run_all.R`. Each step saves what the next one reads, so any
step can be rerun on its own.

| Step | What it does | Writes |
|---|---|---|
| `00_setup.R` | packages, paths, **all settings** | |
| `01_filter_molecules.R` | selected molecules from the raw files, Exams 1, 5, 6; batch and project per person | `data/filtered/` |
| `02_clinical_traits.R` | the outcome CSVs (`*_T2D_Only.csv` by default), joined by SHARE ID; values as measured | `data/derived/wgcna/traits.csv`, `tables/trait_definitions.csv` |
| `03_prepare_matrices.R` | population, one copy per metabolite, missingness filter, remove batch/project, drop outliers, scale. **No gaps filled in.** | `data/derived/wgcna/input_<omics>.rds` |
| `04_network.R` | soft power, modules (bicor, signed), module scores, hubs, BMI-dependence and methods per module | `tables/<omics>_modules.csv`, `_module_summary.csv`, `_network_edges.csv`, `_soft_threshold.csv`; dendrogram and soft-power figures |
| `05_module_traits.R` | bicor between each module score and each outcome; BH FDR | `tables/module_traits.csv`, `figures/module_traits_<omics>.png` |
| `06_cross_omics.R` | protein module scores vs metabolite module scores | `tables/cross_omics_modules.csv`, `figures/cross_omics_modules.png` |
| `07_network_figures.R` | plain-language network pictures | `figures/network_<omics>.png`, `tables/network_groups_<omics>.csv` |

`tables/`, `figures/` and the step logs (`summary/`) are under `output/wgcna_selected/`. Participant-level files stay
in `data/` (not in git).

## Missing values

Nothing is filled in. Molecules, then people, with more than 20% missing are dropped (`MAX_MISSING`); the remaining
gaps stay missing. Correlations use the pairs of values available. A module's score is the average of its scaled
molecules over those a person has (missing if under half are measured). In a signed network the molecules of a module
rise and fall together, so this average follows the module eigengene closely without needing complete data.

## Settings worth knowing (00_setup.R)

- `TRAIT_FILES`: the outcome CSVs; the people in the first one are the network population. Use the files without
  `_T2D_Only` for everyone.
- `NETWORK_TYPE`: `"signed"` (default) or `"unsigned"` as in the earlier experiments.
- `SOFT_POWER`: chosen automatically; set a number per omics type after looking at `figures/<omics>_soft_threshold.png`.
- `DEDUP_METABOLITES`: the 20 metabolites measured by two methods enter once, so duplicates do not form fake groups.
- `DROP_TRAITS`, `LOG2_TRAITS`: columns that are not outcomes (days to event, fasting flag, how diabetes was found, type 1 flag) and outcomes to log2-transform (none by default).

## Checks after the first real run

- `summary/02_clinical_traits.txt`: "binary outcomes with values other than 0/1" lists yes/no outcomes not coded 0/1;
  the figure legends read the higher code as "yes".
- `summary/04_network.txt`: which soft-power rule was used, and the methods in each metabolite module (a module made
  of one method only can be a technical artefact rather than biology).
