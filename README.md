# MESA type 2 diabetes project

Every script runs from this folder. Open `MESA_T2D_Project.Rproj` in RStudio (that sets the working directory here),
or `cd` here before `Rscript`.

```
data/        MESA files as they came from the data packages (not in git; MESA data use agreement)
             also selected_proteins.csv, selected_metabolites.csv (Step 1 selection), filtered/ and derived/ (made by scripts/6_wgcna_selected)
scripts/
  1_metadata/            clinical outcome tables          -> output/patient_outcomes/
  2_metadata_eda/        EDA of the clinical files        -> output/metadata_eda/
  3_omics_eda/           EDA of Exam 1 proteins/metabolites: Rscript scripts/3_omics_eda/run_all.R data output/omics_eda
  4_molecule_selection/  Step 1 selection:                 Rscript scripts/4_molecule_selection/run_all.R data output/molecule_selection
  5_wgcna/               earlier WGCNA experiments (Pearson, bicor) -> output/wgcna/
  6_wgcna_selected/      selected molecules -> WGCNA networks -> clinical outcomes -> output/wgcna_selected/
                                                   Rscript scripts/6_wgcna_selected/run_all.R  (see its README)
output/      results (figures, tables; participant-level CSVs are not committed)
docs/        pipeline report, WGCNA reading notes
_targets.R   targets pipeline for the outcome tables (targets::tar_make())
```
