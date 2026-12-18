# ESA-CBASS-MAPP-Tutuila

Analysis repository for coral thermal tolerance and photophysiological phenotyping in Tutuila, American Samoa.

## Repository structure

```text
ESA-CBASS-MAPP-Tutuila/
├── Data/
│   ├── RAW_*_PAM.csv
│   ├── ESA_CBASS_metadata.xlsx
│   ├── ESA_coral_data_entry_2026-Collections.csv
│   ├── MAPP_Metadata-Sheet1.csv
│   ├── MAPP_Metric_Lookup_Table_Compact.csv
│   └── Tut_shapefiles/
├── Scripts/
│   ├── 00_visualization_prep.R
│   ├── 01_ED50_calc.R
│   ├── 02_Taxa_differences_in_EDs.R
│   ├── 03_MAPP_DataCompiler_winsor_IQR_removal.Rmd
│   ├── 04_MAPP_Multivariate_NMDS.R
│   ├── 05_MAPP_Photophys_traces_script_filtered_2_outliers.R
│   ├── 06_model_selection_performance_and_partr2.R
│   ├── 06a_Plot_ED_emmeans.R
│   ├── 06b_Plot_Color_emmeans.R
│   ├── 06_c_combined_plot.R
│   └── Supplementary and figure scripts
├── Outputs/
│   ├── iqr_winsor/
│   ├── iqr_removal/
│   ├── no_iqr/
│   └── processed analysis products
├── Plots/
├── LICENSE.md
└── ESA-CBASS-MAPP-Tutuila.Rproj
```

## Requirements

- R 4.x
- RStudio or another R environment
- Pandoc for knitting R Markdown files

Open `ESA-CBASS-MAPP-Tutuila.Rproj` in RStudio. Scripts use the `here` package for paths relative to the project root.

## Core workflow

1. Run `Scripts/00_visualization_prep.R` as needed to load shared palettes and helper functions.
2. Run the `01`, `02`, and `03` scripts to calculate thermal-response metrics and compile/clean MAPP data.
3. Run `Scripts/04_MAPP_Multivariate_NMDS.R` for ordination and multivariate analyses.
4. Run `Scripts/05_MAPP_Photophys_traces_script_filtered_2_outliers.R` for filtered photophysiology traces.
5. Run the `06*` scripts for mixed-effects models and publication plots:
   - `06_model_selection_performance_and_partr2.R`
   - `06a_Plot_ED_emmeans.R`
   - `06b_Plot_Color_emmeans.R`
   - `06_c_combined_plot.R`

The `06` scripts currently expect `Outputs/iqr_winsor/photophys_preprocessed_data2.RData`. The combined plot script requires the saved RDS plot objects created by `06a_Plot_ED_emmeans.R` and `06b_Plot_Color_emmeans.R`.

## Outputs

Processed data and model products are stored in `Outputs/`. Figure files are stored in `Plots/`. Scripts generally create or overwrite their own downstream products.
