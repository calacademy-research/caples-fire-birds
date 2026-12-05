# Caples Creek prescribed-fire bird and vegetation BACI analysis: code and data

Companion to: Mary Clapp, John Dumbacher, Becky Estes, Sarah Jacobs, Patricia Manley, Angela White and Durrell Kapan. A bird's-eye view of mixed-severity fire in the Sierra Nevada: an empirical biodiversity approach to forest resilience. Ecosphere, in press.
Archive (data and code): https://doi.org/10.5281/zenodo.24734171
Repository: https://github.com/calacademy-research/caples-fire-birds

Variables, units, species codes and sampling design are described in the paper and its supplement.

All code was written by the authors. After acceptance, minor changes were made to repackage the analysis code to run from a bare R session for this deposit. The following was changed interactively with an LLM (Claude/Anthropic): dependencies, relative paths, explicit load/run steps, and minor fixes needed to ensure end-to-end runs from a clean session. The analysis itself is the authors'.

## How to run

1. Get the code: clone the repository (`git clone https://github.com/calacademy-research/caples-fire-birds`), or download `caples-fire-birds_code_v1.0.0.zip` from the archive and unzip it. Everything runs from this repository folder.

2. Get the data: download `caples-fire-birds_data_v1.0.0.zip` from the archive and unzip its contents into `input/`, so that `input/pointcount/_dims.csv` exists. Check the files with `cd input && shasum -a 256 -c SHA256SUMS` (25 lines ending in OK). The input folder contains all of the input data required to reproduce the point count analysis (birds) and both the plot-level and neighborhood-level (vegetation) analyses in the paper.

3. Start R in the repository folder, either way:

   - (a) From a terminal: `cd` to the repository folder and type `R`.
   - (b) In RStudio: Session > Set Working Directory > Choose Directory, and pick the repository folder.

   The commands below are the same in both.

4. Install JAGS (https://mcmc-jags.sourceforge.io), then the R packages. Tested with R 4.4.2 and JAGS 4.3.1.

   ```r
   install.packages(c("tidyverse","jagsUI","coda","data.table","reshape2","chron","lubridate",
                      "glmmTMB","emmeans","ggeffects","DHARMa","broom.mixed","ggpubr","ggridges",
                      "sjPlot","nlme","flextable","officer"))
   # if glmmTMB reports a TMB version mismatch: install.packages("glmmTMB", type = "source")
   ```

5. Optional quick test, 5 to 15 minutes. Do this first, in a fresh copy of the repository folder. It runs every script with 600 MCMC iterations per model instead of 100,000.

   ```r
   QUICK_TEST <- TRUE
   source("src/02_fit_continuous_baci.R")
   source("src/03_results_continuous_baci.R")
   source("src/04_plot_veg.R")
   source("src/05_satellite_veg.R")
   source("src/06_fit_categorical_baci.R")
   source("src/07_results_categorical_baci.R")
   rm(QUICK_TEST)
   ```

   The quick test shows that the code runs and writes every output. Its bird-model figures and tables are not the paper's results, so their file names start with `test_`. The vegetation outputs (04, 05) do not depend on the model fits and are final.

6. Full run. Steps 02 and 06 fit the models and take about 3 hours each on an Apple Silicon laptop, using 3 cores each.

   ```r
   source("src/02_fit_continuous_baci.R")
   source("src/03_results_continuous_baci.R")
   source("src/04_plot_veg.R")
   source("src/05_satellite_veg.R")
   source("src/06_fit_categorical_baci.R")
   source("src/07_results_categorical_baci.R")
   ```

   Run 07 after 03 and 06. If you ran the quick test in the same folder, the full run removes the `test_` files.

Figures and tables are written to `output/`, which the scripts create. Files that are numbered in the paper carry the number in their name, for example `Fig_5_BACI_functionalguilds_20260710.tif` and `Table_S4_SatVeg_CC_LgTree.html`.

## What each script does

| Script | Does | Paper outputs |
|--------|------|---------------|
| `src/01_load_inputs.R` | builds the model inputs from `input/pointcount/`; loaded by 02, 03, 06 and 07, not run on its own | |
| `src/02_fit_continuous_baci.R` | fits the BACI multi-species occupancy model with continuous burn severity | |
| `src/03_results_continuous_baci.R` | figures and tables from that model | Tables 2, 3; Figures 4, 5, 6, 7, S3, S4 |
| `src/04_plot_veg.R` | field-plot vegetation models | Figure 2; Tables S1, S2, S3 |
| `src/05_satellite_veg.R` | satellite vegetation models | Figure 3; Tables S4, S5 |
| `src/06_fit_categorical_baci.R` | fits the model with categorical burn severity | |
| `src/07_results_categorical_baci.R` | figures from that model | Figures S1, S2 |

Figure 1 (map) and Table 1 are not produced by this package.

## Model settings and what to expect from a rerun

Steps 02 and 06 use the same settings: 3 chains, 100,000 iterations, a burn-in of 20,000 and a thinning rate of 10, with a fixed seed (42).

Step 02 reproduces the published run. Other versions of JAGS or of the R packages may give different draws; estimates may then differ in the second or third decimal, and a species whose credible interval ends at zero can change response class.

Step 06 was fitted with the same settings and seed.

## Input files

| Path | Read by | Contents |
|------|---------|----------|
| `input/pointcount/*.csv`, `_dims.csv` | 01 | point-count detection arrays, covariates and species list; `_dims.csv` gives array dimensions |
| `input/species_points_by_year.csv` | 03 | number of points at which each species was detected, by year (Table 2) |
| `input/caples_plotveg.csv` | 04 | field-plot vegetation structure |
| `input/satellite_veg_tidy_for_analysis.csv` | 05 | satellite canopy metrics by point and year |
| `input/satellite_veg_lgtree_tidy_for_analysis.csv` | 05 | satellite large-tree metrics by point and year |
| `input/CaplesGuildsRevised.csv` | 03 | nesting and foraging guild per species (Figure 5) |
| `input/IBP-AOS-list25-66supp.csv` | 03 | species alpha codes to names |

The files in `input/pointcount/`, and `input/species_points_by_year.csv`, were made from our R data file and point-count records.

## Species code exceptions

Species codes follow the IBP four-letter alpha codes (`input/IBP-AOS-list25-66supp.csv`). Nomenclature and four-letter codes follow the AOS Check-list through the 63rd supplement (2022), the IBP list current at the time of surveys. The following four codes used in the data are not in `input/IBP-AOS-list25-66supp.csv` because they were retired by later AOS supplements; they are kept as used:

| Code | Taxon as used in the paper |
|------|----------------------------|
| HOWR | House Wren, *Troglodytes aedon* |
| NOGO | Northern Goshawk, *Accipiter gentilis* |
| PSFL | Pacific-slope Flycatcher, *Empidonax difficilis* |
| WAVI | Warbling Vireo, *Vireo gilvus* |

## License

Data and code: CC0 1.0.
