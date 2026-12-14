# Temporal Predictability of Physiological Stress in Everyday Life

This repository contains the STREL II dataset and computational materials accompanying the manuscript by **Faustina Mley Nartey, Corinna Rott, and Ioannis Pavlidis**.

**Affective & Data Computing Lab (ACDC)**  
Department of Computer Science, University of Houston, Houston, TX, USA (Nartey and Pavlidis).

The study was conducted by Maastricht University; Corinna Rott designed the study protocol and collected the data.

The study compares two prediction tasks using STREL II: forecasting the future physiological stress state and predicting uninterrupted persistence of a newly observed stress episode. Both tasks are evaluated on held-out participants using nested participant-separated cross-validation. STREL II expands the original [Stress and Relaxation (STREL) naturalistic dataset](https://doi.org/10.1109/TAFFC.2025.3616270).

## Contents

```text
physiological-stress-predictability/
  Data/
    STREL-II.csv
    Data-Dictionary.csv
    SHA256SUMS.txt
    README.md
  Scripts/
    01-Descriptive-Analysis.R
    02-Temporal-Predictability.R
  Validation/
    Verify-Results.R
    expected-*.csv
    README.md
  Results/
    README.md
  README.md
  LICENSE-NOTICE.md
  CITATION.cff
  .gitignore
```

## Dataset

`Data/STREL-II.csv` contains 34,310 rows and 23 columns from 47 participants. The distributed file is a column subset of the broader STREL II study dataset, retaining all variables required for the accompanying analyses and the gender and profession fields used to describe the cohort. No records, retained values, or temporal fields were changed. Among 22,202 eligible five-minute epochs, 10,069 are classified as Stress and 12,133 as No Stress. There are 1,044 confirmed No Stress-to-Stress transitions from 46 participants. The remaining unlabeled epochs preserve temporal alignment and physiological history. The analyses use the entire CSV in its distributed row order.

Physiological stress states are defined using the Sympathetic Nervous System (SNS) Index computed by Kubios: Stress if the index exceeds 1, and No Stress for the remaining valid epochs. Eligible epochs are sedentary or driving. Missing labels are not imputed. Script 02 recomputes normalized HR from the participant's mean of daily HR reference measurements. The `Date` and `Time` fields are retained as recorded in the analysis dataset; see the data documentation for their interpretation.

See [Data/README.md](Data/README.md) and [Data/Data-Dictionary.csv](Data/Data-Dictionary.csv) for schema and interpretation. To verify dataset integrity on macOS, run from the repository root:

```sh
(cd Data && shasum -a 256 -c SHA256SUMS.txt)
```

## Requirements

R and the following CRAN packages:

```r
install.packages(c("data.table", "ggplot2", "glmnet", "scales"))
```

Each analysis writes a `sessionInfo.txt` file recording the R version, platform, and package versions used for that run. The random seeds and model settings are specified in the scripts. Package versions and numerical libraries may affect the exact numerical results.

## Reproduce the study

Open a terminal in the repository root and run the commands in order:

```sh
Rscript Scripts/01-Descriptive-Analysis.R
Rscript Scripts/02-Temporal-Predictability.R
```

Alternatively, in RStudio, set the working directory to the repository root and run each script using `source()` in the same order. A fresh R session for each analysis is preferable.

```r
source("Scripts/01-Descriptive-Analysis.R")
source("Scripts/02-Temporal-Predictability.R")
```

Both scripts independently read the same dataset. Script 02 runs the primary analyses, two trajectory-completeness sensitivity analyses, and five additional participant-fold assignments. It is computationally intensive and generates large intermediate prediction files.

Existing results are protected against accidental overwriting. To rerun an analysis, move its generated results folder or use the `--overwrite` command-line option. This replaces generated files for script 01 and recreates the analysis results folder for script 02.

To redraw manuscript Figure 2 from existing **full-precision** bootstrap output without refitting or changing result tables:

```sh
Rscript Scripts/02-Temporal-Predictability.R --figure-only
```

This uses `Results/Temporal-Predictability/Tables/performance_macro_bootstrap_95CI.csv` from a completed analysis.

## From outputs to manuscript

Paths below are relative to the repository root. Both figures are exported as PDF and PNG.

| Manuscript item | Generated output |
| --- | --- |
| Figure 1 | `Results/Descriptive-Analysis/Figures/Fig1_cohort_stress_state_heatmap_publication.pdf` |
| Figure 2 | `Results/Temporal-Predictability/Figures/Fig2_current_physiology_task_comparison.pdf` |
| Table 1 | `Results/Temporal-Predictability/Tables/performance_macro_bootstrap_95CI.csv` (StateForecast, AUROC) |
| Table 2A | `Results/Temporal-Predictability/Tables/persistence_target_censoring_by_horizon.csv` |
| Table 2B | `Results/Temporal-Predictability/Tables/performance_macro_bootstrap_95CI.csv` (EpisodePersistence, AUROC) |
| Table 3 | `Results/Temporal-Predictability/Tables/episode_persistence_incremental_AUROC_95CI.csv` |
| Supplementary Table S1 | `Results/Temporal-Predictability/Tables/performance_macro_bootstrap_95CI.csv` (StateForecast, additional metrics) |
| Supplementary Table S2 | `Results/Temporal-Predictability/Tables/performance_macro_bootstrap_95CI.csv` (EpisodePersistence, additional metrics) |
| Supplementary Table S3 | `Results/Temporal-Predictability/Robustness/persistence_contrast_split_sensitivity.csv` (PreOnsetTrajectory_added_to_CurrentPhys) |
| Trajectory coverage | `Results/Temporal-Predictability/Tables/trajectory_preonset_coverage_thresholds.csv` |
| Trajectory sensitivity | `Results/Temporal-Predictability/Tables/episode_persistence_trajectory_sensitivity_macro.csv` |
| Across-assignment ranges | `Results/Temporal-Predictability/Robustness/metric_split_sensitivity.csv` |

### Model names in the CSV output

| Task | Code identifier | Manuscript label |
| --- | --- | --- |
| Forecasting | `PersistenceOnly` | Stress State |
| Forecasting | `PhysiologyOnly` | Current Physiology |
| Forecasting | `Full` | Full |
| Persistence | `HistoryOnly` | Stress History |
| Persistence | `PhysiologyCurrent` | Current Physiology |
| Persistence | `PhysiologyTrajectory` | Physiological Trajectory |
| Persistence | `PhysiologyPlusHistory` | Trajectory + Stress History |
| Persistence | `Full` | Full |
| Both | `BaseRate` | Constant-score benchmark |

`AUROC` in the code corresponds to AUC in the manuscript. Results used in the paper are participant-macro averages, not pooled epoch/episode-level metrics. `AUPRC` uses non-interpolated average precision. The descriptive script also exports exploratory observed-run summaries; these are **not** the censoring-aware confirmed-onset persistence results in the manuscript. Those results come only from script 02.

## Verify the results (optional)

After both analyses have completed, run the following command from the repository root:

```sh
Rscript Validation/Verify-Results.R
```

In RStudio, use `source("Validation/Verify-Results.R")`. The utility compares generated results with reference values from the manuscript and supplementary information, including cohort and episode counts, prediction performance, incremental contrasts, and sensitivity analyses. It reports the checks in `Results/validation-report.csv`. Comparisons use the precision reported in the manuscript. See [Validation/README.md](Validation/README.md) for details.

## Citation and contact

Please cite Nartey, F. M., Rott, C., & Pavlidis, I., *Temporal Predictability of Physiological Stress in Everyday Life*, and the original STREL publication where appropriate:

Rott, C., Kiran, F., Segers, M., Van den Bossche, P., & Pavlidis, I. T. (2026). STREL – naturalistic dataset and methods for studying mental stress and relaxation patterns in critical leading roles. *IEEE Transactions on Affective Computing*, 17(1), 334–347. [https://doi.org/10.1109/TAFFC.2025.3616270](https://doi.org/10.1109/TAFFC.2025.3616270).

**Corresponding author:** Ioannis Pavlidis, University of Houston ([ipavlidis@uh.edu](mailto:ipavlidis@uh.edu)). See [CITATION.cff](CITATION.cff) for citation metadata.
