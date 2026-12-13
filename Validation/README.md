# Reproducibility verification

Companion materials for *Temporal Predictability of Physiological Stress in Everyday Life* by Faustina Mley Nartey, Corinna Rott, and Ioannis Pavlidis. Affective & Data Computing Lab (ACDC), Department of Computer Science, University of Houston. Corresponding author: Ioannis Pavlidis ([ipavlidis@uh.edu](mailto:ipavlidis@uh.edu)).

This optional utility compares generated results with the values reported in the manuscript and supplementary information. Run `Rscript Validation/Verify-Results.R` from the repository root **after** both analysis scripts have completed.

The reference CSVs in this folder contain:

- `expected-performance.csv`: 306 model/metric/horizon rows with point estimates and 95% confidence intervals from Tables 1 and 2B and Supplementary Tables S1 and S2 (three decimal places).
- `expected-contrasts.csv`: all 18 incremental comparisons from Table 3 (point estimates to three decimals, confidence bounds to four).
- `expected-robustness.csv`: six rows of Supplementary Table S3 (mean, min, max and number of positive assignments).
- `expected-persistence-counts.csv`: exact confirmed-onset, censoring, persistence, and eligible-participant counts, independently reconstructed from STREL II and consistent with the manuscript.
- `expected-completeness.csv`: exact pre-onset trajectory coverage (918 with at least four complete epochs, 888 with all six, 46 participants in each subset).
- `expected-completeness-auroc.csv`: the four sensitivity-analysis AUC values explicitly printed in the Results section.

The numerical references use the reported precision of the accompanying manuscript and supplementary information. A comparison uses half a unit of the last displayed decimal (with a small floating-point allowance), exact matches for integer counts, and a stricter tolerance for independently reconstructed prevalence. The utility also checks the dataset structure, presence of both publication figures, completion of the full analysis, and six distinct participant-fold assignments. It writes `Results/validation-report.csv` and fails if any check does not pass.

A passing report indicates agreement with the checked reference values at the specified tolerances. If a check fails, inspect the corresponding output and the recorded R session information. Figure checks verify file presence, not visual identity.
