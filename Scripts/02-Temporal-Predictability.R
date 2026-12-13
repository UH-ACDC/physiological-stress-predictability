# ==============================================================================
# Temporal Predictability of Physiological Stress in Everyday Life
#
# Faustina Mley Nartey, Corinna Rott, and Ioannis Pavlidis
#
# Affective & Data Computing Lab (ACDC)
# Department of Computer Science, University of Houston
# Houston, TX, USA (Nartey and Pavlidis)
#
# Corresponding author: Ioannis Pavlidis
# Email: ipavlidis@uh.edu
# Repository: https://github.com/UH-ACDC/physiological-stress-predictability
# ==============================================================================

# ==============================================================================
# STREL II | 02 - Temporal predictability
# ==============================================================================
#
# PURPOSE
# -------
# Quantify how stress predictability changes as the prediction horizon increases.
#
# The script performs TWO complementary analyses:
#
# A. GENERAL STATE-FORECAST CURVE
#    At any valid labeled 5-min epoch t, predict whether the participant will be
#    in Stress at t + h, for h = 5, 10, 15, 20, 25, 30 min.
#
#    This analysis quantifies state-forecast discrimination as a function of
#    prediction horizon.
#
# B. STRESS-EPISODE PERSISTENCE CURVE
#    At a CONFIRMED observed stress onset (an exact valid NS->S transition),
#    predict whether stress persists for at least another h minutes, for the same
#    horizons. Outcomes are horizon-specifically censored when ground truth becomes
#    unknown because of a missing/invalid epoch, temporal gap, or day boundary.
#
#    This is the more practical formulation:
#       "A confirmed stress episode has begun. How far ahead can we identify that
#        it will remain sustained rather than resolve?"
#
# VALIDATION
# ----------
# - Participant-separated 5-fold outer CV.
# - Elastic-net alpha and lambda tuned only inside outer-training participants.
# - Dynamic predictors are restricted to time t and earlier.
# - The stable HR reference uses all available daily baseline assessments as
#   participant calibration; it is not a prospectively acquired reference.
# - No future time-varying physiology or future stress labels are predictors.
#
# REPOSITORY LAYOUT
# -----------------
# Expected project structure:
#   <project>/
#     Data/STREL-II.csv
#     Scripts/02-Temporal-Predictability.R
#     Results/
#
# PRIMARY OUTPUTS
# ---------------
# Results/Temporal-Predictability/
#   Tables/
#   Figures/
#   Checkpoints/
#   Robustness/ (new assignments, performance ranges, and paired contrasts)
#
# Main manuscript figure (single panel, 95% CIs, 3.5 x 2.65 inches):
#   Figures/Fig2_current_physiology_task_comparison.pdf
#   Figures/Fig2_current_physiology_task_comparison.png
#
# The script is self-contained apart from the input dataset and required R
# packages listed below. Outputs are written to Results/Temporal-Predictability/.
#
# ==============================================================================

# Analysis settings
# - Tie-aware average precision and metric-specific participant eligibility.
# - Participant-macro AUC tuning and training-only decision thresholds.
# - Partition-specific preprocessing and prespecified hyperparameter grids.
# - Fixed-prediction participant-bootstrap intervals for all six metrics.
# - Five additional participant-fold assignments for both primary tasks.
# - Matched trajectory-completeness sensitivity analyses using primary folds.
# Full analysis is the default. Use --figure-only to redraw Figure 2 from
# existing results without refitting models.
RUN_START <- Sys.time()

# ------------------------------------------------------------------------------
# 0. Packages and configuration
# ------------------------------------------------------------------------------

FIGURE_ONLY_PACKAGES <- c("data.table", "ggplot2")
required_packages <- FIGURE_ONLY_PACKAGES

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_packages)) {
  stop("Install required packages first: ", paste(missing_packages, collapse = ", "))
}

library(data.table)
library(ggplot2)

SCRIPT_VERSION <- "9.14"
ANALYSIS_NAME <- "Temporal-Predictability"

SEED <- 20260923L
set.seed(SEED)

DATA_FILE <- "STREL-II.csv"
TIMEZONE <- "America/Chicago"

N_OUTER_FOLDS <- 5L
N_INNER_FOLDS <- 5L
N_BOOT <- 2000L
RUN_FOLD_ROBUSTNESS <- TRUE
N_ROBUSTNESS_REPEATS <- 5L
ROBUSTNESS_SEEDS <- SEED + 10000000L + seq_len(N_ROBUSTNESS_REPEATS) * 10000L

# Fallback and constant-score benchmark threshold; fitted models use inner-CV thresholds.
CLASSIFICATION_THRESHOLD <- 0.5

EXPECTED_EPOCH_MIN <- 5
GAP_TOLERANCE_MIN <- 1e-8

HORIZONS_MIN <- c(5L, 10L, 15L, 20L, 25L, 30L)

ALPHA_GRID <- c(0, 0.25, 0.50, 0.75, 1.00)
# Broad, fixed logarithmic grid avoids deriving lambda candidates from inner-
# validation data. glmnet receives the same descending grid in every inner fit.
LAMBDA_GRID <- 10^seq(2, -5, length.out = 100L)
CI_METRICS <- c("AUROC", "AUPRC", "Balanced_Accuracy",
                "Sensitivity", "Specificity", "Brier")

PHYS_VARS <- c(
  "RR", "PNSindex", "SNSindex", "Stressindex", "HR_Normalized"
)

# Sensitivity analysis for the pre-onset physiology trajectory. The primary
# persistence analysis uses confirmed NS->S onsets and horizon-specific censoring
# whenever future ground truth becomes unknown. Predictor missingness is handled
# with outer-training median imputation. Sensitivity analyses require at least 4/6
# or 6/6 exact same-day pre-onset epochs with all physiology variables observed,
# then refit all compared models on the SAME horizon-eligible episodes.
TRAJECTORY_COMPLETE_EPOCH_THRESHOLDS <- c(4L, 6L)

# Context available in this analysis. Gender is intentionally not included in
# the predictive context set because the analytic cohort is strongly imbalanced
# by gender; no gender-effect claim is made. Trait anxiety is not available in
# the analysis dataset.
CONTEXT_CATEGORICAL <- c("Day", "Period", "Activity_ML4")
CONTEXT_NUMERIC <- c(
  "Age", "BMI", "Neuroticism", "Extraversion",
  "Openness", "Agreeableness", "Conscientiousness"
)

# ------------------------------------------------------------------------------
# 1. Locate project and establish result folders
# ------------------------------------------------------------------------------

get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)

  if (length(hit)) {
    return(normalizePath(
      sub("^--file=", "", hit[1]),
      winslash = "/",
      mustWork = FALSE
    ))
  }

  for (i in rev(seq_len(sys.nframe()))) {
    ofile <- sys.frame(i)$ofile
    if (!is.null(ofile) && length(ofile) == 1L && nzchar(ofile)) {
      return(normalizePath(ofile, winslash = "/", mustWork = FALSE))
    }
  }

  NA_character_
}

SCRIPT_PATH <- get_script_path()

# Figure-only redraw uses the exported primary-assignment bootstrap summary.
# It neither refits models nor deletes/replaces tables or checkpoints.
FIGURE_ONLY <- "--figure-only" %in% commandArgs(trailingOnly = TRUE)
OVERWRITE_RESULTS <- "--overwrite" %in% commandArgs(trailingOnly = TRUE)
# Usually leave NULL. If automatic discovery fails, set the full path to
# Results/Temporal-Predictability (the folder containing Tables).
FIGURE_RESULTS_DIR <- NULL

write_temporal_figure <- function(ci_summary, figures_dir) {
  ci <- as.data.table(copy(ci_summary))
  required <- c("Analysis", "Horizon_Min", "Model", "Metric",
                "Mean", "Lower95", "Upper95")
  absent <- setdiff(required, names(ci))
  if (length(absent)) stop("Missing figure columns: ", paste(absent, collapse = ", "))
  plot_data <- ci[
    Metric == "AUROC" &
      ((Analysis == "StateForecast" & Model == "PhysiologyOnly") |
       (Analysis == "EpisodePersistence" & Model == "PhysiologyCurrent"))
  ]
  plot_data[, Task := fifelse(Analysis == "StateForecast",
                            "Future-state forecasting", "Episode persistence")]
  tasks <- c("Future-state forecasting", "Episode persistence")
  plot_data[, Task := factor(Task, levels = tasks)]
  setorder(plot_data, Task, Horizon_Min)
  expected <- CJ(Task = tasks, Horizon_Min = HORIZONS_MIN)
  observed <- unique(plot_data[, .(Task = as.character(Task), Horizon_Min)])
  if (nrow(plot_data) != nrow(expected) || nrow(fsetdiff(expected, observed))) {
    stop("Figure requires exactly one Current Physiology AUC/CI per task and horizon.")
  }
  if (any(!is.finite(as.matrix(plot_data[, .(Mean, Lower95, Upper95)]))) ||
      any(plot_data$Lower95 > plot_data$Mean | plot_data$Mean > plot_data$Upper95) ||
      any(plot_data$Lower95 < 0 | plot_data$Upper95 > 1)) {
    stop("Invalid AUC estimate or confidence interval in figure input.")
  }
  colors <- c("Future-state forecasting" = "#0072B2",
              "Episode persistence" = "#D55E00")
  # Figure dimensions retained from the publication plotting code.
  # Direct labels sit in the open space above each curve, keeping the entire
  # horizontal plotting region available for the six prediction horizons.
  labels <- data.table(
    Task = factor(tasks, levels = tasks),
    Label = c("Future-state forecasting", "Episode persistence"),
    LabelX = c(17.5, 17.5),
    LabelY = c(.955, .735)
  )
  p <- ggplot(plot_data, aes(Horizon_Min, Mean, group = Task,
                            color = Task, shape = Task, linetype = Task)) +
    geom_hline(yintercept = .5, color = "grey55", linewidth = .35,
               linetype = "dotted") +
    geom_errorbar(aes(ymin = Lower95, ymax = Upper95),
                  width = .6, linewidth = .4, alpha = .85) +
    geom_line(linewidth = .65) +
    geom_point(size = 1.9, stroke = .4) +
    geom_text(data = labels,
              aes(x = LabelX, y = LabelY, label = Label, color = Task),
              inherit.aes = FALSE, hjust = .5, vjust = .5, size = 3.0) +
    annotate("text", x = 5, y = .476, label = "Chance (AUC = .50)",
             hjust = 0, size = 2.4, color = "grey40") +
    scale_color_manual(values = colors, drop = FALSE) +
    scale_shape_manual(values = c("Future-state forecasting" = 16,
                                  "Episode persistence" = 17)) +
    scale_linetype_manual(values = c("Future-state forecasting" = "solid",
                                     "Episode persistence" = "longdash")) +
    scale_x_continuous(breaks = HORIZONS_MIN, limits = c(3.5, 31.5),
                       expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = seq(.5, 1, .1),
                       labels = function(x) sprintf("%.1f", x),
                       expand = expansion(mult = 0)) +
    coord_cartesian(ylim = c(.45, 1.0)) +
    labs(x = "Prediction horizon [min]", y = "Participant-macro AUC") +
    theme_classic(base_size = 9, base_family = "sans") +
    theme(legend.position = "none",
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 8.5, color = "grey20"),
          axis.title.x = element_text(margin = margin(t = 5)),
          axis.title.y = element_text(margin = margin(r = 5)),
          panel.grid.major.y = element_line(color = "grey92", linewidth = .25),
          axis.line = element_line(color = "grey35", linewidth = .35),
          axis.ticks = element_line(color = "grey35", linewidth = .35),
          plot.margin = margin(5, 5, 5, 5))
  dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
  stem <- "Fig2_current_physiology_task_comparison"
  ggsave(file.path(figures_dir, paste0(stem, ".pdf")), p,
         width = 3.5, height = 2.65, units = "in", bg = "white")
  ggsave(file.path(figures_dir, paste0(stem, ".png")), p,
         width = 3.5, height = 2.65, units = "in", dpi = 600, bg = "white")
  message("Figure 2 saved to: ", figures_dir)
  invisible(p)
}

if (FIGURE_ONLY) {
  candidates <- unique(c(
    FIGURE_RESULTS_DIR,
    if (!is.na(SCRIPT_PATH))
      file.path(dirname(dirname(SCRIPT_PATH)), "Results", ANALYSIS_NAME)
    else character(),
    file.path(getwd(), "Results", ANALYSIS_NAME),
    file.path(dirname(getwd()), "Results", ANALYSIS_NAME),
    file.path(getwd(), ANALYSIS_NAME),
    getwd()
  ))
  matches <- candidates[file.exists(file.path(
    candidates, "Tables", "performance_macro_bootstrap_95CI.csv"))]
  if (!length(matches)) stop(
    "Cannot find existing bootstrap results. Set FIGURE_RESULTS_DIR to the ",
    "folder containing Tables/performance_macro_bootstrap_95CI.csv."
  )
  figure_results <- normalizePath(matches[1], winslash = "/")
  write_temporal_figure(
    fread(file.path(figure_results, "Tables", "performance_macro_bootstrap_95CI.csv")),
    file.path(figure_results, "Figures")
  )
} else {
  full_packages <- c("glmnet", "scales")
  missing_full <- full_packages[!vapply(full_packages, requireNamespace,
                                      quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing_full)) stop("Install required packages first: ",
                                 paste(missing_full, collapse = ", "))
  library(glmnet)
  library(scales)


candidate_data_paths <- unique(c(
  if (!is.na(SCRIPT_PATH)) {
    file.path(dirname(dirname(SCRIPT_PATH)), "Data", DATA_FILE)
  } else {
    character()
  },
  file.path(getwd(), "Data", DATA_FILE),
  file.path(dirname(getwd()), "Data", DATA_FILE)
))

existing_paths <- candidate_data_paths[file.exists(candidate_data_paths)]

if (!length(existing_paths)) {
  stop(
    "Could not find ", DATA_FILE, ". Checked:\n  ",
    paste(candidate_data_paths, collapse = "\n  ")
  )
}

DATA_PATH <- normalizePath(existing_paths[1], winslash = "/")
PROJECT_DIR <- dirname(dirname(DATA_PATH))

RESULTS_DIR <- file.path(
  PROJECT_DIR,
  "Results",
  ANALYSIS_NAME
)

TABLES_DIR <- file.path(RESULTS_DIR, "Tables")
FIGURES_DIR <- file.path(RESULTS_DIR, "Figures")
CHECKPOINT_DIR <- file.path(RESULTS_DIR, "Checkpoints")

# Reproducible runs start from a clean version-specific output directory.
# The guard prevents accidental deletion of any directory other than the exact
# version-specific analysis folder defined above.
if (dir.exists(RESULTS_DIR) &&
    length(list.files(RESULTS_DIR, all.files = TRUE, no.. = TRUE))) {
  if (!OVERWRITE_RESULTS) {
    stop("Results already exist: ", RESULTS_DIR,
         ". Archive the folder or explicitly rerun with --overwrite.")
  }
  if (basename(RESULTS_DIR) != ANALYSIS_NAME) {
    stop("Refusing to clean unexpected results directory: ", RESULTS_DIR)
  }
  unlink(RESULTS_DIR, recursive = TRUE, force = TRUE)
}

dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CHECKPOINT_DIR, recursive = TRUE, showWarnings = FALSE)

# Record the analysis version immediately so the output directory is visibly
# associated with this script even during a long run.
fwrite(
  data.table(
    Script_Version = SCRIPT_VERSION,
    Analysis_Name = ANALYSIS_NAME,
    Run_Started = format(RUN_START, "%Y-%m-%d %H:%M:%S %Z"),
    Data_File = basename(DATA_PATH)
  ),
  file.path(RESULTS_DIR, "run_metadata.csv")
)

message("Reading: ", DATA_PATH)
message("Results will be written to: ", RESULTS_DIR)

# ------------------------------------------------------------------------------
# 2. Read and prepare data
# ------------------------------------------------------------------------------

# Preserve the timestamp import used for the reported analysis. fread may
# import offset-free Time strings as POSIXct; as.POSIXct retains those instants.
dt <- fread(DATA_PATH, na.strings = c("", "NA", "N/A"))
dt[, Source_Row := .I]

required_cols <- c(
  "Participant", "Date", "Time", "Day", "Period",
  "PA_Activity", "Activity_ML4", "SNS_Stress",
  "HR", "HR_Baseline", setdiff(PHYS_VARS, "HR_Normalized"),
  CONTEXT_NUMERIC
)

missing_cols <- setdiff(required_cols, names(dt))

if (length(missing_cols)) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

dt[, DateParsed := as.IDate(Date)]
dt[, DateTime := as.POSIXct(Time, tz = TIMEZONE)]

if (anyNA(dt$DateParsed)) {
  stop("Some Date values could not be parsed.")
}

if (anyNA(dt$DateTime)) {
  stop("Some Time values could not be parsed.")
}

setorder(dt, Participant, DateTime, Source_Row)

# Stable participant biometric reference: an equally weighted mean of one
# finite daily baseline assessment per day, using all available assessment days.
# This full-period calibration is separate from the time-varying predictors.
# Never trust a supplied HR_Normalized column: derive it from this reference.
if (!is.numeric(dt$HR) || !is.numeric(dt$HR_Baseline)) {
  stop("HR and HR_Baseline must be numeric bpm values.")
}

daily_baseline <- unique(
  dt[
    is.finite(HR_Baseline),
    .(Participant, DateParsed, HR_Baseline)
  ]
)

baseline_conflicts <- daily_baseline[, .N, by = .(Participant, DateParsed)][N > 1L]
if (nrow(baseline_conflicts)) {
  fwrite(baseline_conflicts, file.path(TABLES_DIR, "baseline_conflicting_days.csv"))
  stop("Conflicting finite HR_Baseline values within participant/day. ",
       "Resolve the days listed in Tables/baseline_conflicting_days.csv before rerunning.")
}

person_baseline <- daily_baseline[, .(
  HR_Baseline_Mean = mean(HR_Baseline),
  N_Baseline_Days = .N
), by = Participant]

dt[
  person_baseline,
  on = "Participant",
  `:=`(
    HR_Baseline_Mean = i.HR_Baseline_Mean,
    N_Baseline_Days = i.N_Baseline_Days
  )
]

missing_baseline_participants <- setdiff(unique(dt$Participant), person_baseline$Participant)
if (length(missing_baseline_participants)) {
  stop("No finite daily HR baseline for participant(s): ",
       paste(missing_baseline_participants, collapse = ", "))
}

dt[, HR_Normalized := fifelse(is.finite(HR), HR - HR_Baseline_Mean, NA_real_)]
fwrite(person_baseline, file.path(TABLES_DIR, "participant_hr_baseline_reference.csv"))

# Same validity rule used in the persistence analyses.
dt[, Raw_Labeled := SNS_Stress %in% c("S", "NS")]

dt[, Valid_Stress_Label :=
     Raw_Labeled &
     ((PA_Activity == "Sedentary") | (Activity_ML4 == "Driving"))]

dt[, SNS_Stress_Valid :=
     fifelse(Valid_Stress_Label, SNS_Stress, NA_character_)]

dt[, Current_S := as.integer(SNS_Stress_Valid == "S")]
dt[is.na(SNS_Stress_Valid), Current_S := NA_integer_]

# Previous exact 5-min label.
dt[, Prev_Time := shift(DateTime), by = Participant]
dt[, Prev_Date := shift(DateParsed), by = Participant]
dt[, Prev_Label := shift(SNS_Stress_Valid), by = Participant]

dt[, Gap_From_Prev_Min :=
     as.numeric(difftime(DateTime, Prev_Time, units = "mins"))]

dt[, Prev_Exactly5 :=
     !is.na(Prev_Time) &
     DateParsed == Prev_Date &
     abs(Gap_From_Prev_Min - EXPECTED_EPOCH_MIN) <= GAP_TOLERANCE_MIN]

dt[, Prev_S :=
     fifelse(
       Prev_Exactly5 & !is.na(Prev_Label),
       as.integer(Prev_Label == "S"),
       NA_integer_
     )]

# Strictly retrospective current-state run length.
dt[, LabelBreak := {
  prev_lab <- shift(SNS_Stress_Valid)
  prev_tm <- shift(DateTime)
  prev_dt <- shift(DateParsed)

  gap <- as.numeric(difftime(DateTime, prev_tm, units = "mins"))

  is.na(SNS_Stress_Valid) |
    is.na(prev_lab) |
    DateParsed != prev_dt |
    !is.finite(gap) |
    abs(gap - EXPECTED_EPOCH_MIN) > GAP_TOLERANCE_MIN |
    SNS_Stress_Valid != prev_lab
}, by = Participant]

dt[is.na(LabelBreak), LabelBreak := TRUE]

dt[, LabelRunID := cumsum(LabelBreak), by = Participant]

dt[
  !is.na(SNS_Stress_Valid),
  Current_Run_Epochs := seq_len(.N),
  by = .(Participant, LabelRunID)
]

dt[, Current_Run_Min := Current_Run_Epochs * EXPECTED_EPOCH_MIN]

# ------------------------------------------------------------------------------
# 3. Participant-separated outer folds
# ------------------------------------------------------------------------------

participant_summary <- dt[
  !is.na(SNS_Stress_Valid),
  .(
    N_Labeled = .N,
    Stress_Prevalence = mean(Current_S)
  ),
  by = Participant
]

setorder(
  participant_summary,
  -N_Labeled,
  -Stress_Prevalence
)

participant_summary[
  ,
  fold := rep(
    seq_len(N_OUTER_FOLDS),
    length.out = .N
  )
]

set.seed(SEED)
fold_perm <- sample(seq_len(N_OUTER_FOLDS))
participant_summary[, fold := fold_perm[fold]]

dt[
  participant_summary,
  on = "Participant",
  fold := i.fold
]

fwrite(
  participant_summary,
  file.path(TABLES_DIR, "participant_fold_assignment.csv")
)

# ------------------------------------------------------------------------------
# 4. Metrics and preprocessing
# ------------------------------------------------------------------------------

auc_rank <- function(y, p) {
  ok <- is.finite(y) & is.finite(p)
  y <- y[ok]
  p <- p[ok]

  n1 <- sum(y == 1L)
  n0 <- sum(y == 0L)

  if (n1 == 0L || n0 == 0L) {
    return(NA_real_)
  }

  r <- rank(p, ties.method = "average")

  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}


# participant_rows is a precomputed list of row indices, one per participant.
# Equal participant weights match primary evaluation; auc_rank handles ties and
# returns NA for participants without both observed outcome classes.
participant_macro_auc <- function(y, p, participant_rows) {
  participant_auc <- vapply(participant_rows, function(idx) {
    auc_rank(y[idx], p[idx])
  }, numeric(1L))
  eligible <- is.finite(participant_auc)
  if (!any(eligible)) return(NA_real_)
  mean(participant_auc[eligible])
}

average_precision <- function(y, p) {
  ok <- is.finite(y) & is.finite(p)
  y <- y[ok]
  p <- p[ok]

  if (!length(y) || sum(y == 1L) == 0L) {
    return(NA_real_)
  }

  # Average precision = sum of recall increments times precision. All
  # observations with an equal score enter together at one threshold.
  # Constant scores therefore yield AP equal to the observed prevalence.
  ord <- order(p, decreasing = TRUE)
  y <- y[ord]
  p <- p[ord]
  group_ends <- cumsum(rle(p)$lengths)
  tp <- cumsum(y == 1L)[group_ends]
  precision <- tp / group_ends
  recall_increment <- diff(c(0, tp)) / sum(y == 1L)

  sum(recall_increment * precision)
}

metric_row <- function(y, p, threshold = CLASSIFICATION_THRESHOLD) {
  ok <- is.finite(y) & is.finite(p)
  if (length(threshold) > 1L) threshold <- threshold[ok]
  y <- y[ok]
  p <- p[ok]

  if (!length(y)) {
    return(data.table(
      N = 0L,
      Prevalence = NA_real_,
      AUROC = NA_real_,
      AUPRC = NA_real_,
      Balanced_Accuracy = NA_real_,
      Sensitivity = NA_real_,
      Specificity = NA_real_,
      Brier = NA_real_
    ))
  }

  cls <- as.integer(p >= threshold)

  sens <- if (sum(y == 1L) > 0L) {
    mean(cls[y == 1L] == 1L)
  } else {
    NA_real_
  }

  spec <- if (sum(y == 0L) > 0L) {
    mean(cls[y == 0L] == 0L)
  } else {
    NA_real_
  }

  data.table(
    N = length(y),
    Prevalence = mean(y),
    AUROC = auc_rank(y, p),
    AUPRC = average_precision(y, p),
    # Both outcome classes are required for balanced accuracy.
    Balanced_Accuracy = if (is.finite(sens) && is.finite(spec)) {
      (sens + spec) / 2
    } else {
      NA_real_
    },
    Sensitivity = sens,
    Specificity = spec,
    Brier = mean((p - y)^2)
  )
}


# Metric regression checks: fail before model fitting if these rules regress.
local({
  close <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-12))
  stopifnot(
    close(average_precision(c(1, 0, 1, 0), rep(0.4, 4)), 0.5),
    close(average_precision(c(0, 1, 0, 1), rep(0.4, 4)), 0.5),
    close(average_precision(c(1, 0, 1), c(0.9, 0.9, 0.1)), 7 / 12),
    close(average_precision(c(0, 1, 1), c(0.9, 0.9, 0.1)), 7 / 12),
    close(average_precision(c(1, 1, 0, 0), c(0.9, 0.8, 0.2, 0.1)), 1),
    is.na(average_precision(c(0, 0), c(0.2, 0.3))),
    is.na(metric_row(c(0, 0), c(0.2, 0.3))$Balanced_Accuracy),
    is.na(metric_row(c(1, 1), c(0.7, 0.8))$Balanced_Accuracy),
    close(metric_row(c(1, 0), c(0.8, 0.2))$Balanced_Accuracy, 1),
    close(metric_row(c(1, 0), c(0.2, 0.8))$Balanced_Accuracy, 0),
    close(auc_rank(c(1, 0, 1, 0), rep(0.4, 4)), 0.5),
    # Unequal participant sizes: perfect AUC and reversed AUC average to 0.5.
    # A third participant has positives only and must be excluded.
    close(participant_macro_auc(
      c(1, 0, 1, 1, 0, 0, 1, 1),
      c(0.9, 0.1, 0.1, 0.2, 0.8, 0.9, 0.4, 0.5),
      list(1:2, 3:6, 7:8)), 0.5),
    close(participant_macro_auc(c(1, 0, 1, 0), rep(0.4, 4),
                               list(1:2, 3:4)), 0.5),
    is.na(participant_macro_auc(c(1, 1, 0, 0), c(0.8, 0.9, 0.1, 0.2),
                               list(1:2, 3:4)))
  )
})

fit_preprocessor <- function(train, numeric_vars, categorical_vars) {
  numeric_vars <- intersect(numeric_vars, names(train))
  categorical_vars <- intersect(categorical_vars, names(train))

  medians <- setNames(numeric(length(numeric_vars)), numeric_vars)

  for (v in numeric_vars) {
    x <- train[[v]]

    if (!(is.numeric(x) || is.integer(x) || is.logical(x))) {
      stop("Non-numeric variable in numeric predictor set: ", v)
    }

    medians[v] <- if (any(is.finite(x))) {
      median(x[is.finite(x)])
    } else {
      0
    }
  }

  levels_map <- lapply(categorical_vars, function(v) {
    if (!(v %in% names(train))) {
      stop("Categorical predictor missing in training data: ", v)
    }

    x <- as.character(train[[v]])

    if (length(x) != nrow(train)) {
      stop(
        "Categorical training predictor length mismatch for ", v,
        ": got ", length(x), ", expected ", nrow(train)
      )
    }

    x[is.na(x) | !nzchar(x)] <- "Missing"
    sort(unique(x))
  })

  names(levels_map) <- categorical_vars

  list(
    numeric_vars = numeric_vars,
    categorical_vars = categorical_vars,
    medians = medians,
    levels_map = levels_map
  )
}

apply_preprocessor <- function(data, prep) {
  pieces <- list()

  if (length(prep$numeric_vars)) {
    num <- matrix(
      NA_real_,
      nrow = nrow(data),
      ncol = length(prep$numeric_vars),
      dimnames = list(NULL, prep$numeric_vars)
    )

    for (j in seq_along(prep$numeric_vars)) {
      v <- prep$numeric_vars[j]
      z <- as.numeric(data[[v]])
      bad <- !is.finite(z)

      if (any(bad)) {
        z[bad] <- prep$medians[[v]]
      }

      num[, j] <- z
    }

    pieces[[length(pieces) + 1L]] <- num
  }

  if (length(prep$categorical_vars)) {
    # Build categorical predictors explicitly and defensively. This avoids
    # data.table NSE edge cases and guarantees one vector per requested
    # predictor with exactly nrow(data) entries.
    missing_cat <- setdiff(prep$categorical_vars, names(data))
    if (length(missing_cat)) {
      stop(
        "Categorical predictor(s) missing during preprocessing: ",
        paste(missing_cat, collapse = ", ")
      )
    }

    xcat <- data.frame(
      row_id_internal = seq_len(nrow(data)),
      check.names = FALSE
    )

    for (v in prep$categorical_vars) {
      z <- as.character(data[[v]])

      if (length(z) != nrow(data)) {
        stop(
          "Categorical predictor length mismatch for ", v,
          ": got ", length(z), ", expected ", nrow(data)
        )
      }

      z[is.na(z) | !nzchar(z)] <- "Missing"

      lev <- prep$levels_map[[v]]
      if (is.null(lev) || !length(lev)) {
        lev <- "Missing"
      }

      if (!("Missing" %in% lev)) {
        lev <- c(lev, "Missing")
      }

      z[!(z %in% lev)] <- "Missing"
      xcat[[v]] <- factor(z, levels = lev)
    }

    xcat$row_id_internal <- NULL

    cat_mm <- model.matrix(~ . - 1, data = xcat)
    pieces[[length(pieces) + 1L]] <- cat_mm
  }

  if (!length(pieces)) {
    return(
      matrix(
        numeric(0),
        nrow = nrow(data),
        ncol = 0
      )
    )
  }

  do.call(cbind, pieces)
}

align_matrix <- function(mm, ref_cols) {
  missing <- setdiff(ref_cols, colnames(mm))

  if (length(missing)) {
    add <- matrix(
      0,
      nrow = nrow(mm),
      ncol = length(missing),
      dimnames = list(NULL, missing)
    )

    mm <- cbind(mm, add)
  }

  extra <- setdiff(colnames(mm), ref_cols)

  if (length(extra)) {
    mm <- mm[, setdiff(colnames(mm), extra), drop = FALSE]
  }

  mm[, ref_cols, drop = FALSE]
}

make_grouped_foldid <- function(participants, k = 5L, seed = SEED) {
  ids <- unique(participants)

  set.seed(seed)
  ids <- sample(ids)

  kk <- min(k, length(ids))
  map <- setNames(rep(seq_len(kk), length.out = length(ids)), ids)

  as.integer(map[participants])
}

# Optimize participant-macro balanced accuracy on prevalidated training scores.
# Every eligible participant has equal weight; both outcome classes are required.
select_training_threshold <- function(y, p, participants) {
  d <- data.table(y = y, p = p, Participant = participants)
  d <- d[is.finite(y) & is.finite(p) & !is.na(Participant)]
  counts <- d[, .(n1 = sum(y == 1L), n0 = sum(y == 0L)), by = Participant]
  counts <- counts[n1 > 0L & n0 > 0L]
  if (!nrow(counts)) {
    warning("No training participants with both classes for threshold selection; using 0.5")
    return(list(threshold = CLASSIFICATION_THRESHOLD, score = NA_real_, n = 0L))
  }
  d <- merge(d, counts, by = "Participant", sort = FALSE)
  k <- nrow(counts)
  d[, delta := ifelse(y == 1L, 1 / (2 * k * n1), -1 / (2 * k * n0))]
  # Start with all-negative predictions (BA=0.5), then admit tied scores together.
  curve <- d[, .(delta = sum(delta)), by = p][order(-p)]
  curve[, score := 0.5 + cumsum(delta)]
  candidates <- rbindlist(list(
    data.table(threshold = Inf, score = 0.5),
    curve[, .(threshold = p, score)],
    data.table(threshold = CLASSIFICATION_THRESHOLD,
               score = 0.5 + sum(d[p >= CLASSIFICATION_THRESHOLD, delta]))
  ))
  best <- candidates[score >= max(score) - 1e-12]
  # Deterministic tie-break: closest to 0.5, then the smaller threshold.
  best[, distance := abs(threshold - CLASSIFICATION_THRESHOLD)]
  setorder(best, distance, threshold)
  list(threshold = best$threshold[1L], score = best$score[1L], n = k)
}

local({
  t <- select_training_threshold(c(1, 0, 1, 0), c(0.4, 0.1, 0.3, 0.2),
                                 c("A", "A", "B", "B"))
  stopifnot(isTRUE(all.equal(t$threshold, 0.3)),
            isTRUE(all.equal(t$score, 1)), t$n == 2L)
  tied <- select_training_threshold(c(1, 0), c(0.2, 0.2), c("A", "A"))
  stopifnot(tied$threshold == CLASSIFICATION_THRESHOLD, tied$score == 0.5)
})

# Fit preprocessing on this training partition only, then apply to validation.
prepare_partition <- function(train, validation, numeric_vars, categorical_vars) {
  prep <- fit_preprocessor(train, numeric_vars, categorical_vars)
  xtr <- apply_preprocessor(train, prep)
  xva <- if (nrow(validation)) {
    align_matrix(apply_preprocessor(validation, prep), colnames(xtr))
  } else {
    matrix(numeric(0), nrow = 0L, ncol = ncol(xtr),
           dimnames = list(NULL, colnames(xtr)))
  }
  keep <- if (ncol(xtr)) apply(xtr, 2L, function(z) {
    z <- z[is.finite(z)]
    length(z) > 1L && sd(z) > 0
  }) else logical()
  removed <- colnames(xtr)[!keep]
  xtr <- xtr[, keep, drop = FALSE]
  xva <- xva[, colnames(xtr), drop = FALSE]
  # glmnet requires at least two matrix columns. If only one real predictor
  # varies, an all-zero computational padding column has no predictive effect.
  if (ncol(xtr) == 1L) {
    xtr <- cbind(xtr, .glmnet_padding = 0)
    xva <- cbind(xva, .glmnet_padding = rep(0, nrow(xva)))
  }
  unseen <- vapply(prep$categorical_vars, function(v) {
    z <- as.character(validation[[v]])
    z[is.na(z) | !nzchar(z)] <- "Missing"
    sum(!(z %in% c(prep$levels_map[[v]], "Missing")))
  }, integer(1L))
  list(prep = prep, xtr = xtr, xva = xva,
       columns = colnames(xtr), removed = removed,
       n_unseen = sum(unseen))
}

# Explicit grouped inner CV is necessary because cv.glmnet would otherwise
# receive a matrix already imputed using all outer-training participants.
fit_tuned_enet <- function(train, numeric_vars, categorical_vars, seed) {
  y_train <- train$y
  participants_train <- train$Participant
  if (length(unique(y_train)) < 2L) stop("Training outcome has only one class.")
  foldid <- make_grouped_foldid(participants_train, N_INNER_FOLDS, seed)
  # Every participant belongs to one inner validation fold. Aggregate their
  # held-out AUROCs directly, so participants have equal weight across folds.
  participant_rows <- split(seq_along(y_train), as.character(participants_train))
  auc_participant_rows <- Filter(function(idx) {
    any(y_train[idx] == 1L) && any(y_train[idx] == 0L)
  }, participant_rows)
  if (!length(auc_participant_rows)) {
    stop("No inner-validation participants have both outcome classes for AUROC.")
  }
  n_auc_inner_folds <- length(unique(vapply(auc_participant_rows, function(idx) {
    foldid[idx[1L]]
  }, integer(1L))))
  inner_ids <- sort(unique(foldid))
  if (length(inner_ids) < 2L) stop("At least two inner participant folds are required.")

  # Prepare once per inner split, reuse across all hyperparameter candidates.
  parts <- vector("list", length(inner_ids))
  audit <- vector("list", length(inner_ids) + 1L)
  for (j in seq_along(inner_ids)) {
    validation_idx <- which(foldid == inner_ids[j])
    training_idx <- which(foldid != inner_ids[j])
    if (length(intersect(unique(participants_train[training_idx]),
                         unique(participants_train[validation_idx])))) {
      stop("Participant overlap in inner cross-validation.")
    }
    z <- prepare_partition(train[training_idx], train[validation_idx],
                           numeric_vars, categorical_vars)
    parts[[j]] <- list(xtr = z$xtr, xva = z$xva,
                      ytr = y_train[training_idx],
                      yva = y_train[validation_idx], idx = validation_idx)
    audit[[j]] <- data.table(Stage = "Inner", Inner_Fold = inner_ids[j],
      N_Training = length(training_idx), N_Validation = length(validation_idx),
      N_Removed_Columns = length(z$removed),
      Removed_Columns = paste(z$removed, collapse = " | "),
      N_Unseen_Category_Values = z$n_unseen)
  }

  tuning_rows <- list()
  best_score <- -Inf
  best_alpha <- NA_real_
  best_lambda <- NA_real_
  best_prob <- NULL
  for (a in ALPHA_GRID) {
    heldout_prob <- matrix(NA_real_, nrow(train), length(LAMBDA_GRID))
    for (j in seq_along(parts)) {
      z <- parts[[j]]
      if (!ncol(z$xtr) || length(unique(z$ytr)) < 2L) {
        # A degenerate inner-training partition supplies its training base rate.
        prob <- matrix(mean(z$ytr), length(z$yva), length(LAMBDA_GRID))
      } else {
        inner_fit <- glmnet(x = z$xtr, y = z$ytr, family = "binomial",
          alpha = a, lambda = LAMBDA_GRID, standardize = TRUE, maxit = 100000)
        if (!is.null(inner_fit$jerr) && inner_fit$jerr != 0L) {
          stop("Inner glmnet convergence failure: alpha=", a,
               ", inner fold=", inner_ids[j], ", jerr=", inner_fit$jerr)
        }
        prob <- as.matrix(predict(inner_fit, newx = z$xva,
                                  s = LAMBDA_GRID, type = "response"))
      }
      if (any(!is.finite(prob))) stop("Non-finite inner-validation probabilities.")
      heldout_prob[z$idx, ] <- prob
    }
    # Tune on the same participant-macro AUROC used for primary reporting.
    # Average within-person discrimination; never rank across participants or
    # weight participants by their numbers of epochs/episodes.
    if (any(!is.finite(heldout_prob))) {
      stop("Missing inner-held-out probabilities during hyperparameter tuning.")
    }
    scores <- vapply(seq_along(LAMBDA_GRID), function(k) {
      participant_macro_auc(y_train, heldout_prob[, k], auc_participant_rows)
    }, numeric(1L))
    if (!any(is.finite(scores))) stop("No inner participants have estimable AUROC.")
    k <- which.max(replace(scores, !is.finite(scores), -Inf))
    tuning_rows[[length(tuning_rows) + 1L]] <- data.table(
      alpha = a, Inner_AUROC = scores[k], lambda = LAMBDA_GRID[k],
      Lambda_Grid_Index = k,
      Lambda_At_Grid_Boundary = k %in% c(1L, length(LAMBDA_GRID)),
      N_Inner_Folds_With_AUROC = n_auc_inner_folds,
      N_Inner_Participants_With_AUROC = length(auc_participant_rows))
    # Deterministic hyperparameter tie handling: first alpha, then larger lambda.
    if (scores[k] > best_score) {
      best_score <- scores[k]
      best_alpha <- a
      best_lambda <- LAMBDA_GRID[k]
      best_prob <- heldout_prob[, k]
    }
  }
  if (is.null(best_prob) || any(!is.finite(best_prob))) {
    stop("Missing selected inner-held-out probabilities.")
  }
  threshold_fit <- select_training_threshold(y_train, best_prob, participants_train)
  tuning <- rbindlist(tuning_rows)
  tuning[, `:=`(
    Classification_Threshold = ifelse(alpha == best_alpha, threshold_fit$threshold, NA_real_),
    Inner_Threshold_Macro_BA = ifelse(alpha == best_alpha, threshold_fit$score, NA_real_),
    Threshold_N_Participants = ifelse(alpha == best_alpha, threshold_fit$n, NA_integer_))]

  # Refit preprocessing and the selected model on all outer-training data.
  outer <- prepare_partition(train, train[0], numeric_vars, categorical_vars)
  audit[[length(audit)]] <- data.table(Stage = "Outer", Inner_Fold = NA_integer_,
    N_Training = nrow(train), N_Validation = 0L,
    N_Removed_Columns = length(outer$removed),
    Removed_Columns = paste(outer$removed, collapse = " | "),
    N_Unseen_Category_Values = 0L)
  final_fit <- NULL
  if (ncol(outer$xtr)) {
    final_fit <- glmnet(x = outer$xtr, y = y_train, family = "binomial",
      alpha = best_alpha, lambda = LAMBDA_GRID, standardize = TRUE, maxit = 100000)
    if (!is.null(final_fit$jerr) && final_fit$jerr != 0L) {
      stop("Outer glmnet convergence failure: jerr=", final_fit$jerr)
    }
  }
  list(fit = final_fit, threshold = threshold_fit$threshold,
       alpha = best_alpha, lambda = best_lambda, tuning = tuning,
       prep = outer$prep, columns = outer$columns,
       base_rate = mean(y_train), audit = rbindlist(audit))
}

predict_tuned_enet <- function(fit, newdata) {
  if (is.null(fit$fit)) return(rep(fit$base_rate, nrow(newdata)))
  mm <- apply_preprocessor(newdata, fit$prep)
  mm <- align_matrix(mm, fit$columns)
  p <- as.numeric(predict(fit$fit, newx = mm, s = fit$lambda, type = "response"))
  if (length(p) != nrow(newdata) || any(!is.finite(p))) {
    stop("Invalid outer-test predictions.")
  }
  p
}

preprocessing_audit_blocks <- list()
register_preprocessing_audit <- function(fit, analysis, horizon, model,
                                         outer_fold, min_complete = NA_integer_) {
  z <- copy(fit$audit)
  z[, `:=`(Analysis = analysis, Horizon_Min = horizon, Model = model,
           Outer_Fold = outer_fold, Min_Complete_Phys_Epochs = min_complete)]
  preprocessing_audit_blocks[[length(preprocessing_audit_blocks) + 1L]] <<- z
  invisible(NULL)
}

bootstrap_macro_ci <- function(pm, metric, B = N_BOOT, seed = SEED) {
  z <- pm[
    is.finite(get(metric)),
    .(Participant, value = get(metric))
  ]

  if (!nrow(z)) {
    return(c(
      Mean = NA_real_,
      Lower95 = NA_real_,
      Upper95 = NA_real_
    ))
  }

  set.seed(seed)

  # Resample whole participant metric values. Numeric indexing avoids a
  # data.table lookup in every replicate and preserves the same sampling unit.
  participant_values <- z$value
  vals <- replicate(B, {
    idx <- sample.int(length(participant_values),
                      size = length(participant_values), replace = TRUE)
    mean(participant_values[idx])
  })

  c(
    Mean = mean(z$value, na.rm = TRUE),
    Lower95 = unname(quantile(vals, 0.025, na.rm = TRUE)),
    Upper95 = unname(quantile(vals, 0.975, na.rm = TRUE))
  )
}

# ------------------------------------------------------------------------------
# 5. ANALYSIS A -- General state-forecast curve
# ------------------------------------------------------------------------------

message("\n================ ANALYSIS A: STATE FORECAST ================")

# Predictor sets are held fixed across horizons.
STATE_MODEL_SPECS <- list(
  PersistenceOnly = list(
    num = c(
      "Current_S",
      "Prev_S",
      "Current_Run_Min"
    ),
    cat = character()
  ),
  PhysiologyOnly = list(
    num = c(
      PHYS_VARS,
      "HR_Baseline_Mean"
    ),
    cat = character()
  ),
  Full = list(
    num = c(
      "Current_S",
      "Prev_S",
      "Current_Run_Min",
      PHYS_VARS,
      "HR_Baseline_Mean",
      intersect(CONTEXT_NUMERIC, names(dt))
    ),
    cat = CONTEXT_CATEGORICAL
  )
)

state_prediction_blocks <- list()
state_tuning_blocks <- list()

spb <- 0L
stb <- 0L

# Exact lookup table for future labels.
future_lookup <- dt[
  !is.na(SNS_Stress_Valid),
  .(
    Participant,
    DateTime,
    Future_S = as.integer(SNS_Stress_Valid == "S")
  )
]

setkey(future_lookup, Participant, DateTime)

state_base <- dt[
  !is.na(SNS_Stress_Valid)
]

for (h in HORIZONS_MIN) {
  task <- copy(state_base)

  task[, TargetTime := DateTime + h * 60]

  task[
    future_lookup,
    on = .(
      Participant,
      TargetTime = DateTime
    ),
    Future_S := i.Future_S
  ]

  task <- task[!is.na(Future_S)]
  task[, Horizon_Min := h]
  task[, y := as.integer(Future_S)]

  message("\n------------------------------------------------------------")
  message(sprintf(
    "State forecast horizon %d min | N=%d | stress prevalence=%.3f",
    h,
    nrow(task),
    mean(task$y)
  ))

  for (outer_fold in seq_len(N_OUTER_FOLDS)) {
    train <- task[fold != outer_fold]
    test <- task[fold == outer_fold]

    if (!nrow(train) || !nrow(test)) {
      stop(sprintf(
        "State-forecast split failure: horizon=%d fold=%d",
        h,
        outer_fold
      ))
    }

    # Base-rate benchmark.
    p_base <- rep(mean(train$y), nrow(test))

    spb <- spb + 1L
    state_prediction_blocks[[spb]] <- data.table(
      Analysis = "StateForecast",
      Horizon_Min = h,
      Model = "BaseRate",
      fold = outer_fold,
      Participant = test$Participant,
      DateTime = test$DateTime,
      y = test$y,
      p = p_base,
      threshold = CLASSIFICATION_THRESHOLD
    )

    for (model_name in names(STATE_MODEL_SPECS)) {
      message(sprintf(
        "  fold %d/%d | %s",
        outer_fold,
        N_OUTER_FOLDS,
        model_name
      ))

      spec <- STATE_MODEL_SPECS[[model_name]]

      fit <- fit_tuned_enet(
        train, spec$num, spec$cat,
        SEED + h * 1000L + outer_fold * 100L +
          match(model_name, names(STATE_MODEL_SPECS)))
      p <- predict_tuned_enet(fit, test)
      register_preprocessing_audit(fit, "StateForecast", h, model_name, outer_fold)

      spb <- spb + 1L
      state_prediction_blocks[[spb]] <- data.table(
        Analysis = "StateForecast",
        Horizon_Min = h,
        Model = model_name,
        fold = outer_fold,
        Participant = test$Participant,
        DateTime = test$DateTime,
        y = test$y,
        p = p,
        threshold = fit$threshold
      )

      tt <- copy(fit$tuning)
      tt[, `:=`(
        Analysis = "StateForecast",
        Horizon_Min = h,
        Model = model_name,
        Outer_Fold = outer_fold,
        Selected =
          alpha == fit$alpha &
          abs(lambda - fit$lambda) < 1e-15
      )]

      stb <- stb + 1L
      state_tuning_blocks[[stb]] <- tt
    }
  }

  checkpoint <- rbindlist(
    state_prediction_blocks,
    fill = TRUE
  )

  fwrite(
    checkpoint[Horizon_Min == h],
    file.path(
      CHECKPOINT_DIR,
      sprintf("state_forecast_h%02d.csv", h)
    )
  )
}

state_pred <- rbindlist(
  state_prediction_blocks,
  fill = TRUE
)

state_tuning <- rbindlist(
  state_tuning_blocks,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 6. ANALYSIS B -- Episode persistence using the same information architecture
#                  as state forecasting, augmented with strictly retrospective
#                  within-participant history available at episode onset
# ------------------------------------------------------------------------------

message("\n================ ANALYSIS B: EPISODE PERSISTENCE ================")

# Scientific question:
#   At the first observed 5-min S epoch at time t, use everything legitimately
#   available through t to predict whether the SAME continuous S episode will
#   persist for at least another h minutes, h = 5,10,...,30.
#
# Validation remains participant-separated. Thus the predictive mapping is
# learned only from outer-training participants; the held-out participant
# contributes predictor values available at or before t, never model fitting.
#
# IMPORTANT: At episode onset Current_S is always 1, Current_Run_Min is always
# 5 min, and Prev_S is usually 0/NA. Those variables therefore carry little or
# no discriminative information at onset. To retain meaningful within-subject
# history, we explicitly construct strictly retrospective state and physiology
# features over the preceding 30 min, plus cumulative pre-onset stress history.

# ---- 6.1 Confirmed NS->S onsets and horizon-specific ground truth -----------

# Primary persistence analysis uses a strict confirmed-onset rule.
# A prediction anchor is eligible only when the current epoch is a valid Stress (S)
# epoch and the immediately preceding same-day epoch exactly 5 min earlier is a
# valid No Stress (NS) epoch. Thus, onset is observed directly as NS->S; S epochs
# following missing/unlabeled/invalid rows, temporal gaps, day boundaries, or the
# beginning of recording are NOT treated as confirmed onsets.
#
# Future persistence targets are also conservative. For each horizon, a target is
# assigned only while ground truth remains continuously observed at exact same-day
# 5-min steps. A valid NS before or at the horizon establishes non-persistence (0).
# Valid S at every required step through the horizon establishes persistence (1).
# A missing/unlabeled/invalid epoch, temporal gap, or day boundary before the target
# can be resolved yields NA for that horizon (right censoring), not 0.

dt[, ConfirmedStressOnset :=
     !is.na(SNS_Stress_Valid) &
     SNS_Stress_Valid == "S" &
     Prev_Exactly5 &
     !is.na(Prev_Label) &
     Prev_Label == "NS"]

dt[is.na(ConfirmedStressOnset), ConfirmedStressOnset := FALSE]

confirmed_onsets <- dt[ConfirmedStressOnset == TRUE]

# Construction audit: by definition every confirmed onset must be an exact NS->S
# transition under the valid-label rule.
if (nrow(confirmed_onsets) != dt[
  SNS_Stress_Valid == "S" & Prev_Exactly5 & Prev_Label == "NS", .N
]) {
  stop("Confirmed-onset construction failure: onset count does not match exact valid NS->S transitions.")
}

# Exact lookup for future ground-truth classification. Duplicate participant/time
# rows would make the target ambiguous, so fail explicitly if any are present.
future_truth_lookup <- dt[, .(
  Participant,
  DateTime,
  DateParsed,
  SNS_Stress_Valid
)]

if (future_truth_lookup[, anyDuplicated(paste(Participant, DateTime))] > 0L) {
  stop("Future-ground-truth lookup contains duplicate Participant/DateTime rows.")
}
setkey(future_truth_lookup, Participant, DateTime)

# Classify one confirmed onset at one horizon.
#   1 = valid S at every exact 5-min step through h
#   0 = a valid NS is observed before or at h
#  NA = ground truth becomes unknown before the outcome can be resolved
classify_persistence_horizon <- function(participant, start_time, onset_date, h) {
  for (step_min in seq(EXPECTED_EPOCH_MIN, h, by = EXPECTED_EPOCH_MIN)) {
    target_time <- start_time + step_min * 60
    hit <- future_truth_lookup[.(participant, target_time)]

    if (!nrow(hit)) return(NA_integer_)
    if (is.na(hit$DateParsed[1]) || hit$DateParsed[1] != onset_date) {
      return(NA_integer_)
    }

    lab <- hit$SNS_Stress_Valid[1]
    if (is.na(lab)) return(NA_integer_)
    if (lab == "NS") return(0L)
    if (lab != "S") return(NA_integer_)
  }

  1L
}

# Summarize the observable episode for retrospective history. A duration is known
# only if a valid NS termination is directly observed. If ground truth disappears
# first, the episode is right-censored and Duration_Min remains NA.
summarize_confirmed_episode <- function(participant, start_time, onset_date) {
  n_stress_epochs <- 1L
  step_min <- EXPECTED_EPOCH_MIN

  repeat {
    target_time <- start_time + step_min * 60
    hit <- future_truth_lookup[.(participant, target_time)]

    if (!nrow(hit) || is.na(hit$DateParsed[1]) || hit$DateParsed[1] != onset_date) {
      return(list(
        Completed = FALSE,
        Duration_Min = NA_real_,
        Observed_Stress_Min = n_stress_epochs * EXPECTED_EPOCH_MIN,
        End_Time = as.POSIXct(NA, tz = TIMEZONE)
      ))
    }

    lab <- hit$SNS_Stress_Valid[1]
    if (is.na(lab)) {
      return(list(
        Completed = FALSE,
        Duration_Min = NA_real_,
        Observed_Stress_Min = n_stress_epochs * EXPECTED_EPOCH_MIN,
        End_Time = as.POSIXct(NA, tz = TIMEZONE)
      ))
    }

    if (lab == "NS") {
      return(list(
        Completed = TRUE,
        Duration_Min = n_stress_epochs * EXPECTED_EPOCH_MIN,
        Observed_Stress_Min = n_stress_epochs * EXPECTED_EPOCH_MIN,
        End_Time = target_time
      ))
    }

    if (lab != "S") {
      return(list(
        Completed = FALSE,
        Duration_Min = NA_real_,
        Observed_Stress_Min = n_stress_epochs * EXPECTED_EPOCH_MIN,
        End_Time = as.POSIXct(NA, tz = TIMEZONE)
      ))
    }

    n_stress_epochs <- n_stress_epochs + 1L
    step_min <- step_min + EXPECTED_EPOCH_MIN
  }
}

stress_episodes <- confirmed_onsets[, .(
  Participant,
  Start_Time = DateTime,
  Start_Source_Row = Source_Row,
  DateParsed,
  Day = as.character(Day),
  Period = as.character(Period),
  Activity_ML4 = as.character(Activity_ML4)
)]

episode_summaries <- mapply(
  summarize_confirmed_episode,
  participant = stress_episodes$Participant,
  start_time = stress_episodes$Start_Time,
  onset_date = stress_episodes$DateParsed,
  SIMPLIFY = FALSE
)

stress_episodes[, Completed_Observed_Episode := vapply(
  episode_summaries, function(z) isTRUE(z$Completed), logical(1)
)]
stress_episodes[, Duration_Min := vapply(
  episode_summaries, function(z) z$Duration_Min, numeric(1)
)]
stress_episodes[, Observed_Stress_Min := vapply(
  episode_summaries, function(z) z$Observed_Stress_Min, numeric(1)
)]
stress_episodes[, End_Time := as.POSIXct(
  vapply(episode_summaries, function(z) as.numeric(z$End_Time), numeric(1)),
  origin = "1970-01-01", tz = TIMEZONE
)]

# Number confirmed onsets sequentially within participant.
setorder(stress_episodes, Participant, Start_Time)
stress_episodes[, StressEpisodeNum := seq_len(.N), by = Participant]
stress_episodes[, Episode_ID := sprintf("%s_E%03d", Participant, StressEpisodeNum)]

# Audit what was excluded as a possible observed S start because onset was not
# confirmed. These categories are descriptive only and are not included in the
# primary persistence analysis.
candidate_s_starts <- dt[
  SNS_Stress_Valid == "S" &
    !(Prev_Exactly5 & (Prev_Label %in% "S"))
]

candidate_s_start_audit <- candidate_s_starts[, .(
  Participant, DateTime, DateParsed, Prev_Time, Prev_Date, Prev_Label,
  Gap_From_Prev_Min, Prev_Exactly5, ConfirmedStressOnset,
  Start_Reason = fifelse(
    ConfirmedStressOnset,
    "Confirmed exact NS->S onset",
    fifelse(
      is.na(Prev_Time),
      "Excluded: no previous observation",
      fifelse(
        !Prev_Exactly5,
        "Excluded: previous observation not exact same-day 5 min",
        fifelse(
          is.na(Prev_Label),
          "Excluded: exact previous epoch has no valid stress label",
          "Other"
        )
      )
    )
  )
)]

candidate_s_start_summary <- candidate_s_start_audit[, .N, by = Start_Reason][order(-N)]

episode_definition_summary <- data.table(
  Metric = c(
    "Participants",
    "Valid stress-labeled rows",
    "Observed stress rows",
    "Candidate observed S starts after continuity breaks",
    "Confirmed exact NS->S onsets used as persistence anchors",
    "Confirmed-onset episodes with observed NS termination",
    "Confirmed-onset episodes right-censored before observed NS termination"
  ),
  Value = c(
    uniqueN(dt$Participant),
    sum(!is.na(dt$SNS_Stress_Valid)),
    sum(dt$SNS_Stress_Valid == "S", na.rm = TRUE),
    nrow(candidate_s_starts),
    nrow(stress_episodes),
    sum(stress_episodes$Completed_Observed_Episode),
    sum(!stress_episodes$Completed_Observed_Episode)
  )
)

# Prior completed confirmed-onset history. Only episodes with directly observed NS
# termination contribute duration-based history; censored episodes are never treated
# as completed merely because observation stopped.
stress_episodes[, `:=`(
  Prior_Episode_Count = vapply(seq_len(.N), function(i) {
    if (i == 1L) return(0L)
    sum(Completed_Observed_Episode[seq_len(i - 1L)] &
          is.finite(Duration_Min[seq_len(i - 1L)]))
  }, integer(1)),
  Prior_Episode_Mean_Duration = vapply(seq_len(.N), function(i) {
    if (i == 1L) return(NA_real_)
    z <- Duration_Min[seq_len(i - 1L)]
    z <- z[is.finite(z)]
    if (length(z)) mean(z) else NA_real_
  }, numeric(1)),
  Prior_Episode_Max_Duration = vapply(seq_len(.N), function(i) {
    if (i == 1L) return(NA_real_)
    z <- Duration_Min[seq_len(i - 1L)]
    z <- z[is.finite(z)]
    if (length(z)) max(z) else NA_real_
  }, numeric(1)),
  Minutes_Since_Previous_Episode = vapply(seq_len(.N), function(i) {
    if (i == 1L) return(NA_real_)
    prior_idx <- seq_len(i - 1L)
    prior_idx <- prior_idx[
      Completed_Observed_Episode[prior_idx] & !is.na(End_Time[prior_idx])
    ]
    if (!length(prior_idx)) return(NA_real_)
    as.numeric(difftime(Start_Time[i], End_Time[max(prior_idx)], units = "mins"))
  }, numeric(1))
), by = Participant]

# ---- 6.2 Cumulative participant history strictly BEFORE each row -------------
# These are online quantities: the current row never contributes to its own
# cumulative-history features.

dt[, Prior_Labeled_Count := shift(cumsum(!is.na(Current_S)), fill = 0L),
   by = Participant]
dt[, Prior_Stress_Count := shift(cumsum(fifelse(is.na(Current_S), 0L, Current_S)),
   fill = 0L), by = Participant]
dt[, Prior_Stress_Fraction := fifelse(
  Prior_Labeled_Count > 0,
  Prior_Stress_Count / Prior_Labeled_Count,
  NA_real_
)]

# ---- 6.3 Exact retrospective windows at episode onset -------------------------
# We use exact 5-min lags up to 30 min. No nearest-neighbor matching is allowed.
# If an exact lag is unavailable, that feature is NA and is imputed from outer-
# training data by the existing preprocessing pipeline.

PERSIST_LAGS_MIN <- c(5L, 10L, 15L, 20L, 25L, 30L)

# Exact lookup containing only information available in the raw longitudinal
# record. Stress labels in this lookup already obey the sedentary/driving rule.
history_lookup <- dt[, c(
  list(
    Participant = Participant,
    DateTime = DateTime,
    DateParsed = DateParsed,
    Hist_S = Current_S
  ),
  setNames(lapply(PHYS_VARS, function(v) get(v)), paste0("Hist_", PHYS_VARS))
)]
setkey(history_lookup, Participant, DateTime)

# One row per episode, anchored at the first observed S epoch.
episode_data <- stress_episodes[, .(
  Episode_ID,
  Participant,
  StressEpisodeNum,
  Start_Time,
  Duration_Min,
  Observed_Stress_Min,
  Completed_Observed_Episode,
  Day,
  Period,
  Activity_ML4,
  Prior_Episode_Count,
  Prior_Episode_Mean_Duration,
  Prior_Episode_Max_Duration,
  Minutes_Since_Previous_Episode,
  Start_Source_Row
)]

# Attach onset-row variables directly from dt.
onset_lookup <- dt[, c(
  list(
    Source_Row = Source_Row,
    fold = fold,
    DateParsed = DateParsed,
    Current_S = Current_S,
    Prev_S = Prev_S,
    Current_Run_Min = Current_Run_Min,
    Prior_Labeled_Count = Prior_Labeled_Count,
    Prior_Stress_Count = Prior_Stress_Count,
    Prior_Stress_Fraction = Prior_Stress_Fraction,
    HR_Baseline_Mean = HR_Baseline_Mean
  ),
  setNames(lapply(PHYS_VARS, function(v) get(v)), PHYS_VARS),
  setNames(lapply(intersect(CONTEXT_NUMERIC, names(dt)), function(v) get(v)),
           intersect(CONTEXT_NUMERIC, names(dt)))
)]

episode_data[
  onset_lookup,
  on = .(Start_Source_Row = Source_Row),
  `:=`(
    fold = i.fold,
    DateParsed = i.DateParsed,
    Current_S = i.Current_S,
    Prev_S = i.Prev_S,
    Current_Run_Min = i.Current_Run_Min,
    Prior_Labeled_Count = i.Prior_Labeled_Count,
    Prior_Stress_Count = i.Prior_Stress_Count,
    Prior_Stress_Fraction = i.Prior_Stress_Fraction,
    HR_Baseline_Mean = i.HR_Baseline_Mean
  )
]

# Attach onset physiology and person-level numeric context explicitly.
for (v in PHYS_VARS) {
  map <- dt[, .(Source_Row, value = get(v))]
  setnames(map, "value", paste0("tmp_", v))
  episode_data[map, on = .(Start_Source_Row = Source_Row),
               (v) := get(paste0("i.tmp_", v))]
}

for (v in intersect(CONTEXT_NUMERIC, names(dt))) {
  map <- dt[, .(Source_Row, value = get(v))]
  setnames(map, "value", paste0("tmp_", v))
  episode_data[map, on = .(Start_Source_Row = Source_Row),
               (v) := get(paste0("i.tmp_", v))]
}

# Exact lagged state + physiology.
for (lag_min in PERSIST_LAGS_MIN) {
  lag_tag <- sprintf("lag%02d", lag_min)
  q <- episode_data[, .(
    row_id_internal = .I,
    Participant,
    TargetTime = Start_Time - lag_min * 60,
    OnsetDate = DateParsed
  )]

  hit <- history_lookup[q, on = .(Participant, DateTime = TargetTime)]

  # Protect against crossing midnight/day boundaries.
  same_day <- !is.na(hit$DateParsed) & !is.na(hit$OnsetDate) &
    hit$DateParsed == hit$OnsetDate

  # Audit exact trajectory availability before any imputation.  ExactPresent
  # means an exact same-day row exists. CompletePhys additionally requires all
  # physiology variables used by the trajectory model to be finite at that row.
  present_name <- paste0("ExactPresent_", lag_tag)
  complete_name <- paste0("CompletePhys_", lag_tag)
  episode_data[, (present_name) := FALSE]
  episode_data[, (complete_name) := FALSE]

  if (any(same_day)) {
    episode_data[hit$row_id_internal[same_day], (present_name) := TRUE]

    phys_hit <- as.matrix(
      hit[, paste0("Hist_", PHYS_VARS), with = FALSE]
    )
    complete_same_day <- same_day &
      rowSums(is.finite(phys_hit)) == length(PHYS_VARS)

    if (any(complete_same_day)) {
      episode_data[
        hit$row_id_internal[complete_same_day],
        (complete_name) := TRUE
      ]
    }
  }

  sname <- paste0("S_", lag_tag)
  episode_data[, (sname) := NA_real_]
  episode_data[hit$row_id_internal[same_day],
               (sname) := as.numeric(hit$Hist_S[same_day])]

  for (v in PHYS_VARS) {
    cname <- paste0(v, "_", lag_tag)
    episode_data[, (cname) := NA_real_]
    vals <- hit[[paste0("Hist_", v)]]
    episode_data[hit$row_id_internal[same_day],
                 (cname) := as.numeric(vals[same_day])]
  }
}

# ---- 6.4 Retrospective trajectory summaries ----------------------------------

EXACT_PRESENT_VARS <- paste0("ExactPresent_lag", sprintf("%02d", PERSIST_LAGS_MIN))
COMPLETE_PHYS_VARS <- paste0("CompletePhys_lag", sprintf("%02d", PERSIST_LAGS_MIN))

episode_data[, N_Exact_PreOnset_Epochs :=
               rowSums(as.matrix(.SD)), .SDcols = EXACT_PRESENT_VARS]
episode_data[, N_Complete_Phys_PreOnset_Epochs :=
               rowSums(as.matrix(.SD)), .SDcols = COMPLETE_PHYS_VARS]

trajectory_coverage_summary <- episode_data[, .(
  N_Episodes = .N
), by = .(
  N_Exact_PreOnset_Epochs,
  N_Complete_Phys_PreOnset_Epochs
)][order(N_Complete_Phys_PreOnset_Epochs, N_Exact_PreOnset_Epochs)]

trajectory_threshold_summary <- rbindlist(lapply(
  TRAJECTORY_COMPLETE_EPOCH_THRESHOLDS,
  function(k) {
    episode_data[, .(
      Min_Complete_Phys_Epochs = k,
      N_Episodes = sum(N_Complete_Phys_PreOnset_Epochs >= k),
      Percent_Episodes = 100 * mean(N_Complete_Phys_PreOnset_Epochs >= k),
      N_Participants = uniqueN(Participant[N_Complete_Phys_PreOnset_Epochs >= k])
    )]
  }
))

STATE_LAG_VARS <- paste0("S_lag", sprintf("%02d", PERSIST_LAGS_MIN))
PHYS_LAG_VARS <- unlist(lapply(PHYS_VARS, function(v) {
  paste0(v, "_lag", sprintf("%02d", PERSIST_LAGS_MIN))
}), use.names = FALSE)

# State-history summaries over strictly pre-onset 30 min.
state_lag_mat <- as.matrix(episode_data[, ..STATE_LAG_VARS])
episode_data[, Prior30_Valid_State_Epochs := rowSums(is.finite(state_lag_mat))]
episode_data[, Prior30_S_Fraction := {
  n <- rowSums(is.finite(state_lag_mat))
  s <- rowSums(state_lag_mat, na.rm = TRUE)
  fifelse(n > 0, s / n, NA_real_)
}]
episode_data[, Prior30_S_Count := rowSums(state_lag_mat, na.rm = TRUE)]

# Physiology summaries: mean, SD, linear slope over the exact pre-onset lags.
# Time is coded as -30,-25,...,-5 min, so positive slope means rising toward onset.
for (v in PHYS_VARS) {
  cols <- paste0(v, "_lag", sprintf("%02d", PERSIST_LAGS_MIN))
  m <- as.matrix(episode_data[, ..cols])

  episode_data[, (paste0(v, "_prior30_mean")) := rowMeans(m, na.rm = TRUE)]
  episode_data[!is.finite(get(paste0(v, "_prior30_mean"))),
               (paste0(v, "_prior30_mean")) := NA_real_]

  episode_data[, (paste0(v, "_prior30_sd")) := apply(m, 1, function(z) {
    z <- z[is.finite(z)]
    if (length(z) >= 2L) sd(z) else NA_real_
  })]

  x_time <- -PERSIST_LAGS_MIN
  episode_data[, (paste0(v, "_prior30_slope")) := apply(m, 1, function(z) {
    ok <- is.finite(z)
    if (sum(ok) >= 2L) {
      unname(coef(lm(z[ok] ~ x_time[ok]))[2])
    } else {
      NA_real_
    }
  })]

  # Immediate transition into onset, retained as one component rather than the
  # entire definition of "history".
  episode_data[, (paste0(v, "_delta5_to_onset")) :=
                 get(v) - get(paste0(v, "_lag05"))]
}

PHYS_SUMMARY_VARS <- unlist(lapply(PHYS_VARS, function(v) c(
  paste0(v, "_prior30_mean"),
  paste0(v, "_prior30_sd"),
  paste0(v, "_prior30_slope"),
  paste0(v, "_delta5_to_onset")
)), use.names = FALSE)

HISTORY_NUMERIC <- c(
  # Same state-history variables used in Analysis A. At onset some are constant,
  # but they are retained for conceptual symmetry and auditability.
  "Current_S", "Prev_S", "Current_Run_Min",
  # Exact pre-onset state trajectory.
  STATE_LAG_VARS,
  "Prior30_Valid_State_Epochs", "Prior30_S_Fraction", "Prior30_S_Count",
  # Longer-term subject history, all strictly pre-onset.
  "Prior_Labeled_Count", "Prior_Stress_Count", "Prior_Stress_Fraction",
  "Prior_Episode_Count", "Prior_Episode_Mean_Duration",
  "Prior_Episode_Max_Duration", "Minutes_Since_Previous_Episode"
)

PHYS_CURRENT_NUMERIC <- c(PHYS_VARS, "HR_Baseline_Mean")
PHYS_TRAJECTORY_NUMERIC <- c(PHYS_CURRENT_NUMERIC, PHYS_LAG_VARS, PHYS_SUMMARY_VARS)

# ---- 6.5 Horizon-specific persistence targets with right censoring ------------

# Build one target column per horizon. A confirmed onset remains usable at shorter
# horizons even if ground truth becomes unknown later; it is excluded only from the
# first unresolved horizon onward.
PERSIST_TARGET_COLS <- setNames(
  paste0("PersistY_h", sprintf("%02d", HORIZONS_MIN)),
  HORIZONS_MIN
)

for (h in HORIZONS_MIN) {
  target_col <- PERSIST_TARGET_COLS[[as.character(h)]]
  episode_data[, (target_col) := mapply(
    classify_persistence_horizon,
    participant = Participant,
    start_time = Start_Time,
    onset_date = DateParsed,
    MoreArgs = list(h = h)
  )]
}

persistence_target_audit <- rbindlist(lapply(HORIZONS_MIN, function(h) {
  target_col <- PERSIST_TARGET_COLS[[as.character(h)]]
  y <- episode_data[[target_col]]
  data.table(
    Horizon_Min = h,
    N_Confirmed_Onsets = nrow(episode_data),
    N_Evaluable = sum(!is.na(y)),
    N_Censored = sum(is.na(y)),
    N_Persisted = sum(y == 1L, na.rm = TRUE),
    N_Did_Not_Persist = sum(y == 0L, na.rm = TRUE),
    Prevalence = if (any(!is.na(y))) mean(y, na.rm = TRUE) else NA_real_
  )
}))

# ---- 6.5 Matched persistence model specifications -----------------------------
# These models decompose what is available at onset while keeping exactly the
# same outer/inner participant-separated validation architecture.

PERSIST_MODEL_SPECS <- list(
  HistoryOnly = list(
    num = HISTORY_NUMERIC,
    cat = character()
  ),
  PhysiologyCurrent = list(
    num = PHYS_CURRENT_NUMERIC,
    cat = character()
  ),
  PhysiologyTrajectory = list(
    num = PHYS_TRAJECTORY_NUMERIC,
    cat = character()
  ),
  PhysiologyPlusHistory = list(
    num = unique(c(PHYS_TRAJECTORY_NUMERIC, HISTORY_NUMERIC)),
    cat = character()
  ),
  Full = list(
    num = unique(c(
      PHYS_TRAJECTORY_NUMERIC,
      HISTORY_NUMERIC,
      intersect(CONTEXT_NUMERIC, names(episode_data))
    )),
    cat = intersect(CONTEXT_CATEGORICAL, names(episode_data))
  )
)

persist_prediction_blocks <- list()
persist_tuning_blocks <- list()
ppb <- 0L
ptb <- 0L

# ---- 6.6 Horizon-specific targets and nested participant-separated CV ---------

for (h in HORIZONS_MIN) {
  target_col <- PERSIST_TARGET_COLS[[as.character(h)]]
  task <- copy(episode_data[!is.na(get(target_col))])
  task[, y := as.integer(get(target_col))]
  task[, Horizon_Min := h]

  message("\n------------------------------------------------------------")
  message(sprintf(
    "Episode persistence from confirmed onset | another >=%d min | N=%d evaluable | censored=%d | prevalence=%.3f",
    h, nrow(task), nrow(episode_data) - nrow(task), mean(task$y)
  ))

  for (outer_fold in seq_len(N_OUTER_FOLDS)) {
    train <- task[fold != outer_fold]
    test <- task[fold == outer_fold]

    if (!nrow(train) || !nrow(test)) {
      stop(sprintf(
        "Persistence split failure: horizon=%d fold=%d", h, outer_fold
      ))
    }

    # Base-rate benchmark from outer-training participants only.
    p_base <- rep(mean(train$y), nrow(test))

    ppb <- ppb + 1L
    persist_prediction_blocks[[ppb]] <- data.table(
      Analysis = "EpisodePersistence",
      Horizon_Min = h,
      Model = "BaseRate",
      fold = outer_fold,
      Episode_ID = test$Episode_ID,
      Participant = test$Participant,
      Start_Time = test$Start_Time,
      Duration_Min = test$Duration_Min,
      y = test$y,
      p = p_base,
      threshold = CLASSIFICATION_THRESHOLD
    )

    for (model_name in names(PERSIST_MODEL_SPECS)) {
      message(sprintf(
        "  fold %d/%d | %s", outer_fold, N_OUTER_FOLDS, model_name
      ))

      spec <- PERSIST_MODEL_SPECS[[model_name]]

      fit <- fit_tuned_enet(
        train, spec$num, spec$cat,
        SEED + 500000L + h * 1000L + outer_fold * 100L +
          match(model_name, names(PERSIST_MODEL_SPECS)))
      p <- predict_tuned_enet(fit, test)
      register_preprocessing_audit(fit, "EpisodePersistence", h, model_name, outer_fold)
      tt <- copy(fit$tuning)
      fit_alpha <- fit$alpha
      fit_lambda <- fit$lambda
      fit_threshold <- fit$threshold

      ppb <- ppb + 1L
      persist_prediction_blocks[[ppb]] <- data.table(
        Analysis = "EpisodePersistence",
        Horizon_Min = h,
        Model = model_name,
        fold = outer_fold,
        Episode_ID = test$Episode_ID,
        Participant = test$Participant,
        Start_Time = test$Start_Time,
        Duration_Min = test$Duration_Min,
        y = test$y,
        p = p,
        threshold = fit_threshold
      )

      tt[, `:=`(
        Analysis = "EpisodePersistence",
        Horizon_Min = h,
        Model = model_name,
        Outer_Fold = outer_fold,
        Selected = if (is.finite(fit_alpha) && is.finite(fit_lambda)) {
          alpha == fit_alpha & abs(lambda - fit_lambda) < 1e-15
        } else {
          FALSE
        }
      )]

      ptb <- ptb + 1L
      persist_tuning_blocks[[ptb]] <- tt
    }
  }

  checkpoint <- rbindlist(persist_prediction_blocks, fill = TRUE)
  fwrite(
    checkpoint[Horizon_Min == h],
    file.path(
      CHECKPOINT_DIR,
      sprintf("episode_persistence_redesigned_h%02d.csv", h)
    )
  )
}

persist_pred <- rbindlist(persist_prediction_blocks, fill = TRUE)
persist_tuning <- rbindlist(persist_tuning_blocks, fill = TRUE)

# ---- 6.7 Trajectory-completeness sensitivity ---------------------------------
# Refit Current Physiology, Physiology Trajectory, and Full on matched subsets
# requiring >=4/6 or 6/6 complete exact same-day pre-onset physiology epochs.
# This tests whether the primary conclusion is robust when the trajectory is
# genuinely observed rather than partly imputed.
SENSITIVITY_MODELS <- c("PhysiologyCurrent", "PhysiologyTrajectory", "Full")
trajectory_sensitivity_prediction_blocks <- list()
trajectory_sensitivity_tuning_blocks <- list()
tspb <- 0L
tstb <- 0L

for (min_complete in TRAJECTORY_COMPLETE_EPOCH_THRESHOLDS) {
  eligible_episode_data <- episode_data[
    N_Complete_Phys_PreOnset_Epochs >= min_complete
  ]

  message(sprintf(
    "\n==== TRAJECTORY COMPLETENESS SENSITIVITY: >=%d/6 complete epochs | N=%d ====",
    min_complete, nrow(eligible_episode_data)
  ))

  for (h in HORIZONS_MIN) {
    target_col <- PERSIST_TARGET_COLS[[as.character(h)]]
    task <- copy(eligible_episode_data[!is.na(get(target_col))])
    task[, y := as.integer(get(target_col))]
    task[, Horizon_Min := h]

    for (outer_fold in seq_len(N_OUTER_FOLDS)) {
      train <- task[fold != outer_fold]
      test <- task[fold == outer_fold]

      if (!nrow(train) || !nrow(test)) next
      if (length(unique(train$y)) < 2L) next

      for (model_name in SENSITIVITY_MODELS) {
        spec <- PERSIST_MODEL_SPECS[[model_name]]

        fit <- fit_tuned_enet(
          train, spec$num, spec$cat,
          SEED + 900000L + min_complete * 10000L + h * 1000L +
            outer_fold * 100L + match(model_name, SENSITIVITY_MODELS))
        p <- predict_tuned_enet(fit, test)
        register_preprocessing_audit(fit, "EpisodePersistenceTrajectorySensitivity",
                                     h, model_name, outer_fold, min_complete)

        tspb <- tspb + 1L
        trajectory_sensitivity_prediction_blocks[[tspb]] <- data.table(
          Min_Complete_Phys_Epochs = min_complete,
          Analysis = "EpisodePersistenceTrajectorySensitivity",
          Horizon_Min = h,
          Model = model_name,
          fold = outer_fold,
          Episode_ID = test$Episode_ID,
          Participant = test$Participant,
          y = test$y,
          p = p,
          threshold = fit$threshold
        )

        tt <- copy(fit$tuning)
        tt[, `:=`(
          Min_Complete_Phys_Epochs = min_complete,
          Analysis = "EpisodePersistenceTrajectorySensitivity",
          Horizon_Min = h,
          Model = model_name,
          Outer_Fold = outer_fold,
          Selected = alpha == fit$alpha & abs(lambda - fit$lambda) < 1e-15
        )]
        tstb <- tstb + 1L
        trajectory_sensitivity_tuning_blocks[[tstb]] <- tt
      }
    }
  }
}

trajectory_sensitivity_pred <- if (length(trajectory_sensitivity_prediction_blocks)) {
  rbindlist(trajectory_sensitivity_prediction_blocks, fill = TRUE)
} else {
  data.table()
}

trajectory_sensitivity_tuning <- if (length(trajectory_sensitivity_tuning_blocks)) {
  rbindlist(trajectory_sensitivity_tuning_blocks, fill = TRUE)
} else {
  data.table()
}

# Explicit prevalence table so the changing base rate is visible alongside AUROC.
persist_prevalence_explicit <- persist_pred[
  Model == "BaseRate",
  .(N_Episodes = .N, Prevalence = mean(y)),
  by = Horizon_Min
]

fwrite(
  persist_prevalence_explicit,
  file.path(TABLES_DIR, "episode_persistence_prevalence_explicit.csv")
)


# ------------------------------------------------------------------------------
# 7. Summaries
# ------------------------------------------------------------------------------

summarize_predictions <- function(pred) {
  overall <- pred[, {
    metric_row(y, p, threshold = threshold)
  }, by = .(
    Analysis,
    Horizon_Min,
    Model
  )]

  by_participant <- pred[, {
    metric_row(y, p, threshold = threshold)
  }, by = .(
    Analysis,
    Horizon_Min,
    Model,
    Participant
  )]

  macro <- by_participant[, .(
    N_Participants = uniqueN(Participant),
    N_Participants_With_AUROC = sum(is.finite(AUROC)),
    N_Participants_With_AUPRC = sum(is.finite(AUPRC)),
    N_Participants_With_Balanced_Accuracy = sum(is.finite(Balanced_Accuracy)),
    N_Participants_With_Sensitivity = sum(is.finite(Sensitivity)),
    N_Participants_With_Specificity = sum(is.finite(Specificity)),
    N_Participants_With_Brier = sum(is.finite(Brier)),
    Mean_N = mean(N),
    Mean_Prevalence = mean(Prevalence, na.rm = TRUE),
    AUROC = mean(AUROC, na.rm = TRUE),
    AUPRC = mean(AUPRC, na.rm = TRUE),
    Balanced_Accuracy = mean(Balanced_Accuracy, na.rm = TRUE),
    Sensitivity = mean(Sensitivity, na.rm = TRUE),
    Specificity = mean(Specificity, na.rm = TRUE),
    Brier = mean(Brier, na.rm = TRUE)
  ), by = .(
    Analysis,
    Horizon_Min,
    Model
  )]

  list(
    overall = overall,
    by_participant = by_participant,
    macro = macro
  )
}

state_sum <- summarize_predictions(state_pred)
persist_sum <- summarize_predictions(persist_pred)

trajectory_sensitivity_sum <- if (nrow(trajectory_sensitivity_pred)) {
  # Summarize separately by completeness threshold because summarize_predictions
  # does not include the threshold in its grouping variables.
  rbindlist(lapply(
    TRAJECTORY_COMPLETE_EPOCH_THRESHOLDS,
    function(k) {
      z <- trajectory_sensitivity_pred[Min_Complete_Phys_Epochs == k]
      if (!nrow(z)) return(NULL)
      ss <- summarize_predictions(z)
      ss$macro[, Min_Complete_Phys_Epochs := k]
      ss$macro
    }
  ), fill = TRUE)
} else {
  data.table()
}

# ------------------------------------------------------------------------------
# 7a. Paired participant-level persistence contrasts
# ------------------------------------------------------------------------------
# AUROC is not additive, so these are incremental performance contrasts rather
# than literal percentages of contribution. Each contrast is computed within
# participant and horizon, then participant-bootstrap CIs summarize the mean.

PERSIST_CONTRASTS <- list(
  History_added_to_PhysTrajectory = c("PhysiologyPlusHistory", "PhysiologyTrajectory"),
  PreOnsetTrajectory_added_to_CurrentPhys = c("PhysiologyTrajectory", "PhysiologyCurrent"),
  FullContext_added_to_PhysPlusHistory = c("Full", "PhysiologyPlusHistory"),
  PhysTrajectory_minus_HistoryOnly = c("PhysiologyTrajectory", "HistoryOnly")
)

persist_contrast_rows <- list()
pcr <- 0L

for (h in HORIZONS_MIN) {
  pm <- persist_sum$by_participant[Horizon_Min == h]

  for (contrast_name in names(PERSIST_CONTRASTS)) {
    pair <- PERSIST_CONTRASTS[[contrast_name]]
    a <- pm[Model == pair[1], .(Participant, AUROC_A = AUROC)]
    b <- pm[Model == pair[2], .(Participant, AUROC_B = AUROC)]
    z <- merge(a, b, by = "Participant", all = FALSE)
    z <- z[is.finite(AUROC_A) & is.finite(AUROC_B)]

    if (!nrow(z)) next

    z[, Delta_AUROC := AUROC_A - AUROC_B]

    set.seed(SEED + h * 100L + match(contrast_name, names(PERSIST_CONTRASTS)))
    boot_mean <- replicate(N_BOOT, {
      idx <- sample(seq_len(nrow(z)), size = nrow(z), replace = TRUE)
      mean(z$Delta_AUROC[idx], na.rm = TRUE)
    })

    pcr <- pcr + 1L
    persist_contrast_rows[[pcr]] <- data.table(
      Horizon_Min = h,
      Contrast = contrast_name,
      Model_A = pair[1],
      Model_B = pair[2],
      N_Participants = nrow(z),
      Mean_Delta_AUROC = mean(z$Delta_AUROC, na.rm = TRUE),
      Lower95 = unname(quantile(boot_mean, 0.025, na.rm = TRUE)),
      Upper95 = unname(quantile(boot_mean, 0.975, na.rm = TRUE))
    )
  }
}

persist_incremental_auroc <- if (length(persist_contrast_rows)) {
  rbindlist(persist_contrast_rows, fill = TRUE)
} else {
  data.table()
}

all_macro <- rbindlist(
  list(
    state_sum$macro,
    persist_sum$macro
  ),
  fill = TRUE
)

all_by_participant <- rbindlist(
  list(
    state_sum$by_participant,
    persist_sum$by_participant
  ),
  fill = TRUE
)

# Bootstrap participant-macro CIs.
ci_rows <- list()
cc <- 0L

for (analysis_name in unique(all_by_participant$Analysis)) {
  for (h in unique(all_by_participant[Analysis == analysis_name, Horizon_Min])) {
    for (model_name in unique(
      all_by_participant[
        Analysis == analysis_name &
        Horizon_Min == h,
        Model
      ]
    )) {
      pm <- all_by_participant[
        Analysis == analysis_name &
        Horizon_Min == h &
        Model == model_name
      ]

      for (metric in CI_METRICS) {
        ci <- bootstrap_macro_ci(pm, metric)

        cc <- cc + 1L

        ci_rows[[cc]] <- data.table(
          Analysis = analysis_name,
          Horizon_Min = h,
          Model = model_name,
          Metric = metric,
          N_Participants = sum(is.finite(pm[[metric]])),
          Mean = ci["Mean"],
          Lower95 = ci["Lower95"],
          Upper95 = ci["Upper95"]
        )
      }
    }
  }
}

all_ci <- rbindlist(
  ci_rows,
  fill = TRUE
)

# Apply the same metric-specific participant bootstrap to each matched
# trajectory-completeness sensitivity subset, reported in its own table.
trajectory_sensitivity_ci <- data.table()
if (nrow(trajectory_sensitivity_pred)) {
  sensitivity_ci_blocks <- list()
  sci <- 0L
  for (min_complete in TRAJECTORY_COMPLETE_EPOCH_THRESHOLDS) {
    subset_pred <- trajectory_sensitivity_pred[
      Min_Complete_Phys_Epochs == min_complete]
    if (!nrow(subset_pred)) next
    subset_pm <- summarize_predictions(subset_pred)$by_participant
    for (h in unique(subset_pm$Horizon_Min)) {
      for (model_name in unique(subset_pm[Horizon_Min == h, Model])) {
        pm <- subset_pm[Horizon_Min == h & Model == model_name]
        for (metric in CI_METRICS) {
          ci <- bootstrap_macro_ci(pm, metric)
          sci <- sci + 1L
          sensitivity_ci_blocks[[sci]] <- data.table(
            Min_Complete_Phys_Epochs = min_complete,
            Analysis = "EpisodePersistenceTrajectorySensitivity",
            Horizon_Min = h, Model = model_name, Metric = metric,
            N_Participants = sum(is.finite(pm[[metric]])),
            Mean = ci["Mean"], Lower95 = ci["Lower95"], Upper95 = ci["Upper95"])
        }
      }
    }
  }
  trajectory_sensitivity_ci <- rbindlist(sensitivity_ci_blocks, fill = TRUE)
}


# ------------------------------------------------------------------------------
# 8. Horizon-decay summaries
# ------------------------------------------------------------------------------

# Fit a simple descriptive slope of AUROC versus horizon for each model.
horizon_decay <- all_macro[
  is.finite(AUROC),
  {
    if (.N >= 2L) {
      fit <- lm(AUROC ~ Horizon_Min)
      data.table(
        AUROC_at_shortest_horizon = AUROC[which.min(Horizon_Min)],
        AUROC_at_longest_horizon = AUROC[which.max(Horizon_Min)],
        AUROC_change_short_to_long =
          AUROC[which.max(Horizon_Min)] -
          AUROC[which.min(Horizon_Min)],
        AUROC_slope_per_5min =
          unname(coef(fit)["Horizon_Min"]) * 5
      )
    } else {
      data.table(
        AUROC_at_shortest_horizon = NA_real_,
        AUROC_at_longest_horizon = NA_real_,
        AUROC_change_short_to_long = NA_real_,
        AUROC_slope_per_5min = NA_real_
      )
    }
  },
  by = .(
    Analysis,
    Model
  )
]

# ------------------------------------------------------------------------------
# 9. Write tables
# ------------------------------------------------------------------------------

# Reproducibility/audit tables written first so episode definition and trajectory
# completeness are explicit in every run.
fwrite(
  episode_definition_summary,
  file.path(TABLES_DIR, "episode_definition_summary.csv")
)
fwrite(
  candidate_s_start_audit,
  file.path(TABLES_DIR, "confirmed_onset_candidate_audit.csv")
)
fwrite(
  candidate_s_start_summary,
  file.path(TABLES_DIR, "confirmed_onset_candidate_summary.csv")
)
fwrite(
  persistence_target_audit,
  file.path(TABLES_DIR, "persistence_target_censoring_by_horizon.csv")
)
fwrite(
  trajectory_coverage_summary,
  file.path(TABLES_DIR, "trajectory_preonset_coverage_distribution.csv")
)
fwrite(
  trajectory_threshold_summary,
  file.path(TABLES_DIR, "trajectory_preonset_coverage_thresholds.csv")
)

fwrite(
  state_pred,
  file.path(
    RESULTS_DIR,
    "state_forecast_predictions.csv"
  )
)

fwrite(
  persist_pred,
  file.path(
    RESULTS_DIR,
    "episode_persistence_predictions.csv"
  )
)

fwrite(
  state_tuning,
  file.path(
    TABLES_DIR,
    "state_forecast_tuning.csv"
  )
)

fwrite(
  persist_tuning,
  file.path(
    TABLES_DIR,
    "episode_persistence_tuning.csv"
  )
)

fwrite(
  state_sum$overall,
  file.path(
    TABLES_DIR,
    "state_forecast_performance_overall.csv"
  )
)

fwrite(
  state_sum$macro,
  file.path(
    TABLES_DIR,
    "state_forecast_performance_macro.csv"
  )
)

fwrite(
  persist_sum$overall,
  file.path(
    TABLES_DIR,
    "episode_persistence_performance_overall.csv"
  )
)

fwrite(
  persist_sum$macro,
  file.path(
    TABLES_DIR,
    "episode_persistence_performance_macro.csv"
  )
)

if (nrow(persist_incremental_auroc)) {
  fwrite(
    persist_incremental_auroc,
    file.path(TABLES_DIR, "episode_persistence_incremental_AUROC_95CI.csv")
  )
}

if (nrow(trajectory_sensitivity_pred)) {
  fwrite(
    trajectory_sensitivity_pred,
    file.path(RESULTS_DIR, "episode_persistence_trajectory_sensitivity_predictions.csv")
  )
}
if (nrow(trajectory_sensitivity_tuning)) {
  fwrite(
    trajectory_sensitivity_tuning,
    file.path(TABLES_DIR, "episode_persistence_trajectory_sensitivity_tuning.csv")
  )
}
if (nrow(trajectory_sensitivity_sum)) {
  fwrite(
    trajectory_sensitivity_sum,
    file.path(TABLES_DIR, "episode_persistence_trajectory_sensitivity_macro.csv")
  )
}

if (nrow(trajectory_sensitivity_ci)) {
  fwrite(trajectory_sensitivity_ci,
    file.path(TABLES_DIR, "episode_persistence_trajectory_sensitivity_bootstrap_95CI.csv"))
}

fwrite(
  rbindlist(preprocessing_audit_blocks, fill = TRUE),
  file.path(TABLES_DIR, "preprocessing_partition_audit.csv")
)

fwrite(
  all_ci,
  file.path(
    TABLES_DIR,
    "performance_macro_bootstrap_95CI.csv"
  )
)

fwrite(
  horizon_decay,
  file.path(
    TABLES_DIR,
    "AUROC_horizon_decay_summary.csv"
  )
)

# Prevalence curves.
state_prevalence <- state_pred[
  Model == "BaseRate",
  .(
    N = .N,
    Prevalence = mean(y)
  ),
  by = Horizon_Min
]

persist_prevalence <- persist_pred[
  Model == "BaseRate",
  .(
    N = .N,
    Prevalence = mean(y)
  ),
  by = Horizon_Min
]

fwrite(
  state_prevalence,
  file.path(
    TABLES_DIR,
    "state_forecast_prevalence_by_horizon.csv"
  )
)

fwrite(
  persist_prevalence,
  file.path(
    TABLES_DIR,
    "episode_persistence_prevalence_by_horizon.csv"
  )
)

# ------------------------------------------------------------------------------
# 10. Main manuscript figure
# ------------------------------------------------------------------------------
# One manuscript panel; use primary-assignment fixed-prediction bootstrap CIs.
write_temporal_figure(all_ci, FIGURES_DIR)

# ------------------------------------------------------------------------------
# 11. Configuration + console summary
# ------------------------------------------------------------------------------

config <- data.table(
  Parameter = c(
    "Script version",
    "Analysis name",
    "Seed",
    "Outer folds",
    "Inner folds",
    "Epoch minutes",
    "Horizons",
    "State models",
    "Episode-persistence models",
    "Trajectory completeness sensitivity thresholds",
    "Persistence onset rule",
    "Persistence termination rule",
    "Stable HR baseline definition",
    "Normalized HR definition",
    "HR predictor policy",
    "Baseline availability assumption",
    "Gender in context model",
    "Validation unit",
    "Classification threshold policy",
    "AUPRC definition",
    "Balanced accuracy eligibility",
    "Bootstrap CI metrics",
    "Bootstrap scope",
    "Preprocessing policy",
    "Lambda candidate grid",
    "Inner AUROC aggregation",
    "Repeated outer cross-validation"
  ),
  Value = c(
    SCRIPT_VERSION,
    ANALYSIS_NAME,
    SEED,
    N_OUTER_FOLDS,
    N_INNER_FOLDS,
    EXPECTED_EPOCH_MIN,
    paste(HORIZONS_MIN, collapse = ", "),
    paste(c("BaseRate", names(STATE_MODEL_SPECS)), collapse = " | "),
    paste(c("BaseRate", names(PERSIST_MODEL_SPECS)), collapse = " | "),
    paste(TRAJECTORY_COMPLETE_EPOCH_THRESHOLDS, collapse = ", "),
    "Confirmed exact same-day 5-min valid NS->S transition only",
    "Valid NS establishes non-persistence; missing/unlabeled/invalid epoch, temporal gap, or day boundary causes horizon-specific right censoring",
    "Equally weighted mean of one finite baseline assessment per participant/day across all available days",
    "Epoch HR minus HR_Baseline_Mean in bpm; recalculated in script before deriving lags and summaries",
    "HR_Normalized and HR_Baseline_Mean included; raw HR excluded from all current and trajectory predictor sets",
    "Full-period baseline assessments treated as participant calibration; not prospective baseline acquisition",
    "Excluded by design because of strong cohort imbalance; no gender-effect inference",
    "Participant-separated",
    "Per-model/horizon/outer-fold threshold maximizing participant-macro balanced accuracy on grouped inner-CV probabilities; base-rate benchmark uses 0.5",
    "Non-interpolated average precision; equal scores evaluated together",
    "Both observed outcome classes required within participant; otherwise NA",
    paste(CI_METRICS, collapse = " | "),
    "2000 eligible-participant resamples per metric; fixed held-out predictions and thresholds; no model refitting",
    "Fit medians, category encoding and constant-column filtering independently within each inner-training partition; refit on outer-training data for outer-test prediction",
    "100 prespecified logarithmic values from 100 to 0.00001",
    "Equal-weight mean of within-participant AUROCs from grouped inner-held-out predictions; participants require both outcome classes",
    if (RUN_FOLD_ROBUSTNESS) paste0(
      "Primary assignment retained; ", N_ROBUSTNESS_REPEATS,
      " additional balanced random participant assignments; both primary tasks fully retuned; seeds: ",
      paste(ROBUSTNESS_SEEDS, collapse = ", "),
      "; completeness subsets use primary assignment only; repetitions are not independent samples"
    ) else "Disabled; primary participant assignment retained"
  )
)

fwrite(
  config,
  file.path(
    RESULTS_DIR,
    "analysis_configuration.csv"
  )
)

capture.output(sessionInfo(), file = file.path(RESULTS_DIR, "sessionInfo.txt"))


# ------------------------------------------------------------------------------
# 11a. Fold-assignment robustness for the two PRIMARY analyses
# ------------------------------------------------------------------------------
# Never pool predictions across assignments before computing participant metrics.
# Repeat 0 denotes the primary assignment; 1..5 are additional assignments.
# Across-assignment ranges/SDs describe split sensitivity, not confidence intervals
# and not additional independent participant samples. Completeness subsets are
# reported separately in the primary analysis and are not repeated here.

partition_signature <- function(mapping) {
  groups <- mapping[, .(Members = paste(sort(as.character(Participant)), collapse = "|")), by = fold]
  paste(sort(groups$Members), collapse = ";")
}

robustness_contrasts <- function(pm, repeat_id) {
  rbindlist(lapply(sort(unique(pm$Horizon_Min)), function(h) {
    rbindlist(lapply(names(PERSIST_CONTRASTS), function(nm) {
      pair <- PERSIST_CONTRASTS[[nm]]
      a <- pm[Horizon_Min == h & Model == pair[1], .(Participant, A = AUROC)]
      b <- pm[Horizon_Min == h & Model == pair[2], .(Participant, B = AUROC)]
      z <- merge(a, b, by = "Participant")[is.finite(A) & is.finite(B)]
      data.table(Repeat = repeat_id, Horizon_Min = h, Contrast = nm,
                 Model_A = pair[1], Model_B = pair[2], N_Participants = nrow(z),
                 Mean_Delta_AUROC = if (nrow(z)) mean(z$A - z$B) else NA_real_)
    }))
  }))
}

run_robustness_horizon <- function(task, specs, analysis, h, repeat_id, repeat_seed, folder) {
  prediction_blocks <- tuning_blocks <- audit_blocks <- list()
  for (outer_fold in seq_len(N_OUTER_FOLDS)) {
    message(sprintf("    outer fold %d/%d", outer_fold, N_OUTER_FOLDS))
    train <- task[fold != outer_fold]
    test <- task[fold == outer_fold]
    if (!nrow(test)) next
    if (!nrow(train) || uniqueN(train$y) < 2L) {
      stop("Robustness training lacks both classes: repeat ", repeat_id,
           ", ", analysis, ", horizon ", h, ", fold ", outer_fold)
    }
    # All identifiers are retained for checking held-out coverage.
    id_cols <- intersect(c("Participant", "DateTime", "Episode_ID", "Start_Time"), names(test))
    make_predictions <- function(model, probabilities, threshold) {
      out <- copy(test[, ..id_cols])
      out[, `:=`(Repeat = repeat_id, Analysis = analysis, Horizon_Min = h,
                 Model = model, fold = outer_fold, y = test$y,
                 p = probabilities, threshold = threshold)]
      out
    }
    prediction_blocks[[length(prediction_blocks) + 1L]] <-
      make_predictions("BaseRate", rep(mean(train$y), nrow(test)), CLASSIFICATION_THRESHOLD)
    for (model_name in names(specs)) {
      spec <- specs[[model_name]]
      fit <- fit_tuned_enet(train, spec$num, spec$cat,
                           repeat_seed + h * 1000L + outer_fold * 100L +
                           match(model_name, names(specs)) +
                           if (analysis == "EpisodePersistence") 500000L else 0L)
      prediction_blocks[[length(prediction_blocks) + 1L]] <-
        make_predictions(model_name, predict_tuned_enet(fit, test), fit$threshold)
      tt <- copy(fit$tuning)
      tt[, `:=`(Repeat = repeat_id, Analysis = analysis, Horizon_Min = h,
                Model = model_name, Outer_Fold = outer_fold,
                Selected = alpha == fit$alpha & abs(lambda - fit$lambda) < 1e-15)]
      tuning_blocks[[length(tuning_blocks) + 1L]] <- tt
      aa <- copy(fit$audit)
      aa[, `:=`(Repeat = repeat_id, Analysis = analysis, Horizon_Min = h,
                Model = model_name, Outer_Fold = outer_fold)]
      audit_blocks[[length(audit_blocks) + 1L]] <- aa
    }
  }
  pred <- rbindlist(prediction_blocks, fill = TRUE)
  if (!nrow(pred)) stop("No robustness predictions produced")
  if (any(pred[, .N, by = Model]$N != nrow(task))) stop("Incomplete held-out coverage")
  stem <- paste0(analysis, sprintf("_h%02d", h))
  fwrite(pred, file.path(folder, paste0(stem, "_predictions.csv")))
  fwrite(rbindlist(tuning_blocks, fill = TRUE), file.path(folder, paste0(stem, "_tuning.csv")))
  fwrite(rbindlist(audit_blocks, fill = TRUE), file.path(folder, paste0(stem, "_preprocessing_audit.csv")))
  ss <- summarize_predictions(pred)
  ss$macro[, Repeat := repeat_id]
  ss$by_participant[, Repeat := repeat_id]
  fwrite(ss$by_participant, file.path(folder, paste0(stem, "_participant_metrics.csv")))
  ss
}

if (RUN_FOLD_ROBUSTNESS) {
  ROBUSTNESS_DIR <- file.path(RESULTS_DIR, "Robustness")
  dir.create(ROBUSTNESS_DIR, recursive = TRUE, showWarnings = FALSE)
  primary_map <- unique(participant_summary[, .(Participant, fold)])
  assignments <- list(copy(primary_map)[, `:=`(Repeat = 0L, Seed = SEED)])
  signatures <- partition_signature(primary_map)
  for (rr in seq_len(N_ROBUSTNESS_REPEATS)) {
    ids <- sort(unique(primary_map$Participant))
    mm <- data.table(Participant = ids,
                     fold = make_grouped_foldid(ids, N_OUTER_FOLDS, ROBUSTNESS_SEEDS[rr]))
    sig <- partition_signature(mm)
    if (sig %in% signatures) stop("Repeated fold membership; choose distinct robustness seeds")
    signatures <- c(signatures, sig)
    mm[, `:=`(Repeat = rr, Seed = ROBUSTNESS_SEEDS[rr])]
    assignments[[rr + 1L]] <- mm
  }
  assignment_table <- rbindlist(assignments)
  fwrite(assignment_table, file.path(ROBUSTNESS_DIR, "participant_fold_assignments.csv"))
  macro_blocks <- list(copy(all_macro)[, Repeat := 0L])
  contrast_blocks <- list(robustness_contrasts(persist_sum$by_participant, 0L))
  for (rr in seq_len(N_ROBUSTNESS_REPEATS)) {
    message(sprintf("Robustness assignment %d/%d (seed %d)",
                    rr, N_ROBUSTNESS_REPEATS, ROBUSTNESS_SEEDS[rr]))
    folder <- file.path(ROBUSTNESS_DIR, sprintf("Repeat_%02d", rr))
    dir.create(folder, showWarnings = FALSE)
    mm <- assignment_table[Repeat == rr]
    persist_pm <- list()
    for (h in HORIZONS_MIN) {
      message(sprintf("  Robustness %d: state forecast, horizon %d min", rr, h))
      task <- copy(state_base)
      task[, TargetTime := DateTime + h * 60]
      task[future_lookup, on = .(Participant, TargetTime = DateTime), Future_S := i.Future_S]
      task <- task[!is.na(Future_S)]
      task[, `:=`(y = as.integer(Future_S), Horizon_Min = h)]
      task[mm, on = "Participant", fold := i.fold]
      ss <- run_robustness_horizon(task, STATE_MODEL_SPECS, "StateForecast", h,
                                  rr, ROBUSTNESS_SEEDS[rr], folder)
      macro_blocks[[length(macro_blocks) + 1L]] <- ss$macro
      message(sprintf("  Robustness %d: episode persistence, horizon %d min", rr, h))
      target_col <- PERSIST_TARGET_COLS[[as.character(h)]]
      task <- copy(episode_data[!is.na(get(target_col))])
      task[, `:=`(y = as.integer(get(target_col)), Horizon_Min = h)]
      task[mm, on = "Participant", fold := i.fold]
      ss <- run_robustness_horizon(task, PERSIST_MODEL_SPECS, "EpisodePersistence", h,
                                  rr, ROBUSTNESS_SEEDS[rr], folder)
      macro_blocks[[length(macro_blocks) + 1L]] <- ss$macro
      persist_pm[[length(persist_pm) + 1L]] <- ss$by_participant
      fwrite(rbindlist(macro_blocks, fill = TRUE), file.path(ROBUSTNESS_DIR, "macro_metrics_by_assignment.csv"))
    }
    contrast_blocks[[length(contrast_blocks) + 1L]] <-
      robustness_contrasts(rbindlist(persist_pm), rr)
    fwrite(rbindlist(contrast_blocks), file.path(ROBUSTNESS_DIR, "persistence_contrasts_by_assignment.csv"))
  }
  robustness_macro <- rbindlist(macro_blocks, fill = TRUE)
  # Six assignments by default, including the unchanged primary assignment.
  long <- melt(robustness_macro, id.vars = c("Repeat", "Analysis", "Horizon_Min", "Model"),
               measure.vars = CI_METRICS, variable.name = "Metric", value.name = "Value")
  ranges <- long[, {
    vals <- Value[is.finite(Value)]
    list(N_Assignments = length(vals), Primary_Value = Value[Repeat == 0L][1L],
         Mean = if (length(vals)) mean(vals) else NA_real_,
         SD = if (length(vals) > 1L) sd(vals) else NA_real_,
         Min = if (length(vals)) min(vals) else NA_real_,
         Max = if (length(vals)) max(vals) else NA_real_)
  }, by = .(Analysis, Horizon_Min, Model, Metric)]
  fwrite(ranges, file.path(ROBUSTNESS_DIR, "metric_split_sensitivity.csv"))
  contrasts <- rbindlist(contrast_blocks)
  contrast_ranges <- contrasts[, {
    vals <- Mean_Delta_AUROC[is.finite(Mean_Delta_AUROC)]
    list(N_Assignments = length(vals), Primary_Delta = Mean_Delta_AUROC[Repeat == 0L][1L],
         Mean_Delta = if (length(vals)) mean(vals) else NA_real_,
         Min_Delta = if (length(vals)) min(vals) else NA_real_,
         Max_Delta = if (length(vals)) max(vals) else NA_real_,
         N_Positive = sum(vals > 0), N_Negative = sum(vals < 0), N_Zero = sum(vals == 0))
  }, by = .(Horizon_Min, Contrast, Model_A, Model_B)]
  fwrite(contrast_ranges, file.path(ROBUSTNESS_DIR, "persistence_contrast_split_sensitivity.csv"))
  decay <- robustness_macro[, {
    z <- .SD[is.finite(AUROC)][order(Horizon_Min)]
    list(N_Horizons = nrow(z),
         First_Horizon = if (nrow(z)) z$Horizon_Min[1L] else NA_real_,
         Last_Horizon = if (nrow(z)) tail(z$Horizon_Min, 1L) else NA_real_,
         Last_Minus_First_AUROC = if (nrow(z) >= 2L) tail(z$AUROC, 1L) - z$AUROC[1L] else NA_real_,
         AUROC_Slope_Per_Min = if (nrow(z) >= 2L) unname(coef(lm(AUROC ~ Horizon_Min, data = z))[2L]) else NA_real_)
  }, by = .(Repeat, Analysis, Model)]
  fwrite(decay, file.path(ROBUSTNESS_DIR, "horizon_decay_by_assignment.csv"))
  writeLines(c(
    "Repeat 0 is the unchanged primary assignment; the other repeats use new participant memberships.",
    "Each additional assignment repeats grouped inner tuning, partition-specific preprocessing, outer fitting, and threshold selection for both primary tasks.",
    "All primary metrics are computed within each assignment before across-assignment summaries.",
    "Mean, SD, and range describe sensitivity to the split and are not confidence intervals.",
    "Assignments reuse the same cohort; no independent replication or increase in participant sample size is implied.",
    "The existing participant-bootstrap intervals and trajectory-completeness analyses use the primary assignment.",
    "An AUROC slope or last-minus-first difference below zero indicates declining discrimination with horizon."
  ), file.path(ROBUSTNESS_DIR, "README.txt"))
  message("Fold-assignment robustness complete: ", ROBUSTNESS_DIR)
}

RUN_END <- Sys.time()

# Update run metadata with completion time and runtime.
fwrite(
  data.table(
    Script_Version = SCRIPT_VERSION,
    Analysis_Name = ANALYSIS_NAME,
    Run_Started = format(RUN_START, "%Y-%m-%d %H:%M:%S %Z"),
    Run_Completed = format(RUN_END, "%Y-%m-%d %H:%M:%S %Z"),
    Runtime_Minutes = as.numeric(difftime(RUN_END, RUN_START, units = "mins")),
    Data_File = basename(DATA_PATH)
  ),
  file.path(RESULTS_DIR, "run_metadata.csv")
)

message("\n================ ANALYSIS COMPLETE ================")
message("Results: ", RESULTS_DIR)

message(sprintf(
  "Runtime: %.1f minutes",
  as.numeric(
    difftime(
      RUN_END,
      RUN_START,
      units = "mins"
    )
  )
))

message("\nState-forecast participant-macro performance:")
print(
  state_sum$macro[
    order(
      Horizon_Min,
      Model
    )
  ]
)

message("\nEpisode-persistence participant-macro performance:")
print(
  persist_sum$macro[
    order(
      Horizon_Min,
      Model
    )
  ]
)

message("\nEpisode-definition summary:")
print(episode_definition_summary)
message("\nConfirmed-onset candidate summary:")
print(candidate_s_start_summary)
message("\nPersistence target censoring by horizon:")
print(persistence_target_audit)
message("\nTrajectory completeness thresholds:")
print(trajectory_threshold_summary)
if (nrow(trajectory_sensitivity_sum)) {
  message("\nTrajectory-completeness sensitivity participant-macro performance:")
  print(trajectory_sensitivity_sum[order(Min_Complete_Phys_Epochs, Horizon_Min, Model)])
}

message("\nAUROC horizon-decay summary:")
print(
  horizon_decay[
    order(
      Analysis,
      Model
    )
  ]
)

message("\nDone.")

} # end full-analysis branch (FIGURE_ONLY == FALSE)
