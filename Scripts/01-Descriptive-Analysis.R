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
# STREL II | 01 - Descriptive analysis
# ==============================================================================
# Purpose
#   Descriptive/exploratory analysis of SNS-derived Stress (S) / No Stress (NS)
#   temporal structure in the STREL II dataset.
#
# Key goals
#   1) Visualize S/NS/missing labels across the full cohort as a participant x
#      5-minute-epoch heatmap.
#   2) Identify stress episodes using STRICT temporal continuity:
#        - consecutive S labels exactly 5 minutes apart belong to one episode;
#        - NS, missing/unlabeled rows, a gap >5 min, or a new study date breaks
#          an episode.
#   3) Quantify episode duration, flip-flopping, prevalence, and stress burden.
#   4) Describe these quantities by day type (WD1, WD2, CD, ND),
#      chronological study-day order, Activity_ML4, and Period.
#   5) Reproduce manuscript Figure 1 and export additional exploratory
#      summaries (not reported as results in the manuscript). No models are fit.
#
# Folder layout expected
#   <repository>/
#     Data/STREL-II.csv
#     Scripts/01-Descriptive-Analysis.R
#     Results/Descriptive-Analysis/
#
# Notes
#   - SNS_Stress is never imputed or forward-filled.
#   - All labeled SNS_Stress rows in the current dataset are expected to be
#     sedentary according to PA_Activity; Activity_ML4 further distinguishes
#     Driving / Work / NonWork context.
#   - Observed-run duration summaries are exploratory and do not represent
#     the censoring-aware persistence targets used by script 02.
# ============================================================================== 

set.seed(20260923L)
RUN_START <- Sys.time()

# ------------------------------------------------------------------------------
# 0. Packages and configuration
# ------------------------------------------------------------------------------
required_packages <- c("data.table", "ggplot2", "scales")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                               quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing_packages)) {
  stop("Install required packages first: ", paste(missing_packages, collapse = ", "))
}

library(data.table)
library(ggplot2)
library(scales)

DATA_FILE <- "STREL-II.csv"
OVERWRITE_RESULTS <- "--overwrite" %in% commandArgs(trailingOnly = TRUE)
TIMEZONE <- "America/Chicago"
EXPECTED_EPOCH_MIN <- 5
GAP_TOLERANCE_MIN <- 1e-8

# Candidate thresholds only; this script does NOT declare any one of them to be
# the definition of sustained stress.
DURATION_THRESHOLDS_MIN <- c(10L, 15L, 20L, 30L, 60L)

DAY_TYPE_LEVELS <- c("WD1", "WD2", "CD", "ND")
PERIOD_LEVELS <- c("Morning", "Afternoon", "Evening", "Night")

# Heatmap colors. These are intentionally configurable in one place.
COLOR_STRESS <- "#B22222"          # red = Stress
COLOR_NOSTRESS <- "grey72"         # gray = No Stress
COLOR_MISSING <- "white"           # white = missing/unlabeled

# ------------------------------------------------------------------------------
# 1. Locate repository and establish results folders
# ------------------------------------------------------------------------------
get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit)) return(normalizePath(sub("^--file=", "", hit[1]),
                                       winslash = "/", mustWork = FALSE))
  nf <- sys.nframe()
  if (nf > 0L) {
    for (i in rev(seq_len(nf))) {
      ofile <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
      if (!is.null(ofile) && length(ofile) == 1L && nzchar(ofile)) {
        return(normalizePath(ofile, winslash = "/", mustWork = FALSE))
      }
    }
  }
  NA_character_
}

SCRIPT_PATH <- get_script_path()

candidate_data_paths <- c(
  if (is.finite(nchar(SCRIPT_PATH)) && !is.na(SCRIPT_PATH)) {
    file.path(dirname(dirname(SCRIPT_PATH)), "Data", DATA_FILE)
  } else character(),
  file.path(getwd(), "Data", DATA_FILE),
  file.path(getwd(), "..", "Data", DATA_FILE)
)

candidate_data_paths <- unique(candidate_data_paths)
existing_paths <- candidate_data_paths[file.exists(candidate_data_paths)]
if (!length(existing_paths)) {
  stop(
    "Could not find ", DATA_FILE, ". Checked:\n  ",
    paste(candidate_data_paths, collapse = "\n  ")
  )
}

DATA_PATH <- normalizePath(existing_paths[1], winslash = "/")
PROJECT_DIR <- dirname(dirname(DATA_PATH))
RESULTS_DIR <- file.path(PROJECT_DIR, "Results", "Descriptive-Analysis")
TABLES_DIR <- file.path(RESULTS_DIR, "Tables")
FIGURES_DIR <- file.path(RESULTS_DIR, "Figures")

if (dir.exists(RESULTS_DIR) &&
    length(list.files(RESULTS_DIR, all.files = TRUE, no.. = TRUE)) &&
    !OVERWRITE_RESULTS) {
  stop("Results already exist: ", RESULTS_DIR,
       ". Archive the folder or rerun with --overwrite to replace generated files.")
}

dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)

message("Reading: ", DATA_PATH)
message("Results will be written to: ", RESULTS_DIR)

# ------------------------------------------------------------------------------
# 2. Read and validate data
# ------------------------------------------------------------------------------
# CSV timestamps are local wall-clock strings without timezone offsets.
# Prevent fread from auto-parsing Time as UTC before local-time parsing.
dt <- fread(DATA_PATH, na.strings = c("", "NA", "N/A"),
            colClasses = c(Time = "character"))

required_cols <- c(
  "Participant", "Date", "Time", "Day", "SNS_Stress",
  "PA_Activity", "Activity_ML4", "Period"
)
missing_cols <- setdiff(required_cols, names(dt))
if (length(missing_cols)) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# Preserve original row identity for audits.
dt[, Source_Row := .I]

dt[, DateParsed := as.IDate(Date)]
dt[, DateTime := as.POSIXct(Time, format = "%Y-%m-%d %H:%M:%S",
                           tz = TIMEZONE)]

if (anyNA(dt$DateParsed)) stop("Some Date values could not be parsed.")
if (anyNA(dt$DateTime)) stop("Some Time values could not be parsed as POSIXct.")
if (any(format(dt$DateTime, "%Y-%m-%d %H:%M:%S", tz = TIMEZONE) != dt$Time)) {
  stop("Timestamp parsing changed the supplied local clock times.")
}

setorder(dt, Participant, DateTime, Source_Row)

dt[, StressState := fcase(
  SNS_Stress == "S", "Stress",
  SNS_Stress == "NS", "No Stress",
  default = "Missing / unlabeled"
)]

dt[, StressState := factor(
  StressState,
  levels = c("Stress", "No Stress", "Missing / unlabeled")
)]

dt[, Is_Labeled := SNS_Stress %in% c("S", "NS")]
dt[, Is_Stress := SNS_Stress == "S"]

# ------------------------------------------------------------------------------
# 3. Chronological study-day mapping
# ------------------------------------------------------------------------------
# Day is a contextual day type (WD1, WD2, CD, ND), not necessarily chronological
# order. Derive chronological study-day order from Date within each participant.
day_map <- unique(dt[, .(Participant, DateParsed, Day)])
setorder(day_map, Participant, DateParsed)
day_map[, StudyDayOrder := seq_len(.N), by = Participant]

dt[day_map, on = .(Participant, DateParsed), StudyDayOrder := i.StudyDayOrder]

# Detect unusual situations such as duplicate day-type labels or <4 observed days.
day_pattern <- day_map[, .(
  N_Observed_Days = .N,
  DayType_Sequence = paste(Day, collapse = " > ")
), by = Participant]

# Figure 1 uses local wall-clock time on a fixed midnight-to-midnight axis.
# Read clock components directly so daylight-saving dates still share a 24-hour
# display. Each timestamp marks the start of its displayed 5-minute epoch.
dt[, ClockMinute :=
     as.integer(format(DateTime, "%H", tz = TIMEZONE)) * 60 +
     as.integer(format(DateTime, "%M", tz = TIMEZONE)) +
     as.numeric(format(DateTime, "%S", tz = TIMEZONE)) / 60]
dt[, Heatmap_Clock_Center := ClockMinute + EXPECTED_EPOCH_MIN / 2]

# Align observation days by contextual day type, not calendar order.
# Keep StudyDayOrder for the chronological descriptive tables elsewhere.
if (anyNA(dt$Day) || any(!dt$Day %in% DAY_TYPE_LEVELS)) {
  stop("Figure 1 requires Day values WD1, WD2, CD, or ND.")
}
heatmap_day_counts <- unique(dt[, .(Participant, Day, DateParsed)])[
  , .N, by = .(Participant, Day)
]
# A study-day label may span calendar dates, including a recording crossing
# midnight. Retain its supplied day type and plot its actual local clock times.
dt[, Heatmap_Day_Type := factor(Day, levels = DAY_TYPE_LEVELS)]

# ------------------------------------------------------------------------------
# 4. Temporal continuity and transition audit
# ------------------------------------------------------------------------------
dt[, `:=`(
  Prev_Label = shift(SNS_Stress),
  Prev_Time = shift(DateTime),
  Prev_Date = shift(DateParsed)
), by = Participant]

dt[, Gap_From_Prev_Min := as.numeric(
  difftime(DateTime, Prev_Time, units = "mins")
)]

dt[, Consecutive_5min :=
     !is.na(Prev_Time) &
     !is.na(Gap_From_Prev_Min) &
     abs(Gap_From_Prev_Min - EXPECTED_EPOCH_MIN) <= GAP_TOLERANCE_MIN &
     DateParsed == Prev_Date]

dt[, Consecutive_Labeled_5min :=
     Consecutive_5min &
     SNS_Stress %in% c("S", "NS") &
     Prev_Label %in% c("S", "NS")]

dt[, Transition := fifelse(
  Consecutive_Labeled_5min,
  paste0(Prev_Label, "->", SNS_Stress),
  NA_character_
)]

transition_overall <- dt[!is.na(Transition), .N, by = Transition]
transition_overall[, Percent := 100 * N / sum(N)]
setorder(transition_overall, Transition)

transition_by_participant <- dt[!is.na(Transition), .(
  N_Consecutive_Labeled_Pairs = .N,
  N_Flips = sum(Prev_Label != SNS_Stress),
  N_NS_to_S = sum(Transition == "NS->S"),
  N_S_to_NS = sum(Transition == "S->NS"),
  N_S_to_S = sum(Transition == "S->S"),
  N_NS_to_NS = sum(Transition == "NS->NS"),
  Flip_Rate = mean(Prev_Label != SNS_Stress)
), by = Participant]

# ------------------------------------------------------------------------------
# 5. Identify stress episodes under strict temporal continuity
# ------------------------------------------------------------------------------
# A new stress episode begins whenever the current row is S and the immediately
# preceding row is not a consecutive 5-min S on the same Date.
dt[, StressEpisodeStart :=
     !is.na(SNS_Stress) &
     SNS_Stress == "S" &
     !(Consecutive_5min & (Prev_Label %in% "S"))]

dt[, StressEpisodeStart := StressEpisodeStart %in% TRUE]

dt[, StressEpisodeNum := cumsum(fifelse(StressEpisodeStart, 1L, 0L)),
   by = Participant]

mode_safe <- function(x) {
  x <- x[!is.na(x) & nzchar(as.character(x))]
  if (!length(x)) return(NA_character_)
  tab <- sort(table(x), decreasing = TRUE)
  names(tab)[1]
}

stress_episodes <- dt[SNS_Stress == "S", .(
  Start_Time = min(DateTime),
  End_Time = max(DateTime),
  Date = as.character(DateParsed[1]),
  Day_Type = as.character(Day[1]),
  Study_Day_Order = StudyDayOrder[1],
  N_Epochs = .N,
  Duration_Min = .N * EXPECTED_EPOCH_MIN,
  Onset_Period = as.character(Period[1]),
  Onset_Activity = as.character(Activity_ML4[1]),
  Dominant_Period = mode_safe(as.character(Period)),
  Dominant_Activity = mode_safe(as.character(Activity_ML4))
), by = .(Participant, StressEpisodeNum)]

stress_episodes[, Episode_ID := sprintf("%s_E%03d", Participant, StressEpisodeNum)]
setcolorder(stress_episodes, c(
  "Episode_ID", "Participant", "StressEpisodeNum", "Date", "Day_Type",
  "Study_Day_Order", "Start_Time", "End_Time", "N_Epochs", "Duration_Min",
  "Onset_Period", "Onset_Activity", "Dominant_Period", "Dominant_Activity"
))
setorder(stress_episodes, Participant, Start_Time)

# ------------------------------------------------------------------------------
# 6. Episode-duration distributions and stress burden
# ------------------------------------------------------------------------------
episode_duration_exact <- stress_episodes[, .N, by = Duration_Min]
episode_duration_exact[, Percent_of_Episodes := 100 * N / sum(N)]
setorder(episode_duration_exact, Duration_Min)

# Human-readable duration bins for figures/tables.
stress_episodes[, Duration_Bin := cut(
  Duration_Min,
  breaks = c(-Inf, 5, 10, 15, 20, 30, 60, Inf),
  labels = c("5", "10", "15", "20", "25-30", "35-60", ">60"),
  right = TRUE
)]

episode_duration_binned <- stress_episodes[, .N, by = Duration_Bin]
episode_duration_binned[, Percent_of_Episodes := 100 * N / sum(N)]

episode_burden_thresholds <- rbindlist(lapply(DURATION_THRESHOLDS_MIN, function(th) {
  total_episode_min <- sum(stress_episodes$Duration_Min)
  qualifying <- stress_episodes[Duration_Min >= th]
  data.table(
    Threshold_Min = th,
    N_Episodes_Total = nrow(stress_episodes),
    N_Episodes_At_Least_Threshold = nrow(qualifying),
    Percent_Episodes_At_Least_Threshold = 100 * nrow(qualifying) / nrow(stress_episodes),
    Total_Stress_Minutes = total_episode_min,
    Stress_Minutes_In_Qualifying_Episodes = sum(qualifying$Duration_Min),
    Percent_Stress_Time_In_Qualifying_Episodes =
      100 * sum(qualifying$Duration_Min) / total_episode_min
  )
}))

# Survival-like descriptive curve: P(episode duration >= d).
unique_durations <- sort(unique(stress_episodes$Duration_Min))
episode_survival_curve <- rbindlist(lapply(unique_durations, function(d) {
  data.table(
    Duration_Min = d,
    Percent_Episodes_At_Least = 100 * mean(stress_episodes$Duration_Min >= d),
    Percent_Stress_Time_In_Episodes_At_Least =
      100 * sum(stress_episodes[Duration_Min >= d, Duration_Min]) /
      sum(stress_episodes$Duration_Min)
  )
}))

# ------------------------------------------------------------------------------
# 7. Participant-level characterization
# ------------------------------------------------------------------------------
participant_label_summary <- dt[, .(
  N_Total_Rows = .N,
  N_Labeled = sum(Is_Labeled),
  N_Stress = sum(SNS_Stress == "S", na.rm = TRUE),
  N_NoStress = sum(SNS_Stress == "NS", na.rm = TRUE),
  N_Unlabeled = sum(!Is_Labeled),
  Stress_Prevalence = if (sum(Is_Labeled) > 0L) {
    mean(SNS_Stress[Is_Labeled] == "S")
  } else NA_real_
), by = Participant]

participant_episode_summary <- stress_episodes[, .(
  N_Stress_Episodes = .N,
  Mean_Episode_Duration_Min = mean(Duration_Min),
  Median_Episode_Duration_Min = median(Duration_Min),
  Longest_Episode_Min = max(Duration_Min),
  N_Episodes_At_Least_10 = sum(Duration_Min >= 10),
  N_Episodes_At_Least_15 = sum(Duration_Min >= 15),
  N_Episodes_At_Least_20 = sum(Duration_Min >= 20),
  N_Episodes_At_Least_30 = sum(Duration_Min >= 30),
  Percent_Episodes_At_Least_15 = 100 * mean(Duration_Min >= 15),
  Percent_Episodes_At_Least_20 = 100 * mean(Duration_Min >= 20),
  Percent_Stress_Time_In_Episodes_At_Least_15 =
    100 * sum(Duration_Min[Duration_Min >= 15]) / sum(Duration_Min),
  Percent_Stress_Time_In_Episodes_At_Least_20 =
    100 * sum(Duration_Min[Duration_Min >= 20]) / sum(Duration_Min)
), by = Participant]

participant_summary <- merge(
  participant_label_summary,
  participant_episode_summary,
  by = "Participant",
  all.x = TRUE
)
participant_summary <- merge(
  participant_summary,
  transition_by_participant,
  by = "Participant",
  all.x = TRUE
)
participant_summary <- merge(
  participant_summary,
  day_pattern,
  by = "Participant",
  all.x = TRUE
)

# Participants with zero stress episodes get zeros for count-like episode columns.
zero_fill_cols <- c(
  "N_Stress_Episodes", "N_Episodes_At_Least_10", "N_Episodes_At_Least_15",
  "N_Episodes_At_Least_20", "N_Episodes_At_Least_30"
)
for (v in intersect(zero_fill_cols, names(participant_summary))) {
  set(participant_summary, which(is.na(participant_summary[[v]])), v, 0)
}

setorder(participant_summary, -Stress_Prevalence, Participant)

# Participant-specific burden across candidate duration thresholds.
participant_burden_thresholds <- rbindlist(lapply(DURATION_THRESHOLDS_MIN, function(th) {
  stress_episodes[, .(
    N_Episodes = .N,
    N_Episodes_At_Least = sum(Duration_Min >= th),
    Percent_Episodes_At_Least = 100 * mean(Duration_Min >= th),
    Percent_Stress_Time_In_Episodes_At_Least =
      100 * sum(Duration_Min[Duration_Min >= th]) / sum(Duration_Min)
  ), by = Participant][, Threshold_Min := th]
}))

# ------------------------------------------------------------------------------
# 8. Contextual descriptive summaries
# ------------------------------------------------------------------------------
summarize_epoch_context <- function(data, group_var) {
  data[Is_Labeled == TRUE, .(
    N_Labeled = .N,
    N_Stress = sum(SNS_Stress == "S"),
    N_NoStress = sum(SNS_Stress == "NS"),
    Stress_Prevalence = mean(SNS_Stress == "S")
  ), by = group_var]
}

summary_by_day_type <- summarize_epoch_context(dt, "Day")
summary_by_study_day <- summarize_epoch_context(dt, "StudyDayOrder")
summary_by_activity <- summarize_epoch_context(dt, "Activity_ML4")
summary_by_period <- summarize_epoch_context(dt, "Period")

# Episode-level contextual descriptions using episode onset context/day.
episode_summary_by_day_type <- stress_episodes[, .(
  N_Episodes = .N,
  Median_Duration_Min = median(Duration_Min),
  Mean_Duration_Min = mean(Duration_Min),
  Longest_Duration_Min = max(Duration_Min),
  Percent_At_Least_15_Min = 100 * mean(Duration_Min >= 15),
  Percent_At_Least_20_Min = 100 * mean(Duration_Min >= 20)
), by = Day_Type]

episode_summary_by_study_day <- stress_episodes[, .(
  N_Episodes = .N,
  Median_Duration_Min = median(Duration_Min),
  Mean_Duration_Min = mean(Duration_Min),
  Longest_Duration_Min = max(Duration_Min),
  Percent_At_Least_15_Min = 100 * mean(Duration_Min >= 15),
  Percent_At_Least_20_Min = 100 * mean(Duration_Min >= 20)
), by = Study_Day_Order]

episode_summary_by_onset_activity <- stress_episodes[, .(
  N_Episodes = .N,
  Median_Duration_Min = median(Duration_Min),
  Mean_Duration_Min = mean(Duration_Min),
  Longest_Duration_Min = max(Duration_Min),
  Percent_At_Least_15_Min = 100 * mean(Duration_Min >= 15),
  Percent_At_Least_20_Min = 100 * mean(Duration_Min >= 20)
), by = Onset_Activity]

episode_summary_by_onset_period <- stress_episodes[, .(
  N_Episodes = .N,
  Median_Duration_Min = median(Duration_Min),
  Mean_Duration_Min = mean(Duration_Min),
  Longest_Duration_Min = max(Duration_Min),
  Percent_At_Least_15_Min = 100 * mean(Duration_Min >= 15),
  Percent_At_Least_20_Min = 100 * mean(Duration_Min >= 20)
), by = Onset_Period]

# ------------------------------------------------------------------------------
# 9. Additional audits
# ------------------------------------------------------------------------------
# Confirm where observed SNS labels occur with respect to PA_Activity.
labeled_activity_audit <- dt[Is_Labeled == TRUE, .N, by = .(PA_Activity, Activity_ML4)]
labeled_activity_audit[, Percent := 100 * N / sum(N)]
setorder(labeled_activity_audit, -N)

# Five-minute timing audit, including missing-label interruptions.
timing_audit <- dt[!is.na(Prev_Time), .(
  N_Pairs = .N,
  Percent_Exactly_5min = 100 * mean(abs(Gap_From_Prev_Min - EXPECTED_EPOCH_MIN) <= GAP_TOLERANCE_MIN),
  Percent_Gap_GT_5min = 100 * mean(Gap_From_Prev_Min > EXPECTED_EPOCH_MIN + GAP_TOLERANCE_MIN),
  Median_Gap_Min = median(Gap_From_Prev_Min, na.rm = TRUE),
  Max_Gap_Min = max(Gap_From_Prev_Min, na.rm = TRUE)
)]

# ------------------------------------------------------------------------------
# 10. Save tables BEFORE plotting
# ------------------------------------------------------------------------------
fwrite(day_map, file.path(TABLES_DIR, "participant_day_mapping.csv"))
fwrite(day_pattern, file.path(TABLES_DIR, "participant_day_sequences.csv"))
fwrite(transition_overall, file.path(TABLES_DIR, "stress_transition_counts_overall.csv"))
fwrite(transition_by_participant, file.path(TABLES_DIR, "stress_transition_counts_by_participant.csv"))
fwrite(stress_episodes, file.path(TABLES_DIR, "stress_episodes.csv"))
fwrite(episode_duration_exact, file.path(TABLES_DIR, "episode_duration_distribution_exact.csv"))
fwrite(episode_duration_binned, file.path(TABLES_DIR, "episode_duration_distribution_binned.csv"))
fwrite(episode_burden_thresholds, file.path(TABLES_DIR, "episode_burden_by_duration_threshold.csv"))
fwrite(episode_survival_curve, file.path(TABLES_DIR, "episode_duration_survival_curve.csv"))
fwrite(participant_summary, file.path(TABLES_DIR, "participant_stress_episode_summary.csv"))
fwrite(participant_burden_thresholds, file.path(TABLES_DIR, "participant_burden_by_duration_threshold.csv"))
fwrite(summary_by_day_type, file.path(TABLES_DIR, "stress_prevalence_by_day_type.csv"))
fwrite(summary_by_study_day, file.path(TABLES_DIR, "stress_prevalence_by_chronological_study_day.csv"))
fwrite(summary_by_activity, file.path(TABLES_DIR, "stress_prevalence_by_activity_ML4.csv"))
fwrite(summary_by_period, file.path(TABLES_DIR, "stress_prevalence_by_period.csv"))
fwrite(episode_summary_by_day_type, file.path(TABLES_DIR, "episode_summary_by_day_type.csv"))
fwrite(episode_summary_by_study_day, file.path(TABLES_DIR, "episode_summary_by_chronological_study_day.csv"))
fwrite(episode_summary_by_onset_activity, file.path(TABLES_DIR, "episode_summary_by_onset_activity.csv"))
fwrite(episode_summary_by_onset_period, file.path(TABLES_DIR, "episode_summary_by_onset_period.csv"))
fwrite(labeled_activity_audit, file.path(TABLES_DIR, "labeled_activity_audit.csv"))
fwrite(timing_audit, file.path(TABLES_DIR, "timing_audit.csv"))

# A compact analysis configuration file for reproducibility.
config <- data.table(
  Parameter = c(
    "Data file", "Timezone", "Expected epoch minutes",
    "Duration thresholds minutes", "Heatmap Stress color",
    "Heatmap No Stress color", "Heatmap missing color",
    "Episode continuity rule"
  ),
  Value = c(
    DATA_FILE,
    TIMEZONE,
    as.character(EXPECTED_EPOCH_MIN),
    paste(DURATION_THRESHOLDS_MIN, collapse = ","),
    COLOR_STRESS,
    COLOR_NOSTRESS,
    COLOR_MISSING,
    "S labels exactly 5 min apart on same Date; NS/missing/gap/new Date breaks episode"
  )
)
fwrite(config, file.path(RESULTS_DIR, "analysis_configuration.csv"))

# ------------------------------------------------------------------------------
# 11. Manuscript-oriented figures
# ------------------------------------------------------------------------------
save_both <- function(plot_obj, stem, width = 8, height = 6) {
  ggsave(
    file.path(FIGURES_DIR, paste0(stem, ".png")),
    plot_obj, width = width, height = height, units = "in", dpi = 300,
    bg = "white"
  )
  ggsave(
    file.path(FIGURES_DIR, paste0(stem, ".pdf")),
    plot_obj, width = width, height = height, units = "in",
    bg = "white"
  )
}

# ---- Figure 1: cohort heatmap ordered by overall stress prevalence ------------
participant_order <- participant_summary[order(Stress_Prevalence, Participant), Participant]
dt[, Participant_Heat := factor(Participant, levels = participant_order)]

# Collapse duplicate display positions only when their labels are compatible.
# Unlabeled rows must not paint over an observed label at the same position.
# Do not silently overlay conflicting S and NS observations from different dates.
heatmap_conflicts <- dt[, .(
  Has_S = any(SNS_Stress == "S", na.rm = TRUE),
  Has_NS = any(SNS_Stress == "NS", na.rm = TRUE)
), by = .(Participant, Day, ClockMinute)][Has_S & Has_NS]
if (nrow(heatmap_conflicts)) {
  print(heatmap_conflicts)
  stop("Figure 1 has conflicting stress labels at the same participant/day-type/clock time.")
}
heatmap_dt <- dt[, .(
  StressState = if (any(SNS_Stress == "S", na.rm = TRUE)) {
    "Stress"
  } else if (any(SNS_Stress == "NS", na.rm = TRUE)) {
    "No Stress"
  } else {
    "Missing / unlabeled"
  }
), by = .(Participant, Day, ClockMinute, Heatmap_Clock_Center)]
heatmap_dt[, Participant_Heat := factor(Participant, levels = participant_order)]
heatmap_dt[, Heatmap_Day_Type := factor(Day, levels = DAY_TYPE_LEVELS)]
heatmap_dt[, StressState := factor(
  StressState, levels = c("Stress", "No Stress", "Missing / unlabeled")
)]

# The missing/unlabeled key is white with a visible outline; the heatmap itself
# retains white tiles without outlines. Other legend keys retain solid fills.
draw_key_stress_heatmap <- function(data, params, size) {
  missing_key <- tolower(data$fill) %in% c("white", "#ffffff", "#ffffffff")
  # Draw the rectangle explicitly: draw_key_rect can discard its border.
  grid::rectGrob(
    width = grid::unit(0.8, "npc"),
    height = grid::unit(0.8, "npc"),
    gp = grid::gpar(
      fill = data$fill,
      col = if (isTRUE(missing_key)) "grey35" else NA_character_,
      lwd = 0.8
    )
  )
}

p1 <- ggplot(heatmap_dt, aes(x = Heatmap_Clock_Center,
                     y = Participant_Heat, fill = StressState)) +
  geom_tile(width = EXPECTED_EPOCH_MIN, height = 0.92,
            key_glyph = draw_key_stress_heatmap) +
  facet_grid(. ~ Heatmap_Day_Type, drop = FALSE) +
  # Subtle dividers at the right edge of each panel except the last.
  geom_vline(
    data = data.table(
      Heatmap_Day_Type = factor(DAY_TYPE_LEVELS[-length(DAY_TYPE_LEVELS)],
                               levels = DAY_TYPE_LEVELS),
      DividerMinute = 1440
    ),
    aes(xintercept = DividerMinute),
    colour = "grey70", linewidth = 0.3, show.legend = FALSE
  ) +
  scale_fill_manual(
    values = c(
      "Stress" = COLOR_STRESS,
      "No Stress" = COLOR_NOSTRESS,
      "Missing / unlabeled" = COLOR_MISSING
    ),
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = c(0, 360, 720, 1080, 1440),
    labels = c("00:00", "06:00", "12:00", "18:00", "24:00"),
    limits = c(0, 1440),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "Participant",
    fill = NULL,
    title = NULL,
    subtitle = NULL,
    caption = NULL
  ) +
  coord_cartesian(xlim = c(0, 1440)) +
  theme_classic(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    panel.spacing.x = grid::unit(22, "pt"),
    plot.margin = margin(t = 5.5, r = 12, b = 5.5, l = 5.5, unit = "pt"),
    strip.background = element_blank(),
    strip.text.x = element_text(size = 9, face = "bold"),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_line(linewidth = 0.25),
    axis.ticks.length = grid::unit(2, "pt"),
    axis.text.y = element_text(size = 6.5),
    axis.text.x = element_text(size = 6),
    legend.position = "bottom",
    legend.box.margin = margin(t = -3, unit = "pt")
  )

save_both(p1, "Fig1_cohort_stress_state_heatmap_publication", width = 7.16, height = 5.3)

# ---- Exploratory: exact episode-duration distribution ----------------------------
p2_data <- episode_duration_exact[Duration_Min <= 120]
p2_tail_n <- stress_episodes[Duration_Min > 120, .N]

p2 <- ggplot(p2_data, aes(x = Duration_Min, y = N)) +
  geom_col(width = 4.2) +
  scale_x_continuous(breaks = seq(5, 120, by = 10)) +
  labs(
    title = "Distribution of uninterrupted Stress-episode durations",
    subtitle = if (p2_tail_n > 0) {
      paste0(p2_tail_n, " episodes longer than 120 min are omitted from the display only")
    } else NULL,
    x = "Episode duration (min)",
    y = "Number of episodes"
  ) +
  theme_minimal(base_size = 11)

save_both(p2, "Exploratory_stress_episode_duration_distribution", width = 8.0, height = 5.2)

# ---- Exploratory: episode persistence and burden ---------------------------------
episode_survival_long <- melt(
  copy(episode_survival_curve),
  id.vars = "Duration_Min",
  measure.vars = c(
    "Percent_Episodes_At_Least",
    "Percent_Stress_Time_In_Episodes_At_Least"
  ),
  variable.name = "Measure",
  value.name = "Percent"
)
episode_survival_long[, Measure := factor(
  Measure,
  levels = c("Percent_Episodes_At_Least", "Percent_Stress_Time_In_Episodes_At_Least"),
  labels = c("Episodes ≥ duration", "Stress time in episodes ≥ duration")
)]

p3 <- ggplot(episode_survival_long, aes(x = Duration_Min, y = Percent, linetype = Measure)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.4) +
  scale_y_continuous(labels = label_percent(scale = 1), limits = c(0, 100)) +
  coord_cartesian(xlim = c(5, min(120, max(episode_survival_long$Duration_Min)))) +
  labs(
    x = "Minimum episode duration [min]",
    y = "Percentage [%]",
    linetype = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9),
    legend.key.width = grid::unit(1.3, "cm")
  )

save_both(p3, "Exploratory_episode_persistence_and_stress_burden", width = 7.16, height = 4.4)

# ---- Exploratory: prevalence vs longest episode by participant -------------------
p4 <- ggplot(participant_summary,
             aes(x = Stress_Prevalence, y = Longest_Episode_Min)) +
  geom_point(size = 2.2, alpha = 0.8) +
  scale_x_continuous(labels = label_percent(accuracy = 1)) +
  labs(
    title = "Participant stress prevalence and longest sustained episode",
    x = "Stress prevalence among labeled epochs",
    y = "Longest uninterrupted Stress episode (min)"
  ) +
  theme_minimal(base_size = 11)

save_both(p4, "Exploratory_participant_prevalence_vs_longest_episode", width = 7.0, height = 5.5)

# ---- Exploratory: epoch-level Stress prevalence by day type -----------------------
summary_by_day_type[, Day := factor(Day, levels = DAY_TYPE_LEVELS)]

p5 <- ggplot(summary_by_day_type, aes(x = Day, y = Stress_Prevalence)) +
  geom_col() +
  scale_y_continuous(labels = label_percent(accuracy = 1), limits = c(0, 1)) +
  labs(
    title = "SNS-defined Stress prevalence by day type",
    subtitle = "WD1/WD2 = ordinary working days; CD = critical working day; ND = non-working/leisure day",
    x = "Day type",
    y = "Stress prevalence among labeled epochs"
  ) +
  theme_minimal(base_size = 11)

save_both(p5, "Exploratory_stress_prevalence_by_day_type", width = 7.0, height = 5.2)

# ---- Exploratory: epoch-level Stress prevalence by Activity_ML4 -------------------
summary_by_activity_plot <- copy(summary_by_activity)
setorder(summary_by_activity_plot, Stress_Prevalence)
summary_by_activity_plot[, Activity_ML4 := factor(Activity_ML4, levels = Activity_ML4)]

p6 <- ggplot(summary_by_activity_plot, aes(x = Activity_ML4, y = Stress_Prevalence)) +
  geom_col() +
  scale_y_continuous(labels = label_percent(accuracy = 1), limits = c(0, 1)) +
  labs(
    title = "SNS-defined Stress prevalence by behavioral context",
    x = "Activity_ML4",
    y = "Stress prevalence among labeled epochs"
  ) +
  theme_minimal(base_size = 11)

save_both(p6, "Exploratory_stress_prevalence_by_activity_ML4", width = 7.0, height = 5.2)

# ---- Exploratory: epoch-level Stress prevalence by Period -------------------------
summary_by_period_plot <- copy(summary_by_period)
summary_by_period_plot[, Period := factor(Period, levels = PERIOD_LEVELS)]

p7 <- ggplot(summary_by_period_plot[!is.na(Period)], aes(x = Period, y = Stress_Prevalence)) +
  geom_col() +
  scale_y_continuous(labels = label_percent(accuracy = 1), limits = c(0, 1)) +
  labs(
    title = "SNS-defined Stress prevalence by time-of-day period",
    x = "Period",
    y = "Stress prevalence among labeled epochs"
  ) +
  theme_minimal(base_size = 11)

save_both(p7, "Exploratory_stress_prevalence_by_period", width = 7.0, height = 5.2)

# ------------------------------------------------------------------------------
# 12. Console summary
# ------------------------------------------------------------------------------
capture.output(sessionInfo(), file = file.path(RESULTS_DIR, "sessionInfo.txt"))
RUN_END <- Sys.time()

message("\n================ EXPLORATORY ANALYSIS COMPLETE ================")
message("Results: ", RESULTS_DIR)
message("Tables:  ", TABLES_DIR)
message("Figures: ", FIGURES_DIR)
message(sprintf(
  "Runtime: %.1f sec",
  as.numeric(difftime(RUN_END, RUN_START, units = "secs"))
))

message("\nDataset summary:")
print(data.table(
  Participants = uniqueN(dt$Participant),
  Rows = nrow(dt),
  Labeled_Epochs = dt[Is_Labeled == TRUE, .N],
  Stress_Epochs = dt[SNS_Stress == "S", .N],
  NoStress_Epochs = dt[SNS_Stress == "NS", .N],
  Unlabeled_Epochs = dt[Is_Labeled == FALSE, .N],
  Stress_Episodes = nrow(stress_episodes)
))

message("\nEpisode duration summary (minutes):")
print(stress_episodes[, .(
  N_Episodes = .N,
  Median = median(Duration_Min),
  Mean = mean(Duration_Min),
  Q25 = quantile(Duration_Min, 0.25),
  Q75 = quantile(Duration_Min, 0.75),
  Maximum = max(Duration_Min)
)])

message("\nCandidate sustained-duration thresholds:")
print(episode_burden_thresholds)

message("\nStress prevalence by day type:")
print(summary_by_day_type)

message("\nEpisode summary by day type:")
print(episode_summary_by_day_type)

message("\nStress prevalence by Activity_ML4:")
print(summary_by_activity)

message("\nStress prevalence by Period:")
print(summary_by_period)

message("\nParticipant day-type sequences:")
print(day_pattern)

message("\nDone. No predictive models were fit in this script.")
