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

# Verify the reported values after a complete STREL II analysis.
# Run with RStudio's Source button, source() or Rscript. The repository root
# is detected automatically; the original working directory is restored.
find_strel_repository <- function() {
  is_repo <- function(path) {
    file.exists(file.path(path, "Data", "STREL-II.csv")) &&
      dir.exists(file.path(path, "Scripts")) &&
      file.exists(file.path(path, "Validation", "expected-performance.csv"))
  }
  find_parent <- function(path) {
    if (!is.character(path) || length(path) != 1L || is.na(path) ||
        !nzchar(path) || !file.exists(path)) return(NULL)
    path <- normalizePath(path, winslash = "/", mustWork = TRUE)
    if (!dir.exists(path)) path <- dirname(path)
    repeat {
      if (is_repo(path)) return(path)
      parent <- dirname(path)
      if (identical(parent, path)) return(NULL)
      path <- parent
    }
  }

  # Prefer the actual script location when called via source().
  for (frame in rev(sys.frames())) {
    path <- get0("ofile", envir = frame, inherits = FALSE)
    root <- find_parent(path)
    if (!is.null(root)) return(root)
  }

  # Rscript supplies the script filename through its command-line arguments.
  args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  for (arg in args) {
    root <- find_parent(sub("^--file=", "", arg))
    if (!is.null(root)) return(root)
  }

  # Also support running directly from an open RStudio editor.
  # rstudioapi is optional, not a required dependency.
  if (requireNamespace("rstudioapi", quietly = TRUE)) {
    path <- tryCatch({
      if (rstudioapi::isAvailable()) rstudioapi::getSourceEditorContext()$path
      else NULL
    }, error = function(e) NULL)
    root <- find_parent(path)
    if (!is.null(root)) return(root)
  }

  # Check the current directory and its ancestors, then common clone locations.
  candidates <- c(getwd(),
                  file.path(getwd(), "physiological-stress-predictability"),
                  "~/Work/GitHub/physiological-stress-predictability",
                  "~/Documents/GitHub/physiological-stress-predictability",
                  "~/GitHub/physiological-stress-predictability")
  for (path in candidates) {
    root <- find_parent(path.expand(path))
    if (!is.null(root)) return(root)
  }
  stop(paste0("Cannot locate the STREL II repository. Open the copy of ",
              "Validation/Verify-Results.R inside your local repository ",
              "and click Source, or set the working directory to the repository."),
       call. = FALSE)
}

verify_strel_results <- function() {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table first.")
  library(data.table)
  root <- find_strel_repository()
  original_wd <- getwd()
  on.exit(setwd(original_wd), add = TRUE)
  setwd(root)
  message("Repository: ", root)

  res <- file.path("Results", "Temporal-Predictability")
  tab <- file.path(res, "Tables")
  rob <- file.path(res, "Robustness")
  desc <- file.path("Results", "Descriptive-Analysis")
  report <- list()
  add <- function(group, item, expected, actual, tolerance = 0) {
    ok <- length(actual) == 1L && !is.na(actual) && is.finite(actual) &&
      abs(as.numeric(actual) - expected) <= tolerance + 1e-10
    report[[length(report) + 1L]] <<- data.table(
      Group = group, Check = item, Expected = expected,
      Actual = if (length(actual) == 1L) as.numeric(actual) else NA_real_,
      Tolerance = tolerance, Pass = ok)
  }
  compare <- function(group, expected_file, actual_file, keys, tolerances) {
    e <- fread(file.path("Validation", expected_file))
    if (!file.exists(actual_file)) {
      add(group, paste("Missing output", actual_file), 1, 0)
      return(invisible(NULL))
    }
    a <- fread(actual_file)
    metrics <- names(tolerances)
    stopifnot(all(c(keys, metrics) %in% names(e)), all(c(keys, metrics) %in% names(a)))
    if (anyDuplicated(a[, ..keys]) || anyDuplicated(e[, ..keys])) {
      add(group, "Unique comparison keys", 1, 0)
      return(invisible(NULL))
    }
    z <- merge(e[, c(keys, metrics), with = FALSE],
               a[, c(keys, metrics), with = FALSE], by = keys,
               all.x = TRUE, sort = FALSE, suffixes = c(".expected", ".actual"))
    for (i in seq_len(nrow(z))) {
      label <- paste(vapply(keys, function(k) as.character(z[[k]][i]), character(1)), collapse = " | ")
      for (m in metrics) {
        add(group, paste(label, m, sep = " | "), z[[paste0(m, ".expected")]][i],
            z[[paste0(m, ".actual")]][i], tolerances[[m]])
      }
    }
    invisible(NULL)
  }

  # Input dataset: verify the frozen schema and reported analytic sample.
  d <- fread("Data/STREL-II.csv", na.strings = c("", "NA", "N/A"),
             colClasses = c(Time = "character"))
  valid <- d[SNS_Stress %in% c("S", "NS") &
             (PA_Activity %in% "Sedentary" | Activity_ML4 %in% "Driving")]
  add("Dataset", "Rows", 34310, nrow(d))
  add("Dataset", "Columns", 23, ncol(d))
  add("Dataset", "Participants", 47, uniqueN(d$Participant))
  add("Dataset", "Valid epochs", 22202, nrow(valid))
  add("Dataset", "Stress epochs", 10069, sum(valid$SNS_Stress == "S"))
  add("Dataset", "No Stress epochs", 12133, sum(valid$SNS_Stress == "NS"))
  add("Dataset", "Duplicate participant/timestamp keys", 0, nrow(d) - uniqueN(d, by = c("Participant", "Time")))
  add("Dataset", "Disagreement with SNS index threshold", 0,
      sum(is.na(valid$SNSindex) | ((valid$SNSindex > 1) != (valid$SNS_Stress == "S"))))

  # Primary tables and supplementary metrics.
  compare("Tables 1, 2B, S1, S2", "expected-performance.csv",
          file.path(tab, "performance_macro_bootstrap_95CI.csv"),
          c("Analysis", "Horizon_Min", "Model", "Metric"),
          c(Mean = .0005, Lower95 = .0005, Upper95 = .0005))
  compare("Table 3", "expected-contrasts.csv",
          file.path(tab, "episode_persistence_incremental_AUROC_95CI.csv"),
          c("Horizon_Min", "Contrast"),
          c(Mean_Delta_AUROC = .0005, Lower95 = .00005, Upper95 = .00005))
  compare("Table 2A and censoring", "expected-persistence-counts.csv",
          file.path(tab, "persistence_target_censoring_by_horizon.csv"),
          "Horizon_Min", c(N_Confirmed_Onsets = 0, N_Evaluable = 0, N_Censored = 0,
                          N_Persisted = 0, N_Did_Not_Persist = 0, Prevalence = 1e-10))
  compare("Trajectory coverage", "expected-completeness.csv",
          file.path(tab, "trajectory_preonset_coverage_thresholds.csv"),
          "Min_Complete_Phys_Epochs", c(N_Episodes = 0, N_Participants = 0))
  compare("Trajectory sensitivity AUC", "expected-completeness-auroc.csv",
          file.path(tab, "episode_persistence_trajectory_sensitivity_macro.csv"),
          c("Min_Complete_Phys_Epochs", "Horizon_Min", "Model"), c(AUROC = .0005))
  compare("Table S3", "expected-robustness.csv",
          file.path(rob, "persistence_contrast_split_sensitivity.csv"),
          c("Horizon_Min", "Contrast"),
          c(N_Assignments = 0, Mean_Delta = .0005, Min_Delta = .0005,
            Max_Delta = .0005, N_Positive = 0))

  # Verify metric-specific participant counts and run completeness.
  macro_path <- file.path(tab, "episode_persistence_performance_macro.csv")
  if (file.exists(macro_path)) {
    a <- fread(macro_path)[Model == "PhysiologyCurrent"]
    e <- fread("Validation/expected-persistence-counts.csv")
    for (i in seq_len(nrow(e))) {
      h <- e$Horizon_Min[i]
      add("Participant counts", paste(h, "evaluable"), e$N_Participants_Evaluable[i],
          a[Horizon_Min == h, N_Participants])
      add("Participant counts", paste(h, "AUC"), e$N_Participants_With_AUROC[i],
          a[Horizon_Min == h, N_Participants_With_AUROC])
    }
  } else add("Participant counts", "Macro table exists", 1, 0)

  assignment_path <- file.path(rob, "participant_fold_assignments.csv")
  if (file.exists(assignment_path)) {
    a <- fread(assignment_path)
    add("Fold robustness", "Number of assignments", 6, uniqueN(a$Repeat))
    add("Fold robustness", "Assignment identifiers 0 through 5", 1,
        as.integer(setequal(a$Repeat, 0:5)))
    signatures <- character()
    for (r in 0:5) {
      a_r <- a[Repeat == r]
      add("Fold robustness", paste("Assignment", r, "unique participants"), 47, uniqueN(a_r$Participant))
      add("Fold robustness", paste("Assignment", r, "rows"), 47, nrow(a_r))
      add("Fold robustness", paste("Assignment", r, "folds"), 5, uniqueN(a_r$fold))
      add("Fold robustness", paste("Assignment", r, "matches cohort"), 1,
          as.integer(setequal(a_r$Participant, valid$Participant)))
      groups <- a_r[, .(Members = paste(sort(as.character(Participant)), collapse = "|")), by = fold]
      signatures <- c(signatures, paste(sort(groups$Members), collapse = ";"))
    }
    add("Fold robustness", "Distinct participant partitions", 6, length(unique(signatures)))
  } else add("Fold robustness", "Assignment file exists", 1, 0)

  # The full predictive analysis records completion after all robustness runs.
  metadata_path <- file.path(res, "run_metadata.csv")
  completed <- FALSE
  if (file.exists(metadata_path)) {
    meta <- fread(metadata_path)
    completed <- nrow(meta) == 1L && "Run_Completed" %in% names(meta) &&
      !is.na(meta$Run_Completed[1L]) && nzchar(as.character(meta$Run_Completed[1L]))
  }
  add("Run completeness", "Predictive analysis completed", 1, as.integer(completed))

  # Check the number of eligible participants for each persistence metric (Table S2).
  ci_path <- file.path(tab, "performance_macro_bootstrap_95CI.csv")
  if (file.exists(ci_path)) {
    ci <- fread(ci_path)[Analysis == "EpisodePersistence"]
    eligible <- data.table(Horizon_Min = seq(5L, 30L, 5L),
      AUROC = c(44L,44L,41L,40L,40L,38L),
      Balanced_Accuracy = c(44L,44L,41L,40L,40L,38L),
      AUPRC = c(45L,45L,42L,41L,41L,39L),
      Sensitivity = c(45L,45L,42L,41L,41L,39L),
      Specificity = rep(45L,6L), Brier = rep(46L,6L))
    for (i in seq_len(nrow(eligible))) {
      h <- eligible$Horizon_Min[i]
      for (m in setdiff(names(eligible), "Horizon_Min")) {
        z <- ci[Horizon_Min == h & Metric == m]
        add("Metric eligibility", paste(h, m), eligible[[m]][i],
            if (nrow(z) == 6L && uniqueN(z$N_Participants) == 1L) z$N_Participants[1L] else NA_real_)
      }
    }
  } else add("Metric eligibility", "Bootstrap table exists", 1, 0)

  files <- c(file.path(desc, "Figures", "Fig1_cohort_stress_state_heatmap_publication.pdf"),
             file.path(res, "Figures", "Fig2_current_physiology_task_comparison.pdf"),
             file.path(desc, "sessionInfo.txt"), file.path(res, "sessionInfo.txt"))
  for (f in files) add("Output files", f, 1, as.integer(file.exists(f) && file.info(f)$size > 0))

  out <- rbindlist(report)
  dir.create("Results", showWarnings = FALSE)
  fwrite(out, "Results/validation-report.csv")
  message(sum(out$Pass), " of ", nrow(out), " checks passed.")
  if (any(!out$Pass)) {
    print(out[Pass == FALSE])
    stop("Verification failed; inspect Results/validation-report.csv for details.")
  }
  message("All checked manuscript values match at the reported precision.")
}

verify_strel_results()
