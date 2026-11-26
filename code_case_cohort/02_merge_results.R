source("00_functions.R")

merge_cc_chunks <- function(chunk_dir, out_file, expected_tasks = 100L, n_rep = 1000L) {
  files <- sort(list.files(chunk_dir, pattern = "^chunk_.*\\.RData$", full.names = TRUE))
  if (length(files) != expected_tasks) {
    stop(sprintf("case-cohort: expected %d chunk files, found %d", expected_tasks, length(files)))
  }

  mat_list <- vector("list", length(files))
  diag_list <- vector("list", length(files))
  ok_reps <- integer(0L)
  failed_reps <- integer(0L)
  session_info <- NULL

  for (k in seq_along(files)) {
    env <- new.env(parent = emptyenv())
    load(files[k], envir = env)
    mat_list[[k]] <- env$chunk_mat
    diag_list[[k]] <- env$chunk_diag
    if (nrow(env$chunk_diag) > 0L) {
      ok_reps <- c(ok_reps, as.integer(env$chunk_diag$Replicate))
    }
    if (exists("chunk_failed_reps", envir = env)) {
      failed_reps <- c(failed_reps, as.integer(env$chunk_failed_reps))
    }
    session_info <- env$session_info
  }

  all_reps <- c(ok_reps, failed_reps)
  if (anyDuplicated(all_reps) != 0L) {
    stop("case-cohort: duplicate replicate IDs found across chunks")
  }
  expected_reps <- seq_len(n_rep)
  missing_reps <- setdiff(expected_reps, all_reps)
  extra_reps <- setdiff(all_reps, expected_reps)
  if (length(missing_reps) > 0L || length(extra_reps) > 0L) {
    stop(sprintf(
      "case-cohort: replicate coverage mismatch (missing: %d, extra: %d)",
      length(missing_reps), length(extra_reps)
    ))
  }

  cc_mat <- bind_rows(mat_list) %>% arrange(Replicate)
  cc_diagnostics <- bind_rows(diag_list) %>% arrange(Replicate)
  cc_n_failed <- length(failed_reps)
  cc_failed_reps <- failed_reps
  cc_mat_unif <- exp_p(cc_mat)
  cc_mat_log <- cc_mat
  cc_mat_log$expected <- -log10(cc_mat_unif[["p-value"]])
  cc_mat_log$observed <- pmin(-log10(as.numeric(cc_mat[["p-value"]])), 2.5)
  cc_mat_log[["p-value"]] <- NULL
  cc_mat_log$Test <- factor(
    cc_mat_log$Test,
    levels = c("Wald", "Quasi-score", "Likelihood ratio", "Working Wald", "Working score")
  )
  save(
    cc_mat_unif, cc_mat, cc_mat_log, cc_diagnostics, cc_n_failed, cc_failed_reps, session_info,
    file = out_file
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  expected_tasks <- if (length(args) >= 1L) as.integer(args[1L]) else 100L
  n_rep <- if (length(args) >= 2L) as.integer(args[2L]) else 1000L

  currdir <- getwd()
  sim_root <- file.path(currdir, "simulations")
  res_dir <- file.path(sim_root, "results")
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  merge_cc_chunks(file.path(sim_root, "case_cohort"), file.path(res_dir, "cc_pvalues.RData"), expected_tasks, n_rep)
}
