source("00_functions.R")

merge_scenario <- function(chunk_dir, scenario_label, out_file, df_tag, expected_tasks = 100L, n_rep = 1000L) {
  files <- sort(list.files(chunk_dir, pattern = "^chunk_.*\\.RData$", full.names = TRUE))
  if (length(files) != expected_tasks) {
    stop(sprintf("%s: expected %d chunk files, found %d", scenario_label, expected_tasks, length(files)))
  }

  mat_list <- vector("list", length(files))
  diag_list <- vector("list", length(files))
  ok_reps <- integer(0L)
  failed_reps <- integer(0L)
  last_session <- NULL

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
    last_session <- env$session_info
  }

  all_reps <- c(ok_reps, failed_reps)
  if (anyDuplicated(all_reps) != 0L) {
    stop(sprintf("%s: duplicate replicate IDs found across chunks", scenario_label))
  }
  expected_reps <- seq_len(n_rep)
  missing_reps <- setdiff(expected_reps, all_reps)
  extra_reps <- setdiff(all_reps, expected_reps)
  if (length(missing_reps) > 0L || length(extra_reps) > 0L) {
    stop(sprintf(
      "%s: replicate coverage mismatch (missing: %d, extra: %d)",
      scenario_label, length(missing_reps), length(extra_reps)
    ))
  }

  mat <- bind_rows(mat_list) %>% arrange(Replicate)
  diag_df <- bind_rows(diag_list) %>% arrange(Replicate)
  mat_unif <- exp_p(mat)

  plot_tests <- c("Wald", "Adjusted Wald", "Quasi-score", "Likelihood ratio", "Working Wald", "Working score")
  keep_plot <- mat$Test %in% plot_tests
  mat_log <- mat[keep_plot, , drop = FALSE]
  mat_log$expected <- -log10(mat_unif[["p-value"]][keep_plot])
  mat_log$observed <- pmin(-log10(as.numeric(mat[["p-value"]][keep_plot])), 2.5)
  mat_log[["p-value"]] <- NULL
  mat_log$Test <- factor(mat_log$Test, levels = plot_tests)

  out_env <- new.env(parent = emptyenv())
  assign(paste0(df_tag, "_mat_unif"), mat_unif, envir = out_env)
  assign(paste0(df_tag, "_mat"), mat, envir = out_env)
  assign(paste0(df_tag, "_mat_log"), mat_log, envir = out_env)
  assign(paste0(df_tag, "_diagnostics"), diag_df, envir = out_env)
  assign(paste0(df_tag, "_n_failed"), length(failed_reps), envir = out_env)
  assign(paste0(df_tag, "_failed_reps"), failed_reps, envir = out_env)
  assign("session_info", last_session, envir = out_env)
  save(list = ls(envir = out_env), file = out_file, envir = out_env)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  expected_tasks <- if (length(args) >= 1L) as.integer(args[1L]) else 100L
  n_rep <- if (length(args) >= 2L) as.integer(args[2L]) else 1000L

  currdir <- getwd()
  sim_root <- file.path(currdir, "simulations")
  res_dir <- file.path(sim_root, "results")
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

  merge_scenario(file.path(sim_root, "popu1_df25"), "popu1_df25", file.path(res_dir, "popu1_df25_pvalues.RData"), "df25", expected_tasks, n_rep)
  merge_scenario(file.path(sim_root, "popu1_df35"), "popu1_df35", file.path(res_dir, "popu1_df35_pvalues.RData"), "df35", expected_tasks, n_rep)
  merge_scenario(file.path(sim_root, "popu2_df25"), "popu2_df25", file.path(res_dir, "popu2_df25_pvalues.RData"), "df25", expected_tasks, n_rep)
  merge_scenario(file.path(sim_root, "popu2_df35"), "popu2_df35", file.path(res_dir, "popu2_df35_pvalues.RData"), "df35", expected_tasks, n_rep)
}
