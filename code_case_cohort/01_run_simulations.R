source("00_functions.R")

run_cc_chunk <- function(sample_dir, chunk_file, rep_ids, n_rep = 1000L, n = 5000L) {
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(chunk_file), recursive = TRUE, showWarnings = FALSE)

  res_list <- vector("list", length(rep_ids))
  diag_list <- vector("list", length(rep_ids))
  failed_reps <- integer(0L)

  for (idx in seq_along(rep_ids)) {
    i <- rep_ids[idx]
    fpath <- file.path(sample_dir, paste0(str_pad(i, nchar(n_rep), pad = "0"), ".RData"))
    if (file.exists(fpath)) {
      load(fpath)
    } else {
      set.seed(i * 10L)
      samp <- generate_cc_sample(n, prob, mean_matrix, vcov_list)
      save(samp, file = fpath, compress = FALSE)
    }

    out <- tryCatch(
      pValues(samp, rep_id = i),
      error = function(e) NULL
    )
    if (is.null(out)) {
      failed_reps <- c(failed_reps, i)
    } else {
      res_list[[idx]] <- out$pvalues
      diag_list[[idx]] <- out$diagnostics
    }
  }

  chunk_mat <- bind_rows(res_list)
  chunk_diag <- bind_rows(diag_list)
  chunk_failed_reps <- failed_reps
  chunk_failed <- length(failed_reps)
  chunk_rep_ids <- rep_ids
  session_info <- sessionInfo()
  save(chunk_mat, chunk_diag, chunk_failed, chunk_failed_reps, chunk_rep_ids, session_info, file = chunk_file, compress = FALSE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  task_env <- Sys.getenv("SLURM_ARRAY_TASK_ID")
  run_all <- (length(args) == 0L && !nzchar(task_env))
  task_id <- if (length(args) >= 1L) as.integer(args[1L]) else if (nzchar(task_env)) as.integer(task_env) else 1L
  n_tasks <- if (length(args) >= 2L) as.integer(args[2L]) else if (run_all) 1L else 100L
  n_rep <- 1000L
  rep_ids <- get_chunk_reps(task_id, n_tasks, n_rep = n_rep)

  currdir <- getwd()
  tag <- str_pad(task_id, max(2L, nchar(n_tasks)), pad = "0")
  run_cc_chunk(
    file.path(currdir, "data", "Sample", "case_cohort"),
    file.path(currdir, "simulations", "case_cohort", paste0("chunk_", tag, ".RData")),
    rep_ids,
    n_rep = n_rep
  )
}
