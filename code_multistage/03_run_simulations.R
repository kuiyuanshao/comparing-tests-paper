source("00_functions.R")

run_chunk <- function(popu, samp_index, sample_dir, chunk_file, nstratum, n_psu, n_ssu, n_obs,
                      seed_offset, rep_ids, n_rep = 1000L) {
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
      set.seed(seed_offset + i)
      samp <- generateSamp(popu, nstratum, n_psu, n_ssu, n_obs, samp_index = samp_index)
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
  popu_dir <- file.path(currdir, "data", "True")
  sample_root <- file.path(currdir, "data", "Sample")
  sim_root <- file.path(currdir, "simulations")
  tag <- str_pad(task_id, max(2L, nchar(n_tasks)), pad = "0")

  load(file.path(popu_dir, "popu1.RData"))
  popu1 <- filter_population(popu1)
  idx1 <- build_sampling_index(popu1)
  run_chunk(popu1, idx1, file.path(sample_root, "popu1_df25"),
            file.path(sim_root, "popu1_df25", paste0("chunk_", tag, ".RData")),
            10L, 35L, 100L, 200L, 100000L, rep_ids, n_rep)
  run_chunk(popu1, idx1, file.path(sample_root, "popu1_df35"),
            file.path(sim_root, "popu1_df35", paste0("chunk_", tag, ".RData")),
            10L, 45L, 200L, 100L, 200000L, rep_ids, n_rep)
  rm(popu1, idx1)
  invisible(gc())

  load(file.path(popu_dir, "popu2.RData"))
  popu2 <- filter_population(popu2)
  idx2 <- build_sampling_index(popu2)
  run_chunk(popu2, idx2, file.path(sample_root, "popu2_df25"),
            file.path(sim_root, "popu2_df25", paste0("chunk_", tag, ".RData")),
            10L, 35L, 100L, 200L, 300000L, rep_ids, n_rep)
  run_chunk(popu2, idx2, file.path(sample_root, "popu2_df35"),
            file.path(sim_root, "popu2_df35", paste0("chunk_", tag, ".RData")),
            10L, 45L, 200L, 100L, 400000L, rep_ids, n_rep)
}
