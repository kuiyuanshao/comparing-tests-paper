pacman::p_load(dplyr)

summarize_cc_rates <- function(cc_mat) {
  cc_mat[["p-value"]] <- as.numeric(cc_mat[["p-value"]])
  cc_mat %>%
    group_by(Test) %>%
    summarise(
      N = sum(!is.na(`p-value`)),
      Rej_05 = sum(`p-value` < 0.05, na.rm = TRUE),
      Rate_05 = mean(`p-value` < 0.05, na.rm = TRUE),
      MCSE_05 = sqrt(Rate_05 * (1 - Rate_05) / N),
      Rej_01 = sum(`p-value` < 0.01, na.rm = TRUE),
      Rate_01 = mean(`p-value` < 0.01, na.rm = TRUE),
      MCSE_01 = sqrt(Rate_01 * (1 - Rate_01) / N),
      .groups = "drop"
    )
}

paired_cc_mcse <- function(cc_mat, alpha = 0.05) {
  cc_mat[["p-value"]] <- as.numeric(cc_mat[["p-value"]])
  pairs <- list(
    c("Wald", "Likelihood ratio"),
    c("Wald", "Working score"),
    c("Quasi-score", "Working score")
  )
  out <- vector("list", length(pairs))
  for (k in seq_along(pairs)) {
    a <- cc_mat %>% filter(Test == pairs[[k]][1L])
    b <- cc_mat %>% filter(Test == pairs[[k]][2L])
    joined <- inner_join(
      a %>% select(Replicate, p_a = `p-value`),
      b %>% select(Replicate, p_b = `p-value`),
      by = "Replicate"
    ) %>%
      filter(!is.na(p_a), !is.na(p_b))
    diff_vec <- as.numeric(joined$p_a < alpha) - as.numeric(joined$p_b < alpha)
    out[[k]] <- data.frame(
      Alpha = alpha,
      Method_A = pairs[[k]][1L],
      Method_B = pairs[[k]][2L],
      N_paired = length(diff_vec),
      Diff_rate = mean(diff_vec),
      Paired_MCSE = sd(diff_vec) / sqrt(length(diff_vec)),
      stringsAsFactors = FALSE
    )
  }
  bind_rows(out)
}

if (sys.nframe() == 0L) {
  currdir <- getwd()
  res_dir <- file.path(currdir, "simulations", "results")
  table_dir <- file.path(res_dir, "tables")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  load(file.path(res_dir, "cc_pvalues.RData"))

  rates_df <- summarize_cc_rates(cc_mat)
  rates_05 <- rates_df %>% select(Test, N, Rej_05, Rate_05, MCSE_05)
  rates_01 <- rates_df %>% select(Test, N, Rej_01, Rate_01, MCSE_01)
  pairs_05 <- paired_cc_mcse(cc_mat, alpha = 0.05)
  pairs_01 <- paired_cc_mcse(cc_mat, alpha = 0.01)

  write.csv(rates_05, file.path(table_dir, "cc_rejection_rates_05.csv"), row.names = FALSE)
  write.csv(rates_01, file.path(table_dir, "cc_rejection_rates_01.csv"), row.names = FALSE)
  write.csv(pairs_05, file.path(table_dir, "cc_paired_mcse_05.csv"), row.names = FALSE)
  write.csv(pairs_01, file.path(table_dir, "cc_paired_mcse_01.csv"), row.names = FALSE)
  print(rates_05)
  print(rates_01)
}
