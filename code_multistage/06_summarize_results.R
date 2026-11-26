pacman::p_load(dplyr, tidyr)

summarize_rates <- function(mat, scenario_label) {
  mat[["p-value"]] <- as.numeric(mat[["p-value"]])
  mat %>%
    group_by(`Outcome Distribution`, q, `Reference Distribution`, Test) %>%
    summarise(
      Scenario = scenario_label,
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

paired_mcse <- function(mat, scenario_label, alpha = 0.05) {
  mat[["p-value"]] <- as.numeric(mat[["p-value"]])
  pairs <- list(
    c("Wald", "F", "Likelihood ratio", "C"),
    c("Adjusted Wald", "F", "Likelihood ratio", "C"),
    c("Quasi-score", "F", "Working score", "C"),
    c("Likelihood ratio", "F", "Likelihood ratio", "C"),
    c("Working score", "F", "Working score", "C")
  )

  out <- list()
  idx <- 1L
  for (out_name in unique(mat$`Outcome Distribution`)) {
    for (q_name in unique(mat$q)) {
      sub <- mat %>%
        filter(`Outcome Distribution` == out_name, q == q_name)
      for (pr in pairs) {
        a <- sub %>% filter(Test == pr[1L], `Reference Distribution` == pr[2L])
        b <- sub %>% filter(Test == pr[3L], `Reference Distribution` == pr[4L])
        if (nrow(a) == 0L || nrow(b) == 0L) next
        joined <- inner_join(
          a %>% select(Replicate, p_a = `p-value`),
          b %>% select(Replicate, p_b = `p-value`),
          by = "Replicate"
        ) %>%
          filter(!is.na(p_a), !is.na(p_b))
        diff_vec <- as.numeric(joined$p_a < alpha) - as.numeric(joined$p_b < alpha)
        out[[idx]] <- data.frame(
          Scenario = scenario_label,
          Outcome = out_name,
          q = q_name,
          Alpha = alpha,
          Method_A = paste(pr[1L], pr[2L]),
          Method_B = paste(pr[3L], pr[4L]),
          N_paired = length(diff_vec),
          Diff_rate = mean(diff_vec),
          Paired_MCSE = sd(diff_vec) / sqrt(length(diff_vec)),
          stringsAsFactors = FALSE
        )
        idx <- idx + 1L
      }
    }
  }
  bind_rows(out)
}

if (sys.nframe() == 0L) {
  currdir <- getwd()
  res_dir <- file.path(currdir, "simulations", "results")
  table_dir <- file.path(res_dir, "tables")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

  specs <- list(
    list(file = "popu1_df25_pvalues.RData", obj = "df25_mat", label = "popu1_df25"),
    list(file = "popu1_df35_pvalues.RData", obj = "df35_mat", label = "popu1_df35"),
    list(file = "popu2_df25_pvalues.RData", obj = "df25_mat", label = "popu2_df25"),
    list(file = "popu2_df35_pvalues.RData", obj = "df35_mat", label = "popu2_df35")
  )

  rate_list <- list()
  pair_list <- list()
  for (sp in specs) {
    fpath <- file.path(res_dir, sp$file)
    if (!file.exists(fpath)) next
    env <- new.env(parent = emptyenv())
    load(fpath, envir = env)
    mat <- get(sp$obj, envir = env)
    rate_list[[sp$label]] <- summarize_rates(mat, sp$label)
    pair_list[[paste0(sp$label, "_05")]] <- paired_mcse(mat, sp$label, alpha = 0.05)
    pair_list[[paste0(sp$label, "_01")]] <- paired_mcse(mat, sp$label, alpha = 0.01)
  }

  rates_df <- bind_rows(rate_list)
  rates_05 <- rates_df %>%
    select(Scenario, `Outcome Distribution`, q, `Reference Distribution`, Test, N, Rej_05, Rate_05, MCSE_05)
  rates_01 <- rates_df %>%
    select(Scenario, `Outcome Distribution`, q, `Reference Distribution`, Test, N, Rej_01, Rate_01, MCSE_01)

  pairs_df <- bind_rows(pair_list)
  pairs_05 <- pairs_df %>% filter(Alpha == 0.05)
  pairs_01 <- pairs_df %>% filter(Alpha == 0.01)

  write.csv(rates_05, file.path(table_dir, "multistage_rejection_rates_05.csv"), row.names = FALSE)
  write.csv(rates_01, file.path(table_dir, "multistage_rejection_rates_01.csv"), row.names = FALSE)
  write.csv(pairs_05, file.path(table_dir, "multistage_paired_mcse_05.csv"), row.names = FALSE)
  write.csv(pairs_01, file.path(table_dir, "multistage_paired_mcse_01.csv"), row.names = FALSE)
  print(rates_05)
  print(rates_01)
}
