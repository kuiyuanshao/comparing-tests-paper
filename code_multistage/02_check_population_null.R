source("00_functions.R")

check_population_null <- function(popu, popu_label) {
  popu <- filter_population(popu)

  m_pois <- glm(
    poissY ~ category + sex + salary + age + working_hours + days_annual_leave,
    data = popu,
    family = poisson()
  )
  m_binom <- glm(
    binomY ~ category + sex + salary + age + working_hours + days_annual_leave,
    data = popu,
    family = binomial()
  )

  keep_terms <- c("salary", grep("^category|^sex", names(coef(m_pois)), value = TRUE))

  build_df <- function(mod, outcome_name, y_vec) {
    coefs <- coef(mod)[keep_terms]
    data.frame(
      Population = popu_label,
      Outcome = outcome_name,
      N_filtered = nrow(popu),
      N_PSU = n_distinct(popu$info_cluster1),
      N_SSU = n_distinct(popu$info_cluster2),
      Outcome_mean = mean(y_vec),
      Zero_prop = mean(y_vec == 0),
      Parameter = keep_terms,
      Census_beta = as.numeric(coefs),
      stringsAsFactors = FALSE
    )
  }

  bind_rows(
    build_df(m_pois, "Poisson", popu$poissY),
    build_df(m_binom, "Binomial", popu$binomY)
  )
}

if (sys.nframe() == 0L) {
  currdir <- getwd()
  popu_dir <- file.path(currdir, "data", "True")
  res_dir <- file.path(currdir, "simulations", "results")
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

  load(file.path(popu_dir, "popu1.RData"))
  res1 <- check_population_null(popu1, "popu1")
  rm(popu1)

  load(file.path(popu_dir, "popu2.RData"))
  res2 <- check_population_null(popu2, "popu2")
  rm(popu2)

  summary_df <- bind_rows(res1, res2)
  write.csv(summary_df, file.path(res_dir, "population_null_check.csv"), row.names = FALSE)
  print(summary_df)
  print(sessionInfo())
}
