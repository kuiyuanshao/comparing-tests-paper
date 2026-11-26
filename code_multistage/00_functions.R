pacman::p_load(dplyr, survey, stringr)

allocate_counts <- function(total, n_groups, min_size = 1L) {
  min_size <- min(as.integer(min_size), as.integer(floor(total / n_groups)))
  rem <- as.integer(total - n_groups * min_size)
  counts <- as.integer(rmultinom(1L, size = rem, prob = rep(1 / n_groups, n_groups)))
  counts + min_size
}

sim_idsc <- function(npopu, nstrata, ncluster1, ncluster2) {
  length_cluster1 <- allocate_counts(ncluster1, nstrata, min_size = 2L)
  length_cluster2 <- allocate_counts(ncluster2, ncluster1, min_size = 5L)
  length_id <- allocate_counts(npopu, ncluster2, min_size = 250L)

  strata_of_c1 <- rep(seq_len(nstrata), length_cluster1)
  strata_of_c2 <- rep(strata_of_c1, length_cluster2)
  c1_of_c2 <- rep(seq_len(ncluster1), length_cluster2)

  data.frame(
    id = seq_len(npopu),
    info_strata = rep(strata_of_c2, length_id),
    info_cluster1 = rep(c1_of_c2, length_id),
    info_cluster2 = rep(seq_len(ncluster2), length_id)
  )
}

sim_covariates <- function(data, prob, mean_matrix, vcov_list, scale, lambda_mean) {
  sex_levels <- c("M", "F", "Not to Say")
  cat_levels <- c("A", "B", "C", "D")
  tb <- expand.grid(sex = seq_along(sex_levels), category = seq_along(cat_levels))

  npopu <- nrow(data)
  n_c1 <- max(data$info_cluster1)
  n_c2 <- max(data$info_cluster2)

  c2_counts <- tabulate(data$info_cluster2, nbins = n_c2)
  c2_ends <- cumsum(c2_counts)
  c2_starts <- c2_ends - c2_counts + 1L

  strata_of_c2 <- data$info_strata[c2_starts]
  c1_of_c2 <- data$info_cluster1[c2_starts]

  u_psu_pois <- rnorm(n_c1, mean = 0, sd = 0.35)
  u_psu_binom <- rnorm(n_c1, mean = 0, sd = 0.6)

  outcome_lambda <- exp(log(lambda_mean + 2) + u_psu_pois[c1_of_c2] + rnorm(n_c2, mean = 0, sd = 0.2))
  poissY <- rpois(npopu, lambda = outcome_lambda[data$info_cluster2])

  outcome_prob <- plogis(u_psu_binom[c1_of_c2] + rnorm(n_c2, mean = 0, sd = 0.35))
  binomY <- rbinom(npopu, size = 1L, prob = outcome_prob[data$info_cluster2])

  sex_idx <- integer(npopu)
  cat_idx <- integer(npopu)
  salary <- numeric(npopu)
  age <- numeric(npopu)
  working_hours <- numeric(npopu)
  days_annual_leave <- numeric(npopu)

  log_prob <- log(prob)
  n_cells <- nrow(tb)
  eye4 <- diag(4L)

  for (k in seq_len(n_c2)) {
    n_k <- c2_counts[k]
    if (n_k == 0L) next
    idx <- c2_starts[k]:c2_ends[k]
    i <- strata_of_c2[k]
    j <- c1_of_c2[k]

    log_p <- log_prob + rnorm(n_cells, mean = 0, sd = 0.25)
    probc <- exp(log_p)
    probc <- probc / sum(probc)
    sexcat_ind <- sample.int(n_cells, size = n_k, replace = TRUE, prob = probc)

    sex_idx[idx] <- tb$sex[sexcat_ind]
    cat_idx[idx] <- tb$category[sexcat_ind]

    curr_scale <- 10 * i + j / 10 + k / 500
    curr_sd <- abs(rnorm(1L, mean = i, sd = 10)) + 1
    salary_muc <- mean_matrix[, 1L] + rnorm(n_cells, mean = curr_scale * 10 / scale, sd = curr_sd)
    age_muc <- mean_matrix[, 2L] + rnorm(n_cells, mean = curr_scale * 10 / scale, sd = curr_sd)
    hour_muc <- mean_matrix[, 3L] + rnorm(n_cells, mean = curr_scale * 15 / scale, sd = curr_sd)
    annualleave_muc <- mean_matrix[, 4L] + rnorm(n_cells, mean = curr_scale * 10 / scale, sd = curr_sd)

    cov_mat <- matrix(0, nrow = n_k, ncol = 4L)
    for (z in unique(sexcat_ind)) {
      sec_ind <- which(sexcat_ind == z)
      m_z <- length(sec_ind)
      current_vcov <- vcov_list[[z]] * exp(rnorm(1L, mean = 0, sd = 0.15)) +
        eye4 * runif(4L, min = 0.05, max = 0.2)
      chol_v <- chol(current_vcov)
      z_mat <- matrix(rnorm(m_z * 4L), nrow = m_z, ncol = 4L) %*% chol_v
      z_mat[, 1L] <- z_mat[, 1L] + salary_muc[z]
      z_mat[, 2L] <- z_mat[, 2L] + age_muc[z]
      z_mat[, 3L] <- z_mat[, 3L] + hour_muc[z]
      z_mat[, 4L] <- z_mat[, 4L] + annualleave_muc[z]
      cov_mat[sec_ind, ] <- abs(z_mat)
    }

    salary[idx] <- pmax(round(cov_mat[, 1L], 2L), 8)
    age[idx] <- pmin(pmax(round(cov_mat[, 2L], 2L), 16), 75)
    working_hours[idx] <- pmin(round(cov_mat[, 3L]), 75)
    days_annual_leave[idx] <- pmin(pmax(round(cov_mat[, 4L]), 21), 50)
  }

  data$sex <- factor(sex_idx, levels = seq_along(sex_levels), labels = sex_levels)
  data$category <- factor(cat_idx, levels = seq_along(cat_levels), labels = cat_levels)
  data$salary <- salary
  data$age <- age
  data$working_hours <- working_hours
  data$days_annual_leave <- days_annual_leave
  data$poissY <- poissY
  data$binomY <- binomY
  data
}

random_cluster <- function(capacities, m, min_per_group = 1L) {
  min_vec <- pmin(as.integer(min_per_group), as.integer(capacities))
  cluster <- as.integer(round(capacities / sum(capacities) * m))
  cluster <- pmax(cluster, min_vec)
  cluster <- pmin(cluster, as.integer(capacities))

  while (sum(cluster) < m) {
    avail <- which(cluster < capacities)
    idx <- avail[sample.int(length(avail), 1L)]
    cluster[idx] <- cluster[idx] + 1L
  }
  while (sum(cluster) > m) {
    avail <- which(cluster > min_vec)
    idx <- avail[sample.int(length(avail), 1L)]
    cluster[idx] <- cluster[idx] - 1L
  }
  cluster
}

phaseSamp <- function(groups_list, num) {
  res <- vector("list", length(groups_list))
  prob <- numeric(length(groups_list))
  for (i in seq_along(groups_list)) {
    pool <- groups_list[[i]]
    k <- num[i]
    res[[i]] <- pool[sample.int(length(pool), size = k, replace = FALSE)]
    prob[i] <- k / length(pool)
  }
  list(unlist(res, use.names = FALSE), prob)
}

filter_population <- function(data, min_ssu_size = 200L, min_ssu_per_psu = 5L) {
  c2_counts <- tabulate(data$info_cluster2)
  keep_c2 <- which(c2_counts >= min_ssu_size)
  keep_row <- data$info_cluster2 %in% keep_c2
  if (all(keep_row)) {
    c2_ends <- which(c(diff(data$info_cluster2) != 0L, TRUE))
    c1_of_c2 <- data$info_cluster1[c2_ends]
    c1_ssu_counts <- tabulate(c1_of_c2)
    keep_c1 <- which(c1_ssu_counts >= min_ssu_per_psu)
    if (all(c1_of_c2 %in% keep_c1) && !is.unsorted(data$info_cluster2)) {
      return(data)
    }
  }
  popu <- data[keep_row, , drop = FALSE]
  c1_c2 <- unique(popu[, c("info_cluster1", "info_cluster2"), drop = FALSE])
  c1_ssu_counts <- tabulate(c1_c2$info_cluster1)
  keep_c1 <- which(c1_ssu_counts >= min_ssu_per_psu)
  popu <- popu[popu$info_cluster1 %in% keep_c1, , drop = FALSE]
  ord <- order(popu$info_strata, popu$info_cluster1, popu$info_cluster2)
  popu[ord, , drop = FALSE]
}

build_sampling_index <- function(popu) {
  if (!is.unsorted(popu$info_cluster2)) {
    c2_ends <- which(c(diff(popu$info_cluster2) != 0L, TRUE))
    c2_starts <- c(1L, c2_ends[-length(c2_ends)] + 1L)
    c2_ids <- popu$info_cluster2[c2_starts]
    c1_of_c2 <- popu$info_cluster1[c2_starts]
    st_of_c2 <- popu$info_strata[c2_starts]

    ssu_row_list <- mapply(seq.int, c2_starts, c2_ends, SIMPLIFY = FALSE)
    names(ssu_row_list) <- as.character(c2_ids)

    psu_list <- split(c2_ids, c1_of_c2)

    psu_keep <- !duplicated(c1_of_c2)
    psu_ids <- c1_of_c2[psu_keep]
    psu_st <- st_of_c2[psu_keep]
    ord_psu <- order(psu_st, psu_ids)
    strata_list <- split(psu_ids[ord_psu], psu_st[ord_psu])
  } else {
    psu_by_strata <- popu %>%
      distinct(info_strata, info_cluster1) %>%
      arrange(info_strata, info_cluster1)
    strata_list <- split(psu_by_strata$info_cluster1, psu_by_strata$info_strata)

    ssu_by_psu <- popu %>%
      distinct(info_cluster1, info_cluster2) %>%
      arrange(info_cluster1, info_cluster2)
    psu_list <- split(ssu_by_psu$info_cluster2, ssu_by_psu$info_cluster1)

    ssu_row_list <- split(seq_len(nrow(popu)), popu$info_cluster2)
  }

  list(
    strata_list = strata_list,
    strata_ids = as.integer(names(strata_list)),
    strata_caps = as.integer(lengths(strata_list)),
    psu_list = psu_list,
    ssu_row_list = ssu_row_list
  )
}

generateSamp <- function(popu, nstratum, ninfo_cluster1, ninfo_cluster2, nobserv, samp_index = NULL) {
  if (is.null(samp_index)) {
    samp_index <- build_sampling_index(popu)
  }

  clus_size1 <- random_cluster(samp_index$strata_caps, ninfo_cluster1, min_per_group = 2L)
  selstage1_out <- phaseSamp(samp_index$strata_list, clus_size1)
  selstage1 <- selstage1_out[[1L]]
  prob1_map <- selstage1_out[[2L]]
  names(prob1_map) <- as.character(samp_index$strata_ids)

  psu_sub <- samp_index$psu_list[as.character(selstage1)]
  psu_caps <- as.integer(lengths(psu_sub))
  clus_size2 <- random_cluster(psu_caps, ninfo_cluster2, min_per_group = 1L)
  selstage2_out <- phaseSamp(psu_sub, clus_size2)
  selstage2 <- selstage2_out[[1L]]
  prob2_map <- selstage2_out[[2L]]
  names(prob2_map) <- as.character(selstage1)

  ssu_sub <- samp_index$ssu_row_list[as.character(selstage2)]
  selstage3_out <- phaseSamp(ssu_sub, rep(as.integer(nobserv), length(ssu_sub)))
  row_idx <- selstage3_out[[1L]]
  prob3_map <- selstage3_out[[2L]]
  names(prob3_map) <- as.character(selstage2)

  samp <- popu[row_idx, , drop = FALSE]
  s_key <- as.character(samp$info_strata)
  c1_key <- as.character(samp$info_cluster1)
  c2_key <- as.character(samp$info_cluster2)

  samp$prob_stage1 <- unname(prob1_map[s_key])
  samp$prob_stage2 <- unname(prob2_map[c1_key])
  samp$prob_stage3 <- unname(prob3_map[c2_key])
  samp$prob <- samp$prob_stage1 * samp$prob_stage2 * samp$prob_stage3
  samp$pw <- 1 / samp$prob
  samp
}

adjusted_wald_p <- function(wald_chisq, q, d) {
  f_stat <- ((d - q + 1) / (d * q)) * as.numeric(wald_chisq)
  pf(f_stat, df1 = q, df2 = d - q + 1, lower.tail = FALSE)
}

multiTest <- function(mod, term, design_df) {
  f_term <- if (term == 1L) ~salary else ~category + sex

  waldF <- regTermTest(mod, f_term, method = "Wald")
  scoreF <- svyscoretest(mod, drop.terms = f_term, method = "pseudoscore")
  lrtF <- regTermTest(mod, f_term, method = "LRT")
  wwaldF <- regTermTest(mod, f_term, method = "WorkingWald")
  wscoreF <- svyscoretest(mod, drop.terms = f_term, method = "working", lrt.approximation = "saddlepoint")

  waldC <- regTermTest(mod, f_term, method = "Wald", df = Inf)
  scoreC <- svyscoretest(mod, drop.terms = f_term, ddf = Inf, method = "pseudoscore")
  lrtC <- regTermTest(mod, f_term, method = "LRT", df = Inf)
  wwaldC <- regTermTest(mod, f_term, method = "WorkingWald", df = Inf)
  wscoreC <- svyscoretest(mod, drop.terms = f_term, ddf = Inf, method = "working", lrt.approximation = "saddlepoint")

  adj_wald_p <- adjusted_wald_p(waldC$chisq, q = as.numeric(waldC$df), d = design_df)

  list(
    F = c(as.numeric(waldF$p), as.numeric(scoreF[["p"]]), as.numeric(lrtF$p),
          as.numeric(wwaldF$p), as.numeric(wscoreF[["p"]]), as.numeric(adj_wald_p)),
    C = c(as.numeric(waldC$p), as.numeric(scoreC[["p"]]), as.numeric(lrtC$p),
          as.numeric(wwaldC$p), as.numeric(wscoreC[["p"]])),
    lambda = as.numeric(lrtC$lambda)
  )
}

pValues <- function(samp, rep_id = NA_integer_) {
  multidesign <- svydesign(
    ids = ~ info_cluster1 + info_cluster2 + id,
    strata = ~ info_strata,
    data = samp,
    weights = ~ pw
  )

  design_df <- as.numeric(degf(multidesign))
  wt <- weights(multidesign)
  wt_cv <- sd(wt) / mean(wt)

  pmod <- svyglm(
    poissY ~ category + sex + salary + age + working_hours + days_annual_leave,
    design = multidesign,
    family = poisson(),
    deff = TRUE
  )

  bmod <- svyglm(
    binomY ~ category + sex + salary + age + working_hours + days_annual_leave,
    design = multidesign,
    family = quasibinomial(),
    deff = TRUE
  )

  single_p <- multiTest(pmod, term = 1L, design_df = design_df)
  single_b <- multiTest(bmod, term = 1L, design_df = design_df)
  multi_p <- multiTest(pmod, term = 5L, design_df = design_df)
  multi_b <- multiTest(bmod, term = 5L, design_df = design_df)

  tests_F <- c("Wald", "Quasi-score", "Likelihood ratio", "Working Wald", "Working score", "Adjusted Wald")
  tests_C <- c("Wald", "Quasi-score", "Likelihood ratio", "Working Wald", "Working score")

  make_block <- function(vals, test_names, outcome, q_label, ref_label) {
    data.frame(
      Replicate = rep_id,
      `Outcome Distribution` = outcome,
      q = q_label,
      `Reference Distribution` = ref_label,
      Test = test_names,
      `p-value` = as.numeric(vals),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }

  p_df <- bind_rows(
    make_block(single_p$F, tests_F, "Poisson", "1 term", "F"),
    make_block(single_b$F, tests_F, "Binomial", "1 term", "F"),
    make_block(multi_p$F, tests_F, "Poisson", "5 terms", "F"),
    make_block(multi_b$F, tests_F, "Binomial", "5 terms", "F"),
    make_block(single_p$C, tests_C, "Poisson", "1 term", "C"),
    make_block(single_b$C, tests_C, "Binomial", "1 term", "C"),
    make_block(multi_p$C, tests_C, "Poisson", "5 terms", "C"),
    make_block(multi_b$C, tests_C, "Binomial", "5 terms", "C")
  )

  cat_idx <- grep("^category|^sex", names(coef(pmod)))
  diag_df <- data.frame(
    Replicate = rep_id,
    Design_df = design_df,
    Weight_CV = wt_cv,
    Pois_deff = paste(round(deff(pmod)[cat_idx], 4L), collapse = ","),
    Binom_deff = paste(round(deff(bmod)[cat_idx], 4L), collapse = ","),
    Pois_lambda = paste(round(sort(multi_p$lambda, decreasing = TRUE), 4L), collapse = ","),
    Binom_lambda = paste(round(sort(multi_b$lambda, decreasing = TRUE), 4L), collapse = ","),
    stringsAsFactors = FALSE
  )

  list(pvalues = p_df, diagnostics = diag_df)
}

exp_p <- function(pmatrix) {
  exp_mat <- pmatrix
  exp_mat[["p-value"]] <- as.numeric(exp_mat[["p-value"]])
  tests <- unique(pmatrix$Test)
  refs <- unique(pmatrix$`Reference Distribution`)
  qs <- unique(pmatrix$q)
  outs <- unique(pmatrix$`Outcome Distribution`)

  for (t_name in tests) {
    for (r_name in refs) {
      for (q_name in qs) {
        for (o_name in outs) {
          ind <- which(
            pmatrix$Test == t_name &
              pmatrix$`Reference Distribution` == r_name &
              pmatrix$q == q_name &
              pmatrix$`Outcome Distribution` == o_name
          )
          if (length(ind) == 0L) next
          currp <- as.numeric(pmatrix[["p-value"]][ind])
          exp_mat[["p-value"]][ind] <- rank(currp, ties.method = "first") / (length(currp) + 1)
        }
      }
    }
  }
  exp_mat
}

get_chunk_reps <- function(task_id, n_tasks, n_rep = 1000L) {
  chunk_size <- ceiling(n_rep / n_tasks)
  start_i <- (task_id - 1L) * chunk_size + 1L
  end_i <- min(task_id * chunk_size, n_rep)
  if (start_i > n_rep) return(integer(0L))
  seq.int(start_i, end_i)
}
