pacman::p_load(dplyr, survey, mvtnorm, stringr)

prob <- c(0.0575, 0.0614, 0.0089,
          0.1406, 0.1023, 0.0128,
          0.1074, 0.1023, 0.0233,
          0.1751, 0.1636, 0.0447)

mean_matrix <- cbind(
  c(50, 45, 53, 33, 31, 35,
    20, 21, 17, 25, 27, 29),
  c(35, 34, 41, 45, 32, 28,
    46, 26, 30, 53, 31, 49),
  c(30, 32, 40, 50, 41, 54,
    34, 40, 31, 43, 31, 39),
  c(35, 35, 28, 28, 28, 28,
    21, 28, 28, 21, 35, 28)
)

corr_mat <- matrix(0.5, nrow = 4L, ncol = 4L)
diag(corr_mat) <- 1
vcov_list <- vector("list", 12L)
for (i in seq_len(12L)) {
  sd_vec <- sqrt(mean_matrix[i, ] / 5)
  vcov_list[[i]] <- diag(sd_vec) %*% corr_mat %*% diag(sd_vec)
}

generate_cc_sample <- function(n, prob, mean_matrix, vcov_list) {
  sex <- c("M", "F", "Not to Say")
  category <- c("A", "B", "C", "D")
  tb <- expand.grid(sex = sex, category = category, stringsAsFactors = FALSE)

  sexcat_ind <- sample.int(nrow(tb), size = n, replace = TRUE, prob = prob)
  data <- data.frame(
    id = seq_len(n),
    sex = factor(tb$sex[sexcat_ind], levels = sex),
    category = factor(tb$category[sexcat_ind], levels = category)
  )

  cov_mat <- matrix(NA_real_, nrow = n, ncol = 4L)
  for (z in unique(sexcat_ind)) {
    sec_ind <- which(sexcat_ind == z)
    cov_mat[sec_ind, ] <- abs(rmvnorm(length(sec_ind), mean = mean_matrix[z, ], sigma = vcov_list[[z]]))
  }

  data$x1 <- pmax(cov_mat[, 1L], 8)
  data$x2 <- pmin(pmax(cov_mat[, 2L], 16), 75)
  data$x3 <- pmin(cov_mat[, 3L], 75)
  data$x4 <- pmin(pmax(cov_mat[, 4L], 21), 50)

  y1 <- as.numeric(rexp(n, rate = 1) < 0.1)
  xstrats <- interaction(
    data$x1 > quantile(data$x1, probs = 0.75),
    data$x2 > quantile(data$x2, probs = 0.25)
  )

  strat_counts <- table(xstrats)
  sizes <- c(
    FALSE.FALSE = min(100L, as.integer(strat_counts[["FALSE.FALSE"]])),
    TRUE.FALSE = as.integer(strat_counts[["TRUE.FALSE"]]),
    FALSE.TRUE = min(100L, as.integer(strat_counts[["FALSE.TRUE"]])),
    TRUE.TRUE = min(100L, as.integer(strat_counts[["TRUE.TRUE"]]))
  )

  samplephase2 <- stratsample(xstrats, sizes)
  samplephase2 <- unique(c(samplephase2, which(y1 == 1)))
  in_phase2 <- seq_len(n) %in% samplephase2

  info_strata <- factor(ifelse(y1 == 1, "CASE", as.character(xstrats)))
  strat_pop <- table(info_strata)
  strat_sub <- table(info_strata[in_phase2])
  w_map <- as.numeric(strat_pop / strat_sub)
  names(w_map) <- names(strat_pop)

  data$info_strata <- info_strata
  data$sample.phase2 <- in_phase2
  data$y1 <- y1
  data$pw <- 0
  data$pw[in_phase2] <- w_map[as.character(info_strata[in_phase2])]
  data
}

multiTest <- function(mod) {
  waldC <- regTermTest(mod, ~category + sex, method = "Wald", df = Inf)
  scoreC <- svyscoretest(mod, drop.terms = ~category + sex, ddf = Inf, method = "pseudoscore")
  lrtC <- regTermTest(mod, ~category + sex, method = "LRT", df = Inf)
  wwaldC <- regTermTest(mod, ~category + sex, method = "WorkingWald", df = Inf)
  wscoreC <- svyscoretest(mod, drop.terms = ~category + sex, ddf = Inf, method = "working", lrt.approximation = "saddlepoint")

  list(
    p = c(
      as.numeric(waldC$p),
      as.numeric(scoreC[["p"]]),
      as.numeric(lrtC$p),
      as.numeric(wwaldC$p),
      as.numeric(wscoreC[["p"]])
    ),
    lambda = as.numeric(lrtC$lambda)
  )
}

pValues <- function(samp, rep_id = NA_integer_) {
  ccdesign <- twophase(
    id = list(~ id, ~ id),
    strata = list(NULL, ~ info_strata),
    data = samp,
    subset = ~ sample.phase2
  )

  wt <- weights(ccdesign, type = "sampling")
  wt_pos <- wt[wt > 0]
  wt_cv <- sd(wt_pos) / mean(wt_pos)

  bmod <- svyglm(
    y1 ~ category + sex + x1 + x2 + x3 + x4,
    design = ccdesign,
    family = quasibinomial()
  )

  res <- multiTest(bmod)
  p_df <- data.frame(
    Replicate = rep_id,
    Test = c("Wald", "Quasi-score", "Likelihood ratio", "Working Wald", "Working score"),
    `p-value` = as.numeric(res$p),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  diag_df <- data.frame(
    Replicate = rep_id,
    Phase2_n = sum(samp$sample.phase2),
    Design_df = as.numeric(degf(ccdesign)),
    Weight_CV = wt_cv,
    Lambda = paste(round(sort(res$lambda, decreasing = TRUE), 4L), collapse = ","),
    stringsAsFactors = FALSE
  )

  list(pvalues = p_df, diagnostics = diag_df)
}

exp_p <- function(pmatrix) {
  exp_mat <- pmatrix
  exp_mat[["p-value"]] <- as.numeric(exp_mat[["p-value"]])
  tests <- unique(pmatrix$Test)
  for (t_name in tests) {
    ind <- which(pmatrix$Test == t_name)
    currp <- as.numeric(pmatrix[["p-value"]][ind])
    exp_mat[["p-value"]][ind] <- rank(currp, ties.method = "first") / (length(currp) + 1)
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
