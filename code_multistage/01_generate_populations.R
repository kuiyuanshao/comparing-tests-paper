pacman::p_load(dplyr, stringr)

currdir <- getwd()

source(paste0(currdir, "/00_functions.R"))
npopu <- 1e7
nstrata <- 10
ncluster1 <- 200
ncluster2 <- 8000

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

scale <- 10 * nstrata + ncluster1 / 10 + ncluster2 / 500

set.seed(2024)
initial_data <- sim_idsc(npopu, nstrata, ncluster1, ncluster2)

popu_dir <- file.path(currdir, "data", "True")
params_dir <- file.path(currdir, "data", "params")
dir.create(popu_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params_dir, recursive = TRUE, showWarnings = FALSE)

popu_params <- list(
  npopu = npopu,
  nstrata = nstrata,
  ncluster1 = ncluster1,
  ncluster2 = ncluster2,
  scale = scale,
  seed_structure = 2024L,
  seed_popu1 = 12345L,
  seed_popu2 = 54321L,
  lambda_mean_popu1 = 40,
  lambda_mean_popu2 = 0
)
save(popu_params, file = file.path(params_dir, "population_params.RData"))

set.seed(12345)
system.time({
  popu1 <- sim_covariates(initial_data, prob, mean_matrix, vcov_list, scale, lambda_mean = 40)
})
save(popu1, file = file.path(popu_dir, "popu1.RData"))

set.seed(54321)
system.time({
  popu2 <- sim_covariates(initial_data, prob, mean_matrix, vcov_list, scale, lambda_mean = 0)
})
save(popu2, file = file.path(popu_dir, "popu2.RData"))
