###############################################################################
# replication_package_simulation_study.R
# Simulation study – benchmark designs and robustness designs 
#
# Purpose: Replicate simulation tables shown in working paper 
###############################################################################

# If needed, install ltop package
# install.packages("remotes")
# remotes::install_github("clusterrct/ltop")

library(ltop)
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(future.apply)
})

# DGP functions: apply_nonlinearity(), generate_treatment_effects(),
# generate_simpsons_data_with_treatment()
# Benchmark estimators: 
source("replication_package_helper_functions.r")

###############################################################################
# Parallel backend
###############################################################################
parallel <- TRUE
plan(if (parallel) multisession else sequential)

###############################################################################
# Fixed settings (same for every run)
###############################################################################
fixed <- list(
  N_clusters      = 10,
  n_per_cluster   = 1000,
  sig_x           = 1,
  n_dgp           = 100,
  covariates      = "X_it",
  calibrations    = c("uncalibrated", "full", "armwise_single", "pooled"),
  nonlinearity_on = "centered",
  p_treat         = 0.5,
  centre          = TRUE,          # see note below if you want this in the grid
  seed_base       = 42,
  total_possible  = 5000,
  include_dim     = TRUE,
  include_ols     = TRUE,
  out_dir         = "results",
  filename_prefix = "ltop"
)

###############################################################################
# Varying parameters (one row per simulation run)
###############################################################################
grid_tbl2 <- expand.grid(
  n_total  = c(fixed$N_clusters*fixed$n_per_cluster),
  nonl     = c("none"),
  hete     = c("none"),
  lambda   = c(-2, -1, 0, 0.25, 0.7, 1, 2.5, 3),
  fs_type  = c("ridge", "xgboost"),
  stringsAsFactors = FALSE
)

grid_tbl3 <- expand.grid(
  n_total  = c(fixed$N_clusters*fixed$n_per_cluster),
  nonl     = c("none","cubic","log"),
  hete     = c("none", "by_X", "by_X_sq", "by_X_cube"),
  lambda   = 1,
  fs_type  = c("ridge", "xgboost"),
  stringsAsFactors = FALSE
)

grid <- unique(rbind(grid_tbl2, grid_tbl3))

###############################################################################
# Run all combinations
###############################################################################
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]

  dgp_params <- list(
    beta_across             = g$lambda,
    sig_x                   = fixed$sig_x,
    nonlinearity            = g$nonl,
    nonlinearity_on         = fixed$nonlinearity_on,
    treatment_heterogeneity = g$hete
  )

  run_simulation(
    n_total         = g$n_total,
    N_clusters      = fixed$N_clusters,
    n_dgp           = fixed$n_dgp,
    dgp_params      = dgp_params,
    covariates      = fixed$covariates,
    fs_type         = g$fs_type,
    centre          = fixed$centre,
    calibrations    = fixed$calibrations,
    include_dim     = fixed$include_dim,
    include_ols     = fixed$include_ols,
    p_treat         = fixed$p_treat,
    total_possible  = fixed$total_possible,
    seed_base       = fixed$seed_base,
    out_dir         = fixed$out_dir,
    filename_prefix = sprintf("%s_ndgp%d_seed%d",
                              fixed$filename_prefix, fixed$n_dgp, fixed$seed_base)
  )
}

cat("\n\n*** ALL SIMULATIONS COMPLETED ***\n\n")
