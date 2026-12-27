###############################################################################
# This file provides the code for helper functions for the simulation study:
# 1) Data generating process
# 2) Benchmark estimators: DiA and OLS
# 3) A single simulation draw
# 4) Run simulations
###############################################################################


##################
# Load libraries 
##################

library(ggplot2)
library(gridExtra)
library(dplyr)
library(tidyverse)
library(xgboost)
library(future.apply)

###############################################################################
# 1) Data generating process
###############################################################################

#######################################
# Nonlinearity in the baseline outcome
#######################################

#' Apply nonlinearity transformation
apply_nonlinearity <- function(X, type = 'none', scale = NULL) {

  # Input:
  # X: numeric vector of covariate
  # type: "none", "quadratic","cubic", "log" or a function f(x)
  # scale: multiplier, NULL uses the defaults (-3,-2,-2); custom functions default to 1
  #
  # Output:
  # numeric vector of length(X)
 
if (is.function(type)) {
    g <- type(X)
    if (is.null(scale)) scale <- 1
    return(scale * g)
  }
  
  type <- match.arg(type, c("none", "quadratic", "cubic", "log"))
  default_scale <- c(none = 0, quadratic = -3, cubic = -2, log = -2)
  if (is.null(scale)) scale <- default_scale[[type]]
  
  g <- switch(type,
    none      = rep(0, length(X)),
    quadratic = X^2,
    cubic     = X^3,
    log       = sign(X) * log1p(abs(X))
  )
  scale * g
}

####################
# Treatment effects
####################

generate_treatment_effects <- function(X, groups = NULL, Z_i = NULL,
                                        treatment_effect = 2.0,
                                        heterogeneity = "none", het_scale = -0.5) {

  # Input:
  # X: numeric vector of covariate
  # Z_i: numeric vector of cluster mean
  # treatment_effect: constant part of the treatment effect
  # heterogeneity: "none", "by_X","by_X_sq","by_X_cube", "by_Z" or a function h(X, Z_i, groups) returning a vector
  # het_scale: multiplier on the heterogeneous part (default -0.5)
  #
  # Output:
  # numeric vector of length(X)
    
if (is.function(heterogeneity)) {
    h <- heterogeneity(X, Z_i, groups)
  } else {
    heterogeneity <- match.arg(heterogeneity,
                               c("none", "by_X", "by_X_sq", "by_X_cube", "by_Z"))
    h <- switch(heterogeneity,
      none      = rep(0, length(X)),
      by_X      = X,
      by_X_sq   = X^2,
      by_X_cube = X^3,
      by_Z      = Z_i
    )
  }
  
  treatment_effect + het_scale * h
}

####################
# Full DGP
####################

# Simpson's-paradox clustered data with cluster-level treatment
generate_simpsons_data_with_treatment <- function(n_groups = 10,
                                                  n_per_group = 100,
                                                  group_mean_dist = function(n) runif(n, 0, 10),
                                                  beta_within = -2.0,
                                                  beta_across = 2.0,
                                                  sig_x = 1,
                                                  sig_u = 1,
                                                  sig_eps = 1,
                                                  nonlinearity = "none",
                                                  nonlinearity_scale = NULL,
                                                  nonlinearity_on = c("centered", "raw"),
                                                  treatment_effect = 2.0,
                                                  treatment_heterogeneity = "none",
                                                  het_scale = -0.5,
                                                  p_treat = 0.5,
                                                  assignment = c("bernoulli", "complete"),
                                                  seed = 42) {
    # Input:
    # n_groups        Number of clusters
    # n_per_group     Scalar, or vector of length n_groups (unbalanced)
    # group_mean_dist Function n -> n cluster means Z_i. Default runif(0,10)
    # beta_within     Within-cluster slope on X - Z
    # beta_across     Across-cluster slope on Z
    # sig_x, sig_u, sig_eps  SDs of unit covariate noise, cluster noise, idiosyncratic noise
    # nonlinearity, nonlinearity_scale  Passed to apply_nonlinearity()
    # nonlinearity_on "centered" applies g() to X - Z_i, "raw" to X
    # treatment_effect, treatment_heterogeneity, het_scale  Passed to generate_treatment_effects()
    # p_treat         Treatment probability (or share, if assignment = "complete")
    # assignment      "bernoulli": each cluster treated w.p. p_treat;
    #                        "complete": exactly round(p_treat * n_groups) treated
    # seed            RNG seed (NULL to leave RNG state alone)
    #
    # Output:
    # data.frame with columns
    #   X_it, Z_i, i, unit, W_i, Y_it_0, Y_it_1, tau_it, Y_it,
    #   plus attributes "params" (all arguments) and "true_ate" (mean of tau_it)


  nonlinearity_on <- match.arg(nonlinearity_on)
  assignment      <- match.arg(assignment)
  if (!is.null(seed)) set.seed(seed)

  # ---- Cluster structure -----------------------------------------------------
  n_per_group <- rep_len(n_per_group, n_groups)
  n_total     <- sum(n_per_group)
  groups      <- rep(seq_len(n_groups), times = n_per_group)
  unit        <- sequence(n_per_group)
  
  Z_groups <- group_mean_dist(n_groups)
  Z_i      <- Z_groups[groups]
  
  # ---- Covariate -------------------------------------------------------------
  X          <- Z_i + rnorm(n_total, 0, sig_x)
  X_centered <- X - Z_i

  # ---- Baseline potential outcome Y(0) ---------------------------------------
  u_groups <- rnorm(n_groups, 0, sig_u)
  u_i      <- u_groups[groups]
  
  X_for_g <- if (nonlinearity_on == "centered") X_centered else X

  Y0 <- beta_within * X_centered +
        beta_across * Z_i +
        u_i +
        apply_nonlinearity(X_for_g, nonlinearity, nonlinearity_scale) +
        rnorm(n_total, 0, sig_eps)

  
  # ---- Treatment effects and Y(1) --------------------------------------------
  tau <- generate_treatment_effects(X, Z_i, groups,
                                    treatment_effect = treatment_effect,
                                    heterogeneity    = treatment_heterogeneity,
                                    het_scale        = het_scale)
  Y1 <- Y0 + tau
  
  # ---- Cluster-level treatment assignment ------------------------------------
  treat <- switch(assignment,
    bernoulli = rbinom(n_groups, 1, p_treat),
    complete  = {
      n1 <- round(p_treat * n_groups)
      w  <- integer(n_groups); w[sample.int(n_groups, n1)] <- 1L; w
    }
  )
  W <- treat[groups]
  
  # ---- Assemble --------------------------------------------------------------
  df <- data.frame(
    X_it   = X,
    Z_i    = Z_i,
    i      = groups,
    unit   = unit,
    W_i    = W,
    Y_it_0 = Y0,
    Y_it_1 = Y1,
    tau_it = tau,
    Y_it   = ifelse(W == 1, Y1, Y0)
  )
  
  attr(df, "true_ate") <- mean(tau)
  attr(df, "params") <- list(
    n_groups = n_groups, n_per_group = n_per_group,
    beta_within = beta_within, beta_across = beta_across,
    sig_x = sig_x, sig_u = sig_u, sig_eps = sig_eps,
    nonlinearity = nonlinearity, nonlinearity_scale = nonlinearity_scale,
    nonlinearity_on = nonlinearity_on,
    treatment_effect = treatment_effect,
    treatment_heterogeneity = treatment_heterogeneity, het_scale = het_scale,
    p_treat = p_treat, assignment = assignment, seed = seed
  )
  df
}

###############################################################################
# 2) Benchmark estimators: DiA and OLS
###############################################################################
dia <- function(Y_i, W_c) mean(Y_i[W_c == 1]) - mean(Y_i[W_c == 0])

OLS_model <- function(df, treat_var, outcome_var, covariates) {
  fmla <- reformulate(c(treat_var, covariates), response = outcome_var)
  unname(coef(lm(fmla, data = df))[treat_var])
}



###############################################################################
# 3) A single simulation draw
###############################################################################

# Pre-compute cluster-level data
prepare_cluster_data <- function(df_base,
                                 group_ind = "i",
                                 y1        = "Y_it_1",
                                 y0        = "Y_it_0",
                                 covars    = "X_it") {
  # Input:
  # df_base:   individual-level data frame
  # group_ind: string, name of the cluster/group identifier column
  # y1, y0:    strings, names of the potential-outcome columns
  # covars:    character vector of covariate column names (can be length > 1)


  # Output:
  # cluster-level data frame with one row per group:
  #   - the group id column (keeps its original name)
  #   - Y1_i, Y0_i: group means of y1 and y0
  #   - <covar>_mean for each covariate

  df_base %>%
    group_by(.data[[group_ind]]) %>%
    summarise(
      Y1_i = mean(.data[[y1]]),
      Y0_i = mean(.data[[y0]]),
      across(all_of(covars), mean, .names = "{.col}_mean"),
      .groups = "drop"
    )
}

################################################################################
# One simulation run: fixed potential outcomes, loop over treatment assignments
################################################################################
run_one_dgp <- function(d,
                             N = 10,
                             n = 10000,
                             dgp_params = list(),
                             covariates = c("X_it"),
                             fs_type = "xgboost",
                             centre = TRUE,
                             calibrations = c("uncalibrated", "full", "armwise_single", "pooled"),
                             include_dim = TRUE,
                             include_ols = TRUE,
                             p_treat = NULL,
                             total_possible = 5000,
                             seed_base = 42,
                             return_estimates = FALSE) {

  # Input:
  # d              Replication index (used to offset the seed)
  # N, n           Number of clusters, total number of units (n_per_group = n / N)
  # dgp_params     Named list of further arguments passed verbatim to
  #                generate_simpsons_data_with_treatment(), e.g.
  #                list(beta_across = 2.5, nonlinearity = "quadratic",
  #                     treatment_heterogeneity = "by_X", nonlinearity_on = "centered")
  # covariates     Covariate columns used by the prediction functions, OLS and LTOP
  # fs_type        First-stage ML type (passed to the prediction / LTOP functions)
  # centre         Passed to ltop_prepare() for both potential outcomes
  # calibrations   Which LTOP variants to run: subset of
  #                c("uncalibrated", "full", "armwise_single", "pooled")
  # include_dim, include_ols   Whether to compute the DIM and OLS benchmarks
  # p_treat        Share of treated clusters per assignment; NULL -> dgp_params$p_treat
  #                if present, else 0.5. Number treated is k = round(p_treat * N)
  # total_possible Max number of assignments. If choose(N, k) exceeds this, that
  #                many assignments are drawn at random (with replacement)
  # seed_base      Seed offset; DGP seed is seed_base + d
  # return_estimates  If TRUE, also return the full matrix of estimates
  #
  # Output: list with
  #   metrics      matrix (estimators x c(bias, mse, rmse))
  #   calibration  data.frame, one row per calibrated LTOP variant, with mean
  #                calibration coefficients and arm-wise discrepancies
  #   true_tau     cluster-level ATE for this DGP draw
  #   n_assign     number of assignments evaluated
  #   estimates    (optional) n_assign x estimators matrix

  calibrations <- match.arg(calibrations, several.ok = TRUE)    

  # Estimator names, built from the arguments (no globals)
  est_names <- c(if (include_dim) "DIM", if (include_ols) "OLS",
                 paste0("LTOP_", calibrations))
    
  # --- DGP --------------------------------------------------------------------
  if (is.null(p_treat)) {
    p_treat <- if (!is.null(dgp_params$p_treat)) dgp_params$p_treat else 0.5
  }
  dgp_params$p_treat <- NULL   # not an argument of the DGP function

  dgp_args <- modifyList(
    list(n_groups = N, n_per_group = n / N, seed = seed_base + d),
    dgp_params
  )
  df_base <- do.call(generate_simpsons_data_with_treatment, dgp_args)

  # Cluster-level potential outcomes and target
  df_cluster <- prepare_cluster_data(df_base, group_ind = "i",
                                     y1 = "Y_it_1", y0 = "Y_it_0",
                                     covars = covariates)
  true_tau <- mean(df_cluster$Y1_i - df_cluster$Y0_i)

  # --- Assignments: enumerate if feasible, otherwise sample -------------------
  clusters <- sort(unique(df_base$i))
  k <- round(p_treat * N)
  if (k < 2 || N - k < 2) {
    stop("Need at least 2 treated and 2 control clusters for LTOP.")
  }

  assignments <- if (choose(N, k) <= total_possible) {
    combn(clusters, k, simplify = FALSE)
  } else {
    replicate(total_possible, sort(sample(clusters, k)), simplify = FALSE)
  }
  n_assign <- length(assignments)

  # Each model's centring mean uses the same covariates for every assignment.
  # Prepare both potential outcomes once, then reuse their prediction columns.
  p0 <- ltop::ltop_prepare(df_base, "Y_it_0", group_ind = "i",
                           covariates = covariates, type = fs_type, centre = centre)
  p1 <- ltop::ltop_prepare(df_base, "Y_it_1", group_ind = "i",
                           covariates = covariates, type = fs_type, centre = centre)
  p0$fits <- p1$fits <- NULL  # ltop_estimate() only needs the prepared summaries

  est_mat <- matrix(NA_real_, n_assign, length(est_names),
                    dimnames = list(NULL, est_names))
  cal_rows <- vector("list", n_assign * length(calibrations))
  cal_idx  <- 0L
  df_temp  <- df_base[, c("i", covariates, "Y_it_0", "Y_it_1")]

  # --- Loop over assignments --------------------------------------------------
  for (a in seq_len(n_assign)) {
    treated <- assignments[[a]]

    # Cluster-level realised outcomes
    W_c <- as.integer(clusters %in% treated)
    Y_i <- W_c * df_cluster$Y1_i + (1 - W_c) * df_cluster$Y0_i

    # Individual-level realised outcomes
    W <- as.integer(df_temp$i %in% treated)
    df_temp$W_i  <- W
    df_temp$Y_it <- W * df_temp$Y_it_1 + (1 - W) * df_temp$Y_it_0

    # Columns index training clusters. Select each cluster's realised arm.
    tr <- W_c == 1L
    prep <- p0
    prep$bar_Y[tr] <- p1$bar_Y[tr]
    prep$pair_predictions[, tr] <- p1$pair_predictions[, tr, drop = FALSE]
    prep$pred_matrix[, tr] <- p1$pred_matrix[, tr, drop = FALSE]
    if (centre) prep$c_k[tr] <- p1$c_k[tr]

    # Benchmarks
    if (include_dim) est_mat[a, "DIM"] <- dia(Y_i, W_c)
    if (include_ols) est_mat[a, "OLS"] <- OLS_model(df_temp, "W_i", "Y_it", covariates)

    # LTOP variants
    for (ct in calibrations) {
      out <- ltop::ltop_estimate(prep, W = W_c, calibration = ct)
      est_mat[a, paste0("LTOP_", ct)] <- out$tau_hat

      cal_idx <- cal_idx + 1L
      cal_rows[[cal_idx]] <- data.frame(calibration = ct,
                                        n_fallback  = out$n_fallback)
    }
  }

  # --- Metrics ----------------------------------------------------------------
  err <- est_mat - true_tau
  metrics <- cbind(bias = colMeans(err),
                   mse  = colMeans(err^2),
                   rmse = sqrt(colMeans(err^2)))
  rownames(metrics) <- est_names

  # --- Calibration diagnostics: one row per calibration type ------------------
  cal_rows <- cal_rows[seq_len(cal_idx)]
  calibration <- if (length(cal_rows) > 0 && length(calibrations) > 0) {
    cal_df <- do.call(rbind, cal_rows)
    aggregate(n_fallback ~ calibration, data = cal_df, FUN = mean)
  } else {
    NULL
  }

  out <- list(
    metrics     = metrics,
    calibration = calibration,
    true_tau    = true_tau,
    n_assign    = n_assign
  )
  if (return_estimates) out$estimates <- est_mat
  out
}

###############################################################################
# 4) Run simulations
###############################################################################

###########################
# Multiple simulation runs
###########################

# Function to run simulations for one parameter combination
run_simulation <- function(n_total,
                           N_clusters,
                           n_dgp,
                           dgp_params = list(),
                           covariates = c("X_it"),
                           fs_type = "xgboost",
                           centre = TRUE,
                           calibrations = c("uncalibrated", "full", "armwise_single", "pooled"),
                           include_dim = TRUE,
                           include_ols = TRUE,
                           p_treat = NULL,
                           total_possible = 5000,
                           seed_base = 42,
                           out_dir = ".",
                           filename_prefix = "ltop",
                           save_results = TRUE,
                           verbose = TRUE) {

  # Input:
  # n_total, N_clusters   Total units and number of clusters (passed as n, N)
  # n_dgp                 Number of DGP replications (each loops over assignments)
  # dgp_params            Named list forwarded to generate_simpsons_data_with_treatment()
  #                       via run_one_dgp_fast(), e.g.
  #                       list(beta_across = 2.5, nonlinearity = "quadratic",
  #                            treatment_heterogeneity = "by_X", sig_x = 1)
  # covariates, fs_type, centre, calibrations, include_dim, include_ols,
  # total_possible, seed_base   Forwarded to run_one_dgp_fast()
  # out_dir, filename_prefix    Where / under what name to save
  # save_results          If FALSE, nothing is written to disk
  # verbose               Print progress and summaries
  #
  # Output (invisibly): list with
  #   summary        data.frame: estimator x c(bias, mse, rmse), averaged over DGPs
  #   metrics_long   data.frame: one row per (dgp, estimator) with bias, mse, rmse
  #   metrics_array  3D array estimators x metrics x dgp
  #   calibration    data.frame: one row per (dgp, calibration type)
  #   calibration_summary  data.frame: one row per calibration type (means over DGPs)
  #   true_tau       vector of per-DGP true ATEs
  #   config         list of all settings used
  #   filename       path of the saved file (NULL if not saved)

  config <- list(
    n_total = n_total, N_clusters = N_clusters, n_dgp = n_dgp,
    dgp_params = dgp_params, covariates = covariates, fs_type = fs_type,
    centre = centre, calibrations = calibrations,
    include_dim = include_dim, include_ols = include_ols,
    total_possible = total_possible, seed_base = seed_base
  )
    
    if (verbose) {
        cat("\n==================================================\n")
        cat("Running: n_total =", n_total, "| N =", N_clusters,
            "| fs =", fs_type,  "\n")
        if (length(dgp_params) > 0) {
          cat("DGP params:", .format_params(dgp_params, sep = " | "), "\n")
        }
        cat("==================================================\n")
      }

  start_time <- Sys.time()
  
  results <- future_lapply(1:n_dgp, function(s) {
    run_one_dgp(
      d = s,
      N = N_clusters,
      n = n_total,
      covariates = covariates,
      dgp_params = dgp_params,
      fs_type        = fs_type,
      centre         = centre,
      calibrations   = calibrations,
      include_dim    = include_dim,
      include_ols    = include_ols,
      p_treat        = p_treat,
      total_possible = total_possible,
      seed_base      = seed_base
    )
  }, future.seed = TRUE)
  
    if (verbose) {
        cat("Time elapsed:", format(round(Sys.time() - start_time, 1)), "\n")
      }

    # ---- Estimator metrics --------------------------------------------------------
  # Each x$metrics is an (estimators x c(bias, mse, rmse)) matrix with rownames
  metrics_array <- simplify2array(lapply(results, `[[`, "metrics"))  # est x metric x dgp
  dimnames(metrics_array)[[3]] <- paste0("dgp_", seq_len(n_dgp))
  
  metrics_long <- bind_rows(lapply(seq_len(n_dgp), function(s) {
    m <- results[[s]]$metrics
    data.frame(dgp = s, estimator = rownames(m), m, row.names = NULL)
  }))
  
  summary_df <- metrics_long %>%
    group_by(estimator) %>%
    summarise(across(c(bias, mse, rmse), mean), .groups = "drop") %>%
    # keep the estimator order from the first replication
    arrange(match(estimator, rownames(results[[1]]$metrics))) %>%
    as.data.frame()
  
  true_tau <- vapply(results, `[[`, numeric(1), "true_tau")
  
  # ---- Calibration diagnostics ------------------------------------------------
  calibration_df <- bind_rows(lapply(seq_len(n_dgp), function(s) {
    cal <- results[[s]]$calibration
    if (is.null(cal)) return(NULL)
    cbind(dgp = s, cal)
  }))
  
  calibration_summary <- if (nrow(calibration_df) > 0) {
    calibration_df %>%
      group_by(calibration) %>%
      summarise(across(-dgp, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
      as.data.frame()
  } else {
    NULL
  }

  # ---- Save ---------------------------------------------------------------------
  filename <- NULL
  if (save_results) {
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    filename <- file.path(out_dir, paste0(
      filename_prefix,
      "_N", N_clusters, "_n", n_total, "_fs-", fs_type, "_centre-", centre,
      if (length(dgp_params) > 0) paste0("_", .format_params(dgp_params, sep = "_")) else "",
      ".rds"
    ))
    sim <- list(
      summary             = summary_df,
      metrics_long        = metrics_long,
      metrics_array       = metrics_array,
      calibration         = calibration_df,
      calibration_summary = calibration_summary,
      true_tau            = true_tau,
      config              = config,
      filename            = filename
    )
    saveRDS(sim, filename)
    if (verbose) cat("Results saved to:", filename, "\n")
  } else {
    sim <- list(
      summary = summary_df, metrics_long = metrics_long, metrics_array = metrics_array,
      calibration = calibration_df, calibration_summary = calibration_summary,
      true_tau = true_tau, config = config, filename = NULL
    )
  }
  
  invisible(sim)
}

# Helper: turn a named parameter list into "name-value" tokens for printing
# and filenames. Functions (e.g. group_mean_dist) are labelled "custom";
# "." in numbers becomes "p" so filenames stay clean.
.format_params <- function(params, sep = "_") {
  if (length(params) == 0) return("")
  tokens <- vapply(names(params), function(nm) {
    v <- params[[nm]]
    val <- if (is.function(v)) "custom"
           else if (is.null(v)) "NULL"
           else paste(as.character(v), collapse = "-")
    val <- gsub("\\.", "p", val)
    val <- gsub("[^A-Za-z0-9p_\\-]", "", val)
    paste0(nm, "-", val)
  }, character(1))
  paste(tokens, collapse = sep)
}
