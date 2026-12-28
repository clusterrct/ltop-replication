library(tidyverse)
library(estimatr)
library(haven)
library(ltop)

#run in ltop-replication directory
#setwd("")

df <- read_dta("./empirical application/AlanCorekciogluSutter_final.dta")


get_analysis_data <- function(df, y_covariate) {
  analysis_data <- df %>%
    filter(part == 1) %>%
    select(sectorid, firmid, treat, ravenscore, eyescore, 
           agenew, malenew, married, kids, ldsize, lesize, dmaleshare, 
           tenure_yr_end, 
           all_of(y_covariate),
           #extra variables
           bmarried, tenure_yr, work7_age, work7male, work7_leader, bravenscore, 
           beyescore, risk_sd, comp_decision, cont_sd,
           bwsatis_sd, bdeptcoop_sd, bmerit_sd, bdesnorm_sd, bpresnorm_sd,
           bleaderq_sd, leader_nominated_help, leader_nominated_pers) %>%
    drop_na(sectorid, firmid, 
            all_of(y_covariate),
            treat, ravenscore, eyescore, 
            agenew, malenew, married, kids, ldsize, lesize, dmaleshare, 
            tenure_yr_end) %>%
    #bulk-create some is_missing variables and remove missing values
    mutate(across(c("bmarried", "tenure_yr", "work7_age", "work7male", "work7_leader", 
                    "bravenscore", "beyescore", "risk_sd", "comp_decision", "cont_sd",
                    "bwsatis_sd", "bdeptcoop_sd", "bmerit_sd", "bdesnorm_sd", 
                    "bpresnorm_sd", "bleaderq_sd", "leader_nominated_help", "leader_nominated_pers"),
                  .fns = ~ as.numeric(is.na(.x)),
                  .names = "is_missing_{.col}" )) %>%
    mutate(across(c("bmarried", "tenure_yr", "work7_age", "work7male", "work7_leader", 
                    "bravenscore", "beyescore", "risk_sd", "comp_decision", "cont_sd",
                    "bwsatis_sd", "bdeptcoop_sd", "bmerit_sd", "bdesnorm_sd", 
                    "bpresnorm_sd", "bleaderq_sd", "leader_nominated_help", "leader_nominated_pers"),
                  .fns = ~ coalesce(.x, 0))) %>%
    mutate(strata = sectorid,
           W = treat,
           Y = .data[[y_covariate]],
           cluster_num = firmid)
  
  #find everything with 0 variance (i.e. just constant)
  #and remove it from the analysis equation
  cols_to_remove <- c(colnames(analysis_data)[((analysis_data %>% summarise(across(everything(), sd))) == 0)[1,]],
                      "sectorid", "firmid", "wsatis", "treat", "merit", "deptcoop", 
                      "strata", "W", "cluster_num", "Y", "resid_Y", "resid_T", "weights", y_covariate)
  
  
  all_analysis_covariates <- setdiff(colnames(analysis_data), cols_to_remove)
  
  return(list("analysis_data" = analysis_data, "all_analysis_covariates" = all_analysis_covariates))
}


for (estimator in c("pooled", "armwise_single", "uncalibrated")) {
  
  regularisation_setting <- "none"
  
  ML_learner <- "ridge"
  
  # ***************************************************************************
  # ***************************** JOB SEPERATIONS ***************************** 
  # ***************************************************************************
  
  print("Variable: sep_imp")
  print(paste0("Estimator: ", estimator))
  
  out <- get_analysis_data(df, "sep_imp")
  analysis_data <- out$analysis_data
  all_analysis_covariates <- out$all_analysis_covariates
  
  
  #this matches Table 3, Panel A (1)
  # --> St. Err. match now too
  lm_formula <- reformulate(response="sep_imp", termlabels=c("treat", "ravenscore", "eyescore", "agenew", "malenew", "married", "kids", 
                                                             "ldsize", "lesize", "dmaleshare", "tenure_yr_end", "as.factor(sectorid)"))
  summary(lm_robust(lm_formula, analysis_data, se_type = "stata", clusters = as.factor(firmid)))
  
  
  fit_ltop <- function(data, fits = NULL, pred_matrix = NULL) {
    ltop(data,
         outcome = "Y", treatment = "W",
         group_ind = "cluster_num",
         covariates = all_analysis_covariates,
         type = ML_learner,
         calibration = estimator,
         regularisation = regularisation_setting,
         stratified = TRUE,
         strat_ind = "strata",
         fits = fits, pred_matrix = pred_matrix)
  }
  
  fit <- fit_ltop(analysis_data)
  print(paste0("Treatment effect estimate: ", fit$tau_hat))
  
  out_sep_imp <- ltop_ri(fit)
  print(paste0("Randomization Inference p-value: ", out_sep_imp$ri_p_value))
  
  print("")
  
  
  # ***************************************************************************
  # ******************** WORKPLACE SATISFACTION AND OTHERS ******************** 
  # ***************************************************************************
  
  for (variable_n in c("wsatis", "merit", "deptcoop", "desnorm", "presnorm")) {
    
    print(paste0("Variable: ", variable_n))
    print(paste0("Estimator: ", estimator))
    
    out <- get_analysis_data(df, variable_n)
    analysis_data <- out$analysis_data
    all_analysis_covariates <- out$all_analysis_covariates
    
    
    #Table 6 - workplace supp.
    lm_formula <- reformulate(response=variable_n, termlabels=c("treat", "ravenscore", "eyescore", "agenew", "malenew", "married", "kids", 
                                                                "ldsize", "lesize", "dmaleshare", "tenure_yr_end", "as.factor(sectorid)"))
    m <- lm_robust(lm_formula, data=analysis_data, se_type = "stata", cluster=firmid)
    summary(m)
    #this is the sample size
    print(m$nobs)
    
    
    fit_ltop <- function(data, fits = NULL, pred_matrix = NULL) {
      ltop(data,
           outcome = "Y", treatment = "W",
           group_ind = "cluster_num",
           covariates = all_analysis_covariates,
           type = ML_learner,
           calibration = estimator,
           regularisation = regularisation_setting,
           stratified = TRUE,
           strat_ind = "strata",
           fits = fits, pred_matrix = pred_matrix)
    }
    
    fit <- fit_ltop(analysis_data)
    print(paste0("Treatment effect estimate: ", fit$tau_hat))
    
    
    assign(paste0("out_", variable_n), value=ltop_ri(fit))
    print(paste0("Randomization Inference p-value: ", get(paste0("out_", variable_n))$ri_p_value))
    print("")
  }
  
}



# **************************************************************************
# ********************** SIMPLE DIFFERENCE IN AVERAGES *********************
# **************************************************************************

get_strata_permutations <- function(n_firms, n_treated) {
  # Enumerate only assignments that preserve the treated count in each sector.
  by_sector <- map2(n_firms, n_treated, function(n, k) {
    assignments <- utils::combn(n, k, function(treated) {
      as.integer(seq_len(n) %in% treated)
    })
    # Match the original replication's order (control before treatment).
    as.data.frame(t(assignments)) %>% slice(n():1)
  })

  # Each row is a joint assignment, with firms in sector order.
  reduce(by_sector, cross_join)
}

get_diff_in_averages <- function(analysis_data, sign = 1) {
  # Each firm contributes one average, regardless of its number of employees.
  firms <- analysis_data %>%
    group_by(strata, cluster_num, W) %>%
    summarise(Y_bar = mean(Y), .groups = "drop") %>%
    arrange(strata, cluster_num)
  
  stopifnot(!anyDuplicated(firms$cluster_num), all(firms$W %in% c(0, 1)))
  sectors <- split(seq_len(nrow(firms)), firms$strata)
  n_firms <- lengths(sectors)
  n_treated <- map_dbl(sectors, ~ sum(firms$W[.x]))
  stopifnot(all(n_treated > 0 & n_treated < n_firms))
  
  # Weight each sector's treated-minus-control difference by its share of firms.
  get_tau_hat <- function(W) {
    sector_diffs <- map_dbl(sectors, function(i) {
      y <- firms$Y_bar[i]
      mean(y[W[i] == 1]) - mean(y[W[i] == 0])
    })
    weighted.mean(sector_diffs, n_firms)
  }
  
  tau_hat <- get_tau_hat(firms$W)
  assignments <- as.matrix(get_strata_permutations(n_firms, n_treated))
  ri_tau_hat <- apply(assignments, 1, get_tau_hat)
  stopifnot(is.finite(tau_hat), all(is.finite(ri_tau_hat)))
  
  # Use the same two-sided test as LTOP, including ties.
  ri_p_value <- mean(abs(ri_tau_hat) >= abs(tau_hat))
  return(list("tau_hat" = tau_hat, "ri_tau_hat" = ri_tau_hat, "ri_p_value" = ri_p_value))
}


# The two-sided test uses absolute values regardless of the outcome's sign.
dia_signs <- c(sep_imp = -1, wsatis = 1, merit = 1, deptcoop = 1, desnorm = 1, presnorm = 1)
out_dia <- imap(dia_signs, function(sign, outcome) {
  analysis_data <- get_analysis_data(df, outcome)$analysis_data
  get_diff_in_averages(analysis_data, sign = sign)
})

dia_results <- tibble(outcome = names(out_dia),
                      tau_hat = map_dbl(out_dia, "tau_hat"),
                      ri_p_value = map_dbl(out_dia, "ri_p_value"))

print("Difference-in-Averages Results:")
print(dia_results)
