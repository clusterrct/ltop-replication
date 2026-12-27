##########################################################
# Replication scrip for figures in paper
##########################################################

##########################################################
### Figure 1: Simulation with randomization distribution 
### for multiple DGP draws
##########################################################

## Clear out memory
rm(list = ls())

# Parameters
N = 1000          # individuals
G = 10            # clusters
gamma = 5         # strength of heterogeneity
R = 1000          # Simulation draws for individual assignment
S = 1000          # DGP draws


bias_i = rep(0,S)
bias_c = rep(0,S)

set.seed(123)
for(s in 1:S){
  
  # DGP model
  # -----------------------------
  # Cluster structure in X
  # -----------------------------
  cluster = rep(1:G, each = N/G)
  # Create cluster-level differences in X
  cluster_means = seq(-2, 2, length.out = G)
  X = rnorm(N, mean = rep(cluster_means, each = N/G), sd = 1)
  eps = rnorm(N)
  tau_i = 1 + gamma * X^2 # Heterogeneous treatment effects (correlated with X)
  Y0 = X + eps
  Y1 = Y0+tau_i
  true_tau = mean(tau_i)
  
  bias_ind_vec = numeric(R)
  
  for (r in 1:R) {
    
    # -----------------------------
    # 1. Individual randomization (balanced)
    # -----------------------------
    W_ind = rep(0, N)
    W_ind[sample(1:N, N/2)] = 1
    
    Y_ind = Y0 + W_ind * tau_i
    tau_hat_ind = coef(lm(Y_ind ~ X + W_ind))["W_ind"]
    
    # -----------------------------
    # Store bias
    # -----------------------------
    bias_ind_vec[r] = tau_hat_ind - true_tau
    
  }
  
  # All balanced assignments of clusters
  assignments = combn(G, G/2)
  
  n_assign = ncol(assignments)
  bias_cl_vec = numeric(n_assign)
  
  for (r in 1:n_assign) {
    
    W_cluster = rep(0, G)
    W_cluster[assignments[, r]] = 1
    
    W_cl = W_cluster[cluster]
    Y_cl = Y0 + W_cl * tau_i
    
    tau_hat_cl = coef(lm(Y_cl ~ X + W_cl))["W_cl"]
    
    bias_cl_vec[r] = tau_hat_cl - true_tau
  }
  
  # -----------------------------
  bias_i[s] = mean(bias_ind_vec)
  bias_c[s] = mean(bias_cl_vec)
  
}

###################
###################
###################

library(ggplot2)

df = data.frame(
  bias = c(bias_i, bias_c),
  design = c(
    rep("Individual", length(bias_i)),
    rep("Cluster", length(bias_c))
  )
)

ggplot(df, aes(x = bias, fill = design)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_minimal(base_size = 14) +
  labs(
    x = expression("Bias estimates for " * hat(tau)),
    y = "Density",
    fill = "Design"
  )
