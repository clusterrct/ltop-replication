# Observed outcomes by arm, Section 7.1. Run from simulations/ or the repository root.
sim_dir <- if (file.exists("simulations/replication_package_helper_functions.r")) "simulations" else "."
suppressPackageStartupMessages(
  source(file.path(sim_dir, "replication_package_helper_functions.r"), local = TRUE)
)

seed <- 123L               # Shared by both plots
lambda <- 1                # Across-cluster slope
tau <- 2                   # Constant individual treatment effect

# Draw one balanced assignment using the same RNG as the simulation workers.
sim <- withr::with_preserve_seed({
  RNGkind("L'Ecuyer-CMRG", "Inversion")
  generate_simpsons_data_with_treatment(
    n_groups = 10, n_per_group = 1000,
    beta_across = lambda, nonlinearity = "none",
    treatment_effect = tau, treatment_heterogeneity = "none",
    assignment = "complete", p_treat = 0.5, seed = seed
  )
})
means <- prepare_cluster_data(sim)

# Figure 2(a) uses the teal, orange, purple and green from the Dark2 palette.
# Keep each cluster's color fixed across arms and extend the palette to ten.
cluster_colors <- c("#1B9E77", "#D95F02", "#7570B3", "#66A61E", "#E7298A",
                    "#E6AB02", "#1F78B4", "#A6761D", "#B2182B", "#666666")

theme_figure2 <- function() {
  theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(fill = NA, color = "black", linewidth = 0.48),
          axis.ticks = element_line(color = "black", linewidth = 0.26),
          axis.ticks.length = grid::unit(2.5, "pt"),
          axis.text = element_text(color = "black", size = 8),
          axis.title = element_text(size = 9),
          legend.position = "bottom", legend.title = element_blank(),
          legend.background = element_rect(fill = "white", color = "grey83", linewidth = 0.3),
          legend.key = element_blank(), legend.key.size = grid::unit(9, "pt"),
          legend.text = element_text(size = 10, margin = margin(l = 3, r = 4)),
          legend.margin = margin(1.5, 1, 1.5, 1),
          legend.box.spacing = grid::unit(25, "pt"),
          plot.margin = margin(6, 8, 6, 6))
}

arm_plot <- function(w) {
  individuals <- subset(sim, W_i == w)
  panel_means <- means %>%
    filter(i %in% individuals$i) %>%
    transmute(X = X_it_mean, Y = if (w == 0) Y0_i else Y1_i)
  arm_label <- if (w == 0) "Individuals (control)" else "Individuals (treated)"

  # The simulation has 1,000 individuals per cluster. Use smaller, lighter
  # points than Figure 2(a) so the within-cluster OLS lines remain visible.
  ggplot(individuals, aes(X_it, Y_it, color = factor(i))) +
    geom_point(aes(shape = "individual"), size = 0.72, alpha = 0.30) +
    geom_smooth(method = "lm", formula = y ~ x,
                se = FALSE, linewidth = 0.62, show.legend = FALSE) +
    geom_point(data = panel_means, aes(X, Y, shape = "mean"), inherit.aes = FALSE,
               color = "black", fill = "white", size = 2.05, stroke = 0.65) +
    scale_color_manual(values = cluster_colors, limits = as.character(1:10), guide = "none") +
    scale_shape_manual(values = c(individual = 16, mean = 22),
                       labels = c(arm_label, "Cluster means"),
                       guide = guide_legend(override.aes = list(
                         color = c("grey60", "black"), alpha = 1, size = c(1.5, 1.4)))) +
    scale_x_continuous(breaks = scales::breaks_width(2)) +
    scale_y_continuous(breaks = scales::breaks_width(5)) +
    coord_cartesian(xlim = range(sim$X_it), ylim = range(sim$Y_it)) +
    labs(x = expression(italic(X)[italic(gi)]), y = bquote(italic(Y)[italic(gi)](.(w)))) +
    theme_figure2()
}

p_control <- arm_plot(0)
p_treated <- arm_plot(1)
if (interactive()) {
  print(p_control)
  print(p_treated)
}

figures_dir <- file.path(sim_dir, "figures")
if (!dir.exists(figures_dir)) dir.create(figures_dir)
ggsave("lambda1_control.png", p_control, path = figures_dir,
       width = 5, height = 4.2, dpi = 300, bg = "white")
ggsave("lambda1_treated.png", p_treated, path = figures_dir,
       width = 5, height = 4.2, dpi = 300, bg = "white")
