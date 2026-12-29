###############################################################################
# Read saved LTOP simulation results and produce LaTeX tables for the paper.
# Run from simulations/ to generate Tables 2 and 3 and their Appendix E
# counterparts (Tables 5 and 6) from the same saved results.
#
# Requires \usepackage{booktabs,graphicx} in the preamble.
###############################################################################

library(dplyr)

results_dir <- "results"
tables_dir  <- "tables"
if (!dir.exists(tables_dir)) dir.create(tables_dir, recursive = TRUE)

# ---- Display settings ---------------------------------------------------------

# Estimators: internal name -> column header, in the desired column order
estimator_map <- c(
  DIM                 = "Difference-in-Averages",
  OLS                 = "OLS",
  LTOP_pooled         = "Pooled",
  LTOP_armwise_single = "Arm-wise Single",
  LTOP_full           = "Full Calibration",
  LTOP_uncalibrated   = "Uncalibrated"
)

# First stage shown as the main number, and the one shown in parentheses
main_fs  <- "ridge"
paren_fs <- "xgboost"

# Estimators whose value depends on the first stage -> get a parenthesised entry
paren_estimators <- c("LTOP_pooled", "LTOP_armwise_single",
                      "LTOP_full", "LTOP_uncalibrated")

nonlinearity_labels <- c(
  none      = "No nonlinearity",
  quadratic = "Quadratic nonlinearity",
  cubic     = "Cubic nonlinearity",
  log       = "Log nonlinearity"
)

heterogeneity_labels <- c(
  none      = "Constant",
  by_X      = "Linear in $X$",
  by_X_sq   = "Quadratic in $X$",
  by_X_cube = "Cubic in $X$",
  by_Z      = "Linear in $Z$"
)

fs_labels <- c(lm = "OLS", ridge = "Ridge", xgboost = "XGBoost")

# Row orders used in the robustness tables
nonlinearity_order  <- c("none", "cubic", "log")
heterogeneity_order <- c("none", "by_X", "by_X_sq", "by_X_cube")

digits     <- 3
bold_best  <- TRUE    # bold the smallest RMSE among the main estimates
bold_paren <- FALSE   # also bold the best among the parenthesised (XGBoost) numbers


###############################################################################
# 1. Load results
###############################################################################

#' Read every ltop_*.rds in `dir` and return one row per (run, estimator)
#' with all configuration / DGP parameters as columns.
load_all_results <- function(dir = results_dir, pattern = "^ltop_.*\\.rds$") {
  files <- list.files(dir, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) stop("No result files found in ", dir)

  # Older runs used the DGP default sig_x = 1 and recorded it as NULL.
  # Prefer the explicitly configured run when both versions are present.
  explicit <- sub("_sig_x-NULL_", "_sig_x-1_", basename(files), fixed = TRUE)
  files <- files[explicit == basename(files) | !explicit %in% basename(files)]
  
  dgp_defaults <- list(
    nonlinearity            = "none",
    nonlinearity_on         = "centered",
    treatment_heterogeneity = "none",
    beta_across             = 2.0,
    beta_within             = -2.0,
    sig_x                   = 1,
    sig_u                   = 1,
    sig_eps                 = 1,
    het_scale               = -0.5,
    treatment_effect        = 2.0,
    p_treat                 = 0.5
  )
  
  rows <- lapply(files, function(f) {
    sim <- readRDS(f)
    cfg <- sim$config
    
    dp <- cfg$dgp_params
    if (is.null(dp$sig_x)) dp$sig_x <- dgp_defaults$sig_x
    dp <- dp[!vapply(dp, is.function, logical(1))]
    dp <- lapply(dp, function(v) if (length(v) == 1) v else paste(v, collapse = "-"))
    
    meta <- data.frame(
      N_clusters = cfg$N_clusters,
      n_total    = cfg$n_total,
      n_dgp      = cfg$n_dgp,
      fs_type    = cfg$fs_type,
      centre     = cfg$centre,
      file       = basename(f),
      stringsAsFactors = FALSE
    )
    if (length(dp) > 0) meta <- cbind(meta, as.data.frame(dp, stringsAsFactors = FALSE))
    cbind(meta, sim$summary, row.names = NULL)
  })
  
  df <- bind_rows(rows)
  
  for (nm in names(dgp_defaults)) {
    if (!nm %in% names(df)) df[[nm]] <- dgp_defaults[[nm]]
    df[[nm]][is.na(df[[nm]])] <- dgp_defaults[[nm]]
  }
  df
}

df_all <- load_all_results()
cat("Loaded", length(unique(df_all$file)), "result files.\n")

# Keep only the two first stages we display
df_all <- df_all %>% filter(fs_type %in% c(main_fs, paren_fs))
if (!all(c(main_fs, paren_fs) %in% df_all$fs_type)) {
  stop("The paper tables require both ", main_fs, " and ", paren_fs, " results.")
}


###############################################################################
# 2. Generic LaTeX helpers
###############################################################################

fmt_num <- function(x, digits) {
  x[!is.na(x) & abs(x) < 0.5 * 10^(-digits)] <- 0
  ifelse(is.na(x), "--", formatC(x, format = "f", digits = digits))
}

sanitize_label <- function(x) {
  x <- gsub("-", "m", as.character(x))
  x <- gsub("\\.", "p", x)
  gsub("[^A-Za-z0-9]", "", x)
}

# Keep existing \input paths and labels for the paper's default sigma.
design_tag <- function(s) {
  sigma <- if (s$sig_x == 1) "" else sanitize_label(s$sig_x)
  sprintf("N%d_n%d_sigx%s", s$N_clusters, s$n_total, sigma)
}

#' Select the rows of `df` matching every key in `spec` (a one-row list).
match_rows <- function(df, spec, keys) {
  keep <- rep(TRUE, nrow(df))
  for (k in keys) {
    v <- spec[[k]]
    keep <- keep & if (is.numeric(v)) abs(df[[k]] - v) < 1e-8 else df[[k]] == v
  }
  df[keep, , drop = FALSE]
}

#' Bold the cells achieving the best value of `vals` (min RMSE, min |bias|).
bold_cells <- function(cells, vals, metric) {
  if (all(is.na(vals))) return(cells)
  crit <- if (metric == "bias") abs(vals) else vals
  best <- which(crit == min(crit, na.rm = TRUE))
  cells[best] <- paste0("\\textbf{", cells[best], "}")
  cells
}

#' Build the body lines of one panel.
#'
#' @param df        Data (already filtered to a single sig_x / N / n / ...),
#'                  containing rows for both `main_fs` and `paren_fs`.
#' @param row_spec  data.frame; one row per table row. Must contain `label`,
#'                  optionally `group`; all other columns are filter keys.
#' @param metric    "rmse" or "bias".
panel_lines <- function(df, row_spec, metric, estimators, digits,
                        bold_best, bold_paren = FALSE,
                        main_fs, paren_fs,
                        paren_estimators = character(0), relative = FALSE) {
  n_col <- length(estimators) + 1
  keys  <- setdiff(names(row_spec), c("label", "group"))
  lines <- character(0)
  current_group <- NA
  
  for (r in seq_len(nrow(row_spec))) {
    spec <- as.list(row_spec[r, , drop = FALSE])
    
    if (!is.null(spec$group) && !identical(spec$group, current_group)) {
      lines <- c(lines, sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\", n_col, spec$group))
      current_group <- spec$group
    }
    
    sub <- match_rows(df, spec, keys)
    
    get_vals <- function(fs) {
      vapply(names(estimators), function(e) {
        v <- sub[[metric]][sub$estimator == e & sub$fs_type == fs]
        if (length(v) != 1L || !is.finite(v)) {
          stop("Expected one finite ", metric, " for ", fs, " / ", e, " at ",
               paste(keys, unlist(spec[keys]), sep = "=", collapse = ", "),
               ". Check for missing or duplicate simulation results.")
        }
        v
      }, numeric(1))
    }
    vals  <- get_vals(main_fs)
    pvals <- get_vals(paren_fs)

    # Appendix E uses a ratio of mean RMSEs, computed before rounding.
    # Both learners share the same design and hence the same DiA baseline.
    if (relative && metric == "rmse") {
      dia <- vals[["DIM"]]
      if (dia <= 0 || !isTRUE(all.equal(dia, pvals[["DIM"]]))) {
        stop("Expected a common positive Difference-in-Averages RMSE at ",
             paste(keys, unlist(spec[keys]), sep = "=", collapse = ", "))
      }
      vals  <- vals / dia
      pvals <- pvals / dia
    }
    
    # Main numbers
    cells <- fmt_num(vals, digits)
    if (bold_best && metric == "rmse") cells <- bold_cells(cells, vals, metric)
    
    # Parenthesised numbers for first-stage-dependent estimators
    use_paren <- names(estimators) %in% paren_estimators & !is.na(pvals)
    if (any(use_paren)) {
      pcells <- fmt_num(pvals, digits)
      if (bold_paren && metric == "rmse") {
        pv_masked <- ifelse(use_paren, pvals, NA_real_)
        pcells <- bold_cells(pcells, pv_masked, metric)
      }
      cells[use_paren] <- paste0(cells[use_paren], " (", pcells[use_paren], ")")
    }
    
    indent <- if (!is.null(spec$group)) "\\quad " else ""
    lines <- c(lines, paste0(indent, spec$label, " & ", paste(cells, collapse = " & "), " \\\\"))
  }
  lines
}

#' Write a two-panel (RMSE / Bias) table.
write_panel_table <- function(df, row_spec, caption, label, file,
                              estimators = estimator_map,
                              digits = 3, bold_best = TRUE, bold_paren = FALSE,
                              size = "\\small", notes = NULL, relative = FALSE) {
  n_col   <- length(estimators) + 1
  colspec <- paste0("l", strrep("c", length(estimators)))
  rmse_title <- if (relative) "Relative RMSE" else "RMSE"
  
  pl <- function(metric) {
    panel_lines(df, row_spec, metric, estimators, digits,
                bold_best = bold_best, bold_paren = bold_paren,
                main_fs = main_fs, paren_fs = paren_fs,
                paren_estimators = paren_estimators, relative = relative)
  }
  
  out <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    size,
    sprintf("\\caption{%s}", caption),
    sprintf("\\label{%s}", label),
    "\\setlength{\\tabcolsep}{4pt}",
    "\\renewcommand{\\arraystretch}{1.1}",
    "\\resizebox{\\linewidth}{!}{%",
    sprintf("\\begin{tabular}{@{}%s@{}}", colspec),
    "\\toprule",
    paste0(" & ", paste(unname(estimators), collapse = " & "), " \\\\"),
    "\\midrule",
    sprintf("\\multicolumn{%d}{l}{\\textbf{Panel A: %s}} \\\\", n_col, rmse_title),
    pl("rmse"),
    "\\midrule",
    sprintf("\\multicolumn{%d}{l}{\\textbf{Panel B: Bias}} \\\\", n_col),
    pl("bias"),
    "\\bottomrule",
    "\\end{tabular}%", "}\\par"
  )
  if (!is.null(notes)) {
    out <- c(out, sprintf("\\begin{minipage}{\\linewidth}\\footnotesize\\vspace{4pt} %s \\end{minipage}", notes))
  }
  out <- c(out, "\\end{table}", "")
  
  writeLines(out, file)
  cat("Wrote", file, "\n")
  invisible(file)
}

#' Common caption suffix describing the design.
design_caption <- function(s, learners = fs_labels) {
  sprintf("$N=%d$ clusters and $n=%s$ observations. %s and %s are the first-stage learners.",
          s$N_clusters, format(s$n_total, big.mark = ","), learners[[main_fs]], learners[[paren_fs]])
}

#' Note fragment explaining the parentheses.
paren_note <- function(learners = fs_labels) paste(
  sprintf("%s estimates appear first, with %s estimates in parentheses.",
          learners[[main_fs]], learners[[paren_fs]]),
  "Difference-in-Averages and individual-level OLS use no first-stage model.",
  if (bold_best) paste("Bold marks the lowest RMSE",
                       if (bold_paren) "in each set of estimates." else "among the main estimates."))

# Keep the same rows, learners and formatting in the main text and Appendix E.
write_design_tables <- function(df, row_spec, s, caption, label, file, notes,
                                include_relative = TRUE, appendix_notes = notes) {
  write_panel_table(
    df, row_spec, caption = paste(caption, design_caption(s)),
    label = label, file = file, notes = paste(notes, paren_note()),
    digits = digits, bold_best = bold_best, bold_paren = bold_paren
  )
  if (!include_relative) return(NULL)

  relative_file <- sub("\\.tex$", "_relative.tex", file)
  learners <- fs_labels
  learners["ridge"] <- "Ridge regression"
  headers <- estimator_map
  # Leave room for the longer row labels in Table 6.
  if ("group" %in% names(row_spec)) headers["DIM"] <- "DiA"
  write_panel_table(
    df, row_spec, relative = TRUE, estimators = headers,
    caption = paste(caption, "RMSE is relative to the difference-in-averages estimator.",
                    design_caption(s, learners)),
    label = paste0(label, "_relative"), file = relative_file,
    notes = paste(appendix_notes, "Panel A divides each estimator's mean RMSE by the",
                  "difference-in-averages (DiA) mean RMSE for that row.",
                  "Panel B reports bias in the original units.", paren_note(learners)),
    digits = digits, bold_best = bold_best, bold_paren = bold_paren
  )
  relative_file
}


###############################################################################
# 3. Table set 1: benchmark (constant effect, no nonlinearity), rows = lambda
###############################################################################

df_bench <- df_all %>%
  filter(nonlinearity == "none", treatment_heterogeneity == "none")

# NB: fs_type deliberately excluded -> both first stages end up in df_s
bench_settings <- df_bench %>%
  distinct(N_clusters, n_total, sig_x, centre, nonlinearity_on) %>%
  arrange(sig_x)

bench_files <- character(0)
relative_files <- character(0)
benchmark_note <- "We compute RMSE and bias over treatment assignments and average them over simulation draws."
for (r in seq_len(nrow(bench_settings))) {
  s <- bench_settings[r, ]
  df_s <- match_rows(df_bench, as.list(s), names(s))
  
  lambdas  <- sort(unique(df_s$beta_across))
  row_spec <- data.frame(
    beta_across = lambdas,
    label       = sprintf("$\\lambda = %s$", lambdas),
    stringsAsFactors = FALSE
  )
  
  tag  <- design_tag(s)
  file <- file.path(tables_dir, paste0("tab_benchmark_", tag, ".tex"))
  
  relative_file <- write_design_tables(
    df_s, row_spec, s,
    caption = "Benchmark design with a constant treatment effect and linear outcomes.",
    label   = paste0("tab:bench_", sanitize_label(tag)),
    file    = file,
    notes   = paste("$\\lambda$ is the across-cluster slope on $Z_i$.", benchmark_note),
    # The manuscript indexes clusters by g, while the simulation code uses i.
    appendix_notes = paste("$\\lambda$ is the across-cluster slope on $Z_g$.", benchmark_note)
  )
  bench_files <- c(bench_files, file)
  relative_files <- c(relative_files, relative_file)
}


###############################################################################
# 4. Table set 2: one table per lambda, rows = nonlinearity x heterogeneity
###############################################################################

robust_settings <- df_all %>%
  distinct(N_clusters, n_total, sig_x, centre, nonlinearity_on, beta_across) %>%
  arrange(sig_x, beta_across)

make_robust_row_spec <- function(df_s) {
  nl_present  <- intersect(nonlinearity_order,  unique(df_s$nonlinearity))
  het_present <- intersect(heterogeneity_order, unique(df_s$treatment_heterogeneity))
  spec <- expand.grid(treatment_heterogeneity = het_present,
                      nonlinearity = nl_present,
                      stringsAsFactors = FALSE)[, c("nonlinearity", "treatment_heterogeneity")]
  spec$group <- unname(nonlinearity_labels[spec$nonlinearity])
  spec$label <- unname(heterogeneity_labels[spec$treatment_heterogeneity])
  spec
}

robust_files <- character(0)
for (r in seq_len(nrow(robust_settings))) {
  s <- robust_settings[r, ]
  df_s <- match_rows(df_all, as.list(s), names(s))
  
  row_spec <- make_robust_row_spec(df_s)
  
  tag  <- sprintf("lambda%s_%s", sanitize_label(s$beta_across), design_tag(s))
  file <- file.path(tables_dir, paste0("tab_robust_", tag, ".tex"))
  
  # Keep the single-row files, but omit repeats of benchmark rows in the paper.
  in_paper <- nrow(row_spec) > 1L
  relative_file <- write_design_tables(
    df_s, row_spec, s,
    caption = sprintf("Nonlinearity and treatment-effect heterogeneity, $\\lambda = %s$.",
                      s$beta_across),
    label   = paste0("tab:robust_", sanitize_label(tag)),
    file    = file,
    notes   = "Group headings give the nonlinearity in $Y(0)$. Rows describe how the treatment effect varies with $X$.",
    include_relative = in_paper
  )
  if (in_paper) {
    robust_files <- c(robust_files, file)
    relative_files <- c(relative_files, relative_file)
  }
}


###############################################################################
# 5. Master file that \input{}s everything, in order
###############################################################################

master <- c(
  "% Auto-generated by replication_package_generate_tables.r",
  "% Requires \\usepackage{booktabs,graphicx} in the preamble.",
  "% ---- Benchmark tables ----",
  sprintf("\\input{%s}", bench_files),
  "",
  "% ---- Robustness tables ----",
  if (length(robust_files)) sprintf("\\input{%s}", robust_files),
  "",
  "% ---- Appendix E: RMSE relative to Difference-in-Averages ----",
  sprintf("\\input{%s}", relative_files)
)
writeLines(master, file.path(tables_dir, "all_tables.tex"))

cat("\n*** ", length(bench_files), "benchmark +", length(robust_files),
    "robustness +", length(relative_files), "relative RMSE tables included in all_tables.tex ***\n")
