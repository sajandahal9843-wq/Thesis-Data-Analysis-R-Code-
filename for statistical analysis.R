# ==============================================================================
# FINAL REPRODUCIBLE THESIS STATISTICAL ANALYSIS SCRIPT (R)
# ==============================================================================

run_analysis <- function(
  data_path = "C:/Users/user/OneDrive/Desktop/Thesis/data.csv",
  log_path  = "C:/Users/user/OneDrive/Desktop/Thesis/analysis_final_log.txt",
  n_perm    = 9999,
  seed      = 123
) {
  # 1. LOAD REQUIRED PACKAGES
  pkgs <- c("dplyr", "car", "agricolae", "MASS", "vegan", "Hmisc", "tibble")
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop("Missing required R packages: ", paste(missing_pkgs, collapse = ", "))
  }

  suppressPackageStartupMessages({
    library(dplyr)
    library(car)
    library(agricolae)
    library(MASS)
    library(vegan)
    library(Hmisc)
    library(tibble)
  })

  # 2. DATA IMPORT, VALIDATION & CLEANING
  if (dir.exists(data_path)) {
    stop("data_path points to a folder, not a CSV file: ", data_path)
  }
  if (!file.exists(data_path)) {
    stop("CSV file does not exist (check OneDrive sync/path): ", data_path)
  }

  df <- utils::read.csv(data_path, stringsAsFactors = FALSE, check.names = TRUE)
  colnames(df) <- make.names(colnames(df))

  land_levels <- c("Forest", "Peri-Urban", "Grassland")

  required_raw <- c(
    "Land.Type", "pH", "Clay....", "OM....", "N....",
    "P2O5.kg.ha.", "K..kg.ha.", "S", "k..day.1.", "Mr.g", "Mr.r"
  )
  missing_raw <- setdiff(required_raw, colnames(df))
  if (length(missing_raw) > 0) {
    stop("Missing expected CSV columns: ", paste(missing_raw, collapse = ", "))
  }

  df <- df %>%
    mutate(
      Land_Type = factor(trimws(as.character(Land.Type)), levels = land_levels),
      pH        = suppressWarnings(as.numeric(pH)),
      Clay      = suppressWarnings(as.numeric(Clay....)),
      OM        = suppressWarnings(as.numeric(OM....)),
      N         = suppressWarnings(as.numeric(N....)),
      P2O5      = suppressWarnings(as.numeric(P2O5.kg.ha.)),
      K         = suppressWarnings(as.numeric(K..kg.ha.)),
      S         = suppressWarnings(as.numeric(S)),
      k         = suppressWarnings(as.numeric(k..day.1.)),
      Mr_g      = suppressWarnings(as.numeric(Mr.g)),
      Mr_r      = suppressWarnings(as.numeric(Mr.r))
    )

  required_cols <- c("Land_Type", "pH", "Clay", "OM", "N", "P2O5", "K", "S", "k", "Mr_g", "Mr_r")
  if (nrow(df) != 30) {
    stop("Expected 30 rows, got ", nrow(df))
  }
  if (anyNA(df[, required_cols])) {
    bad_cols <- required_cols[vapply(df[, required_cols], function(x) anyNA(x), logical(1))]
    stop("NA/non-numeric values found in columns: ", paste(bad_cols, collapse = ", "))
  }

  log_dir <- dirname(log_path)
  if (!dir.exists(log_dir)) {
    dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  }

  # Start console log capture (guaranteed cleanup on exit or error)
  sink_started <- FALSE
  sink(log_path, split = TRUE)
  sink_started <- TRUE
  on.exit({
    if (sink_started) {
      while (sink.number() > 0) sink()
    }
  }, add = TRUE)

  cat("=================================================================\n")
  cat(" FINAL THESIS STATISTICAL LOG\n")
  cat(" Data file: ", data_path, "\n")
  cat(" Log file:  ", log_path, "\n")
  cat(" Timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
  cat(" Rows (N):  ", nrow(df), " | Group counts:\n")
  print(table(df$Land_Type))
  cat("=================================================================\n\n")

  # 3. SUMMARY STATISTICS BY LAND USE
  all_vars <- c("pH", "Clay", "OM", "N", "P2O5", "K", "Mr_g", "Mr_r", "S", "k")

  summary_stats <- df %>%
    group_by(Land_Type) %>%
    summarise(
      across(
        all_of(all_vars),
        list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE)),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )
  cat("=== SUMMARY STATISTICS ===\n")
  print(summary_stats, width = Inf)

  # 4. SHAPIRO-WILK NORMALITY TESTS
  overall_norm <- bind_rows(lapply(all_vars, function(v) {
    sw <- stats::shapiro.test(df[[v]])
    tibble(Variable = v, W = round(unname(sw$statistic), 4), p_value = round(sw$p.value, 4))
  }))
  cat("\n--- OVERALL DATASET NORMALITY (N = 30) ---\n")
  print(overall_norm, row.names = FALSE)

  group_norm <- bind_rows(lapply(all_vars, function(v) {
    p_vals <- df %>%
      group_by(Land_Type) %>%
      summarise(p = stats::shapiro.test(.data[[v]])$p.value, .groups = "drop") %>%
      pull(p)
    tibble(Variable = v, Range_Fmt = sprintf("%.4f - %.4f", min(p_vals), max(p_vals)))
  }))
  cat("\n--- WITHIN-GROUP NORMALITY RANGE (n = 10) ---\n")
  print(group_norm, row.names = FALSE)

  # 5. ONE-WAY ANOVA & TUKEY HSD
  run_anova_table <- function(data, vars, digits = 3, p_digits = 4) {
    for (v in vars) {
      fit <- stats::aov(stats::reformulate("Land_Type", response = v), data = data)
      tukey_res <- agricolae::HSD.test(fit, "Land_Type", group = TRUE)

      groups <- tukey_res$groups %>%
        rownames_to_column("Land_Type") %>%
        dplyr::select(Land_Type, Letter = groups)

      aov_tab <- summary(fit)[[1]]
      df1 <- aov_tab$Df[1]
      df2 <- aov_tab$Df[2]
      f_val <- aov_tab$`F value`[1]
      p_val <- aov_tab$`Pr(>F)`[1]

      fmt_str <- paste0("%.", digits, "f \u00b1 %.", digits, "f (%s)")
      stats_tbl <- data %>%
        group_by(Land_Type) %>%
        summarise(
          Mean = mean(.data[[v]], na.rm = TRUE),
          SD   = sd(.data[[v]], na.rm = TRUE),
          .groups = "drop"
        ) %>%
        left_join(groups, by = "Land_Type") %>%
        mutate(Formatted = sprintf(fmt_str, Mean, SD, Letter))

      cat(sprintf("\n=== %s | F(%d, %d) = %.3f | p = %s ===\n",
                  v, df1, df2, f_val, formatC(p_val, format = "f", digits = p_digits)))
      print(as.data.frame(dplyr::select(stats_tbl, Land_Type, Formatted)), row.names = FALSE)
    }
  }

  run_anova_table(df, c("pH", "Clay", "OM", "N", "P2O5", "K"), digits = 3, p_digits = 4)
  run_anova_table(df, c("Mr_g", "Mr_r", "S", "k"), digits = 5, p_digits = 6)

  # 6. PEARSON CORRELATIONS
  soil_vars <- c("OM", "N", "K", "pH", "P2O5", "Clay")
  cor_results <- Hmisc::rcorr(as.matrix(df[, c("k", "S", soil_vars)]), type = "pearson")

  pearson_summary <- tibble(
    Variable = soil_vars,
    r_k = cor_results$r["k", soil_vars],
    p_k = cor_results$P["k", soil_vars],
    r_S = cor_results$r["S", soil_vars],
    p_S = cor_results$P["S", soil_vars]
  )
  cat("\n=== PEARSON CORRELATIONS ===\n")
  print(as.data.frame(pearson_summary), row.names = FALSE)

  # 7. STEPWISE OLS REGRESSION + VIF + RESIDUAL NORMALITY
  fit_and_report_ols <- function(data, response, label) {
    full_mod <- stats::lm(stats::reformulate(soil_vars, response = response), data = data)
    step_mod <- MASS::stepAIC(full_mod, direction = "both", trace = FALSE)
    s <- summary(step_mod)
    retained <- attr(stats::terms(step_mod), "term.labels")

    cat(sprintf("\n=== %s ===\n", label))
    cat("Retained predictors: ", paste(retained, collapse = ", "), "\n")
    cat(sprintf("R2 = %.4f | Adj R2 = %.4f | F(%d, %d) = %.2f | p = %.6e\n",
                s$r.squared, s$adj.r.squared,
                s$fstatistic[2], s$fstatistic[3], s$fstatistic[1],
                stats::pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE)))
    print(round(s$coefficients, 6))

    if (length(retained) >= 2) {
      cat("VIF:\n")
      print(car::vif(step_mod))
    }

    cat("Shapiro-Wilk residuals:\n")
    print(stats::shapiro.test(stats::residuals(step_mod)))
    invisible(step_mod)
  }

  step_k <- fit_and_report_ols(df, "k", "MODEL 1: k")
  step_S <- fit_and_report_ols(df, "S", "MODEL 2: S")

  # 8. RDA (OVERALL, AXIS, SEQUENTIAL, AND MARGINAL TESTS)
  Y_std <- vegan::decostand(df[, c("k", "S")], method = "standardize")
  X <- df[, soil_vars]
  rda_model <- vegan::rda(Y_std ~ OM + N + K + pH + P2O5 + Clay, data = X)

  cat(sprintf("\nRDA constrained variance: %.2f%%\n",
              100 * rda_model$CCA$tot.chi / rda_model$tot.chi))

  set.seed(seed)

  cat("\n--- Overall RDA ---\n")
  print(stats::anova(rda_model, permutations = n_perm))

  cat("\n--- RDA Axis Tests ---\n")
  print(stats::anova(rda_model, by = "axis", permutations = n_perm))

  cat("\n--- RDA Sequential Tests (by = 'term') ---\n")
  print(stats::anova(rda_model, by = "term", permutations = n_perm))

  cat("\n--- RDA Marginal Tests (by = 'margin') ---\n")
  print(stats::anova(rda_model, by = "margin", permutations = n_perm))

  cat("\n--- SESSION INFO ---\n")
  print(sessionInfo())

  invisible(list(
    summary_stats   = summary_stats,
    overall_norm    = overall_norm,
    group_norm      = group_norm,
    pearson_summary = pearson_summary,
    step_k          = step_k,
    step_S          = step_S,
    rda_model       = rda_model
  ))
}

if (sys.nframe() == 0L) {
  res <- run_analysis()
}
