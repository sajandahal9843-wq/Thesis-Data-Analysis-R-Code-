library(tidyverse)
library(janitor)
library(car)
library(agricolae)
library(MASS)
library(vegan)
library(Hmisc)

# 1. IMPORT & CLEAN DATA
df <- read.csv(
  "C:/Users/user/OneDrive/Desktop/Thesis/data.csv",
  na.strings = c("", "NA", "N/A", "ND")
) |>
  clean_names() |>
  distinct() |>
  remove_empty("rows") |>
  mutate(
    land_type = factor(
      str_squish(as.character(land_type)),
      levels = c("Forest", "Peri-Urban", "Grassland")
    ),
    across(c(p_h, clay, om, n, p2o5_kg_ha, k_kg_ha, s, k_day_1, mr_g, mr_r), as.numeric)
  ) |>
  rename(
    ph   = p_h,
    p2o5 = p2o5_kg_ha,
    k_soil = k_kg_ha,
    k    = k_day_1
  )

glimpse(df)

# 2. START LOG CAPTURE
log_path <- "C:/Users/user/OneDrive/Desktop/Thesis/analysis_final_log.txt"
sink(log_path, split = TRUE)

cat("=== DATASET OVERVIEW ===\n")
print(table(df$land_type))

# 3. SUMMARY STATISTICS BY LAND USE
all_vars <- c("ph", "clay", "om", "n", "p2o5", "k_soil", "mr_g", "mr_r", "s", "k")

summary_stats <- df |>
  group_by(land_type) |>
  summarise(
    across(
      all_of(all_vars),
      list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE)),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

cat("\n=== SUMMARY STATISTICS ===\n")
print(summary_stats, width = Inf)

# 4. SHAPIRO-WILK NORMALITY TESTS
overall_norm <- map_dfr(all_vars, \(v) {
  sw <- shapiro.test(df[[v]])
  tibble(variable = v, W = round(sw$statistic, 4), p_value = round(sw$p.value, 4))
})

cat("\n--- OVERALL DATASET NORMALITY (N = 30) ---\n")
print(as.data.frame(overall_norm), row.names = FALSE)

group_norm <- map_dfr(all_vars, \(v) {
  p_vals <- df |>
    group_by(land_type) |>
    summarise(p = shapiro.test(.data[[v]])$p.value, .groups = "drop") |>
    pull(p)
  tibble(variable = v, range_fmt = sprintf("%.4f - %.4f", min(p_vals), max(p_vals)))
})

cat("\n--- WITHIN-GROUP NORMALITY RANGE (n = 10) ---\n")
print(as.data.frame(group_norm), row.names = FALSE)

# 5. ONE-WAY ANOVA & TUKEY HSD
anova_vars <- c("ph", "clay", "om", "n", "p2o5", "k_soil", "mr_g", "mr_r", "s", "k")

for (v in anova_vars) {
  digits   <- if_else(v %in% c("mr_g", "mr_r", "s", "k"), 5L, 3L)
  p_digits <- if_else(v %in% c("mr_g", "mr_r", "s", "k"), 6L, 4L)
  
  fit <- aov(reformulate("land_type", response = v), data = df)
  tukey_groups <- HSD.test(fit, "land_type", group = TRUE)$groups |>
    rownames_to_column("land_type") |>
    dplyr::select(land_type, letter = groups)
  
  aov_tab <- summary(fit)[[1]]
  stats_tbl <- df |>
    group_by(land_type) |>
    summarise(mean = mean(.data[[v]], na.rm = TRUE), sd = sd(.data[[v]], na.rm = TRUE), .groups = "drop") |>
    left_join(tukey_groups, by = "land_type") |>
    mutate(formatted = sprintf(paste0("%.", digits, "f \u00b1 %.", digits, "f (%s)"), mean, sd, letter))
  
  cat(sprintf("\n=== %s | F(%d, %d) = %.3f | p = %s ===\n",
              v, aov_tab$Df[1], aov_tab$Df[2], aov_tab$`F value`[1],
              formatC(aov_tab$`Pr(>F)`[1], format = "f", digits = p_digits)))
  print(as.data.frame(dplyr::select(stats_tbl, land_type, formatted)), row.names = FALSE)
}

# 6. PEARSON CORRELATIONS
soil_vars <- c("om", "n", "k_soil", "ph", "p2o5", "clay")
cor_res <- rcorr(as.matrix(df[, c("k", "s", soil_vars)]), type = "pearson")

pearson_summary <- tibble(
  variable = soil_vars,
  r_k = cor_res$r["k", soil_vars],
  p_k = cor_res$P["k", soil_vars],
  r_s = cor_res$r["s", soil_vars],
  p_s = cor_res$P["s", soil_vars]
)

cat("\n=== PEARSON CORRELATIONS ===\n")
print(as.data.frame(pearson_summary), row.names = FALSE)

# 7. STEPWISE OLS REGRESSION + VIF + RESIDUAL NORMALITY
for (resp in c("k", "s")) {
  full_mod <- lm(reformulate(soil_vars, response = resp), data = df)
  step_mod <- stepAIC(full_mod, direction = "both", trace = FALSE)
  s <- summary(step_mod)
  retained <- attr(terms(step_mod), "term.labels")
  
  cat(sprintf("\n=== STEPWISE OLS MODEL: %s ===\n", resp))
  cat("Retained predictors:", paste(retained, collapse = ", "), "\n")
  cat(sprintf("R2 = %.4f | Adj R2 = %.4f | F(%d, %d) = %.2f | p = %.6e\n",
              s$r.squared, s$adj.r.squared, s$fstatistic[2], s$fstatistic[3], s$fstatistic[1],
              pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE)))
  print(round(s$coefficients, 6))
  
  if (length(retained) >= 2) {
    cat("VIF:\n")
    print(vif(step_mod))
  }
  cat("Shapiro-Wilk residuals:\n")
  print(shapiro.test(residuals(step_mod)))
}

# 8. REDUNDANCY ANALYSIS (RDA)
Y_std <- decostand(df[, c("k", "s")], method = "standardize")
X <- df[, soil_vars]
rda_model <- rda(Y_std ~ om + n + k_soil + ph + p2o5 + clay, data = X)

cat(sprintf("\n=== RDA CONSTRAINED VARIANCE: %.2f%% ===\n",
            100 * rda_model$CCA$tot.chi / rda_model$tot.chi))

set.seed(123)
cat("\n--- Overall RDA ---\n")
print(anova(rda_model, permutations = 9999))

cat("\n--- RDA Axis Tests ---\n")
print(anova(rda_model, by = "axis", permutations = 9999))

cat("\n--- RDA Sequential Tests (by = 'term') ---\n")
print(anova(rda_model, by = "term", permutations = 9999))

cat("\n--- RDA Marginal Tests (by = 'margin') ---\n")
print(anova(rda_model, by = "margin", permutations = 9999))

# 9. STOP LOG CAPTURE
sink()
