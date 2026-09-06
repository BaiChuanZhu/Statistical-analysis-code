# ==============================================================================
# Figure 3F-G | Habitat diagnostic analyses
# ==============================================================================
# Models:
#   Pooled:            Retention ~ Predictor
#   Habitat-adjusted: Retention ~ Habitat + Predictor
#   Habitat-specific: Retention ~ Predictor, fitted separately by habitat
#   Interaction:       Retention ~ Habitat * Predictor
#
# Inference:
#   Estimates, SEs, 95% CIs and P values use classical OLS inference,
#   consistent with the original 3F&G.R analysis.
#   R2 and Delta R2 are descriptive OLS effect sizes.
# ==============================================================================

library(dplyr)
library(ggplot2)

habitat_levels <- c("Intertidal", "Subtidal")
habitat_colors <- c("Intertidal" = "#E64B35FF", "Subtidal" = "#4DBBD5FF")


# ==============================================================================
# 1. Import and validate data
# ==============================================================================

read_auto <- function(file) {
  if (!file.exists(file)) stop("Input file not found: ", file)
  first_line <- readLines(file, n = 1, warn = FALSE)
  sep <- if (grepl("\t", first_line, fixed = TRUE)) "\t" else ","
  read.csv(file, sep = sep, check.names = FALSE, stringsAsFactors = FALSE)
}

require_columns <- function(data, columns, file) {
  missing <- setdiff(columns, names(data))
  if (length(missing) > 0) {
    stop(file, " is missing: ", paste(missing, collapse = ", "))
  }
}

fvfm_raw <- read_auto("Figure_1E_change_rates.csv")
micro_raw <- read_auto("SourceData_2HJ_per_sample.csv")

require_columns(
  fvfm_raw,
  c("BaseGroup", "ColonyID", "ChangeRate"),
  "Figure_1E_change_rates.csv"
)
require_columns(
  micro_raw,
  c("Sample", "Habitat", "Global_FRI", "Generalist_Richness"),
  "SourceData_2HJ_per_sample.csv"
)

fvfm <- fvfm_raw %>%
  transmute(
    Sample = paste0(BaseGroup, ColonyID),
    # ChangeRate = (Heat - Control) / Control * 100
    Retention = 100 + suppressWarnings(as.numeric(ChangeRate))
  )

micro <- micro_raw %>%
  transmute(
    Sample,
    Habitat,
    Global_FRI = suppressWarnings(as.numeric(Global_FRI)),
    Generalist_Richness = suppressWarnings(as.numeric(Generalist_Richness))
  )

if (anyDuplicated(fvfm$Sample)) stop("Duplicated sample IDs in Fv/Fm data.")
if (anyDuplicated(micro$Sample)) stop("Duplicated sample IDs in microbiome data.")

missing_fvfm <- anti_join(micro, fvfm, by = "Sample")
if (nrow(missing_fvfm) > 0) {
  stop(
    "Microbiome samples without matching Fv/Fm data: ",
    paste(missing_fvfm$Sample, collapse = ", ")
  )
}

dat <- inner_join(micro, fvfm, by = "Sample") %>%
  mutate(Habitat = factor(Habitat, levels = habitat_levels))

analysis_vars <- c(
  "Sample", "Habitat", "Global_FRI", "Generalist_Richness", "Retention"
)

if (nrow(dat) != 57) stop("Expected 57 matched samples; found ", nrow(dat), ".")
if (sum(dat$Habitat == "Intertidal", na.rm = TRUE) != 27 ||
    sum(dat$Habitat == "Subtidal", na.rm = TRUE) != 30) {
  stop("Expected Intertidal = 27 and Subtidal = 30.")
}
if (anyNA(dat[, analysis_vars])) {
  stop("Missing, invalid-habitat, or non-numeric values detected.")
}
if (any(!is.finite(as.matrix(dat[, c(
  "Global_FRI", "Generalist_Richness", "Retention"
)])))) {
  stop("Non-finite numeric values detected.")
}

write.csv(dat, "SourceData_3F_3G_regression.csv", row.names = FALSE, na = "")


# ==============================================================================
# 2. Classical OLS inference
# ==============================================================================

ols_term <- function(model, term, conf_level = 0.95) {
  if (!(term %in% names(coef(model)))) {
    stop("Term not found in model: ", term)
  }

  coefficient_table <- summary(model)$coefficients
  confidence_interval <- confint(model, parm = term, level = conf_level)

  tibble(
    Estimate = unname(coefficient_table[term, "Estimate"]),
    SE = unname(coefficient_table[term, "Std. Error"]),
    CI_low = unname(confidence_interval[1]),
    CI_high = unname(confidence_interval[2]),
    P_value = unname(coefficient_table[term, "Pr(>|t|)"])
  )
}

result_row <- function(model, term, model_name, formula_text, comparison,
                       tested_effect, delta_r2 = NA_real_,
                       delta_reference = NA_character_) {
  inference <- ols_term(model, term)

  tibble(
    Regression_model = model_name,
    Model_formula = formula_text,
    Data_subset_or_comparison = comparison,
    Tested_effect = tested_effect,
    N = nobs(model),
    Estimate = inference$Estimate,
    SE = inference$SE,
    CI_low = inference$CI_low,
    CI_high = inference$CI_high,
    Model_R2 = summary(model)$r.squared,
    Delta_R2 = delta_r2,
    Delta_R2_reference = delta_reference,
    P_value = inference$P_value
  )
}


# ==============================================================================
# 3. Fit the five diagnostic regressions for one predictor
# ==============================================================================

run_diagnostic <- function(data, predictor, predictor_label) {
  f_pooled <- reformulate(predictor, response = "Retention")
  f_adjusted <- reformulate(c("Habitat", predictor), response = "Retention")
  f_interaction <- as.formula(paste("Retention ~ Habitat *", predictor))

  m_habitat <- lm(Retention ~ Habitat, data = data)
  m_pooled <- lm(f_pooled, data = data)
  m_adjusted <- lm(f_adjusted, data = data)
  m_intertidal <- lm(
    f_pooled,
    data = filter(data, Habitat == "Intertidal")
  )
  m_subtidal <- lm(
    f_pooled,
    data = filter(data, Habitat == "Subtidal")
  )
  m_interaction <- lm(f_interaction, data = data)

  interaction_term <- names(coef(m_interaction))[
    grepl(":", names(coef(m_interaction)), fixed = TRUE)
  ]
  if (length(interaction_term) != 1) {
    stop("Could not uniquely identify the interaction term for ", predictor, ".")
  }

  r2_habitat <- summary(m_habitat)$r.squared
  r2_adjusted <- summary(m_adjusted)$r.squared
  r2_interaction <- summary(m_interaction)$r.squared

  table <- bind_rows(
    result_row(
      m_pooled, predictor,
      "Pooled (unadjusted)", paste("Retention ~", predictor),
      "All samples", paste0(predictor_label, " slope")
    ),
    result_row(
      m_adjusted, predictor,
      "Habitat-adjusted", paste("Retention ~ Habitat +", predictor),
      "All samples; common slope adjusted for habitat intercept",
      paste0(predictor_label, " slope after habitat adjustment"),
      r2_adjusted - r2_habitat,
      "R2(adjusted model) - R2(Habitat-only model)"
    ),
    result_row(
      m_intertidal, predictor,
      "Habitat-specific", paste("Retention ~", predictor),
      "Intertidal samples", paste0(predictor_label, " slope within Intertidal")
    ),
    result_row(
      m_subtidal, predictor,
      "Habitat-specific", paste("Retention ~", predictor),
      "Subtidal samples", paste0(predictor_label, " slope within Subtidal")
    ),
    result_row(
      m_interaction, interaction_term,
      "Habitat interaction", paste("Retention ~ Habitat *", predictor),
      "Subtidal slope minus Intertidal slope",
      "Difference between habitat-specific slopes",
      r2_interaction - r2_adjusted,
      "R2(interaction model) - R2(additive model)"
    )
  )

  list(
    table = table,
    pooled_model = m_pooled,
    adjusted_model = m_adjusted,
    interaction_model = m_interaction,
    habitat_only_r2 = r2_habitat
  )
}

fri_result <- run_diagnostic(dat, "Global_FRI", "Whole-community FRI")
generalist_result <- run_diagnostic(
  dat,
  "Generalist_Richness",
  "Generalist richness"
)

# Keep statistical columns numeric; format only in the manuscript table.
write.csv(
  fri_result$table,
  "FRI_Habitat_Diagnostic.csv",
  row.names = FALSE,
  na = ""
)
write.csv(
  generalist_result$table,
  "Generalist_Habitat_Diagnostic.csv",
  row.names = FALSE,
  na = ""
)


# ==============================================================================
# 4. OLS confidence bands and pooled plots
# ==============================================================================

predict_ols <- function(model, predictor, observed_x, conf_level = 0.95) {
  new_data <- data.frame(
    x = seq(min(observed_x), max(observed_x), length.out = 200)
  )
  names(new_data) <- predictor

  prediction <- predict(
    model,
    newdata = new_data,
    interval = "confidence",
    level = conf_level
  )

  new_data %>%
    mutate(
      fit = prediction[, "fit"],
      lower = prediction[, "lwr"],
      upper = prediction[, "upr"]
    )
}

plot_label <- function(r2, p) {
  if (p < 0.001) {
    sprintf("italic(R)^2 == %.2f * ',' ~~ italic(P) < 0.001", r2)
  } else {
    sprintf("italic(R)^2 == %.2f * ',' ~~ italic(P) == %.3f", r2, p)
  }
}

plot_pooled <- function(data, predictor, x_label, result) {
  model <- result$pooled_model
  prediction <- predict_ols(model, predictor, data[[predictor]])
  pooled_p <- ols_term(model, predictor)$P_value
  label <- plot_label(summary(model)$r.squared, pooled_p)

  ggplot(data, aes(x = .data[[predictor]], y = Retention)) +
    geom_ribbon(
      data = prediction,
      aes(x = .data[[predictor]], ymin = lower, ymax = upper),
      inherit.aes = FALSE,
      fill = "grey85",
      alpha = 0.50
    ) +
    geom_line(
      data = prediction,
      aes(x = .data[[predictor]], y = fit),
      inherit.aes = FALSE,
      color = "black",
      linewidth = 1
    ) +
    geom_point(
      aes(fill = Habitat),
      shape = 21,
      size = 3.5,
      stroke = 0.4,
      alpha = 0.85
    ) +
    annotate(
      "text",
      x = min(data[[predictor]]),
      y = max(data$Retention),
      label = label,
      parse = TRUE,
      hjust = 0,
      vjust = 1,
      size = 3.8
    ) +
    scale_fill_manual(values = habitat_colors, drop = FALSE) +
    labs(x = x_label, y = "Fv/Fm retention rate (%)") +
    theme_classic(base_size = 10, base_family = "Arial") +
    theme(
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      axis.line = element_line(linewidth = 0.75),
      axis.ticks = element_line(linewidth = 0.75),
      legend.position = "top",
      legend.title = element_blank()
    )
}

p_3f <- plot_pooled(
  dat,
  "Global_FRI",
  "Whole-community FRI",
  fri_result
)
p_3g <- plot_pooled(
  dat,
  "Generalist_Richness",
  "Richness of generalist genera",
  generalist_result
)

ggsave(
  "Figure_3F_FRI_vs_retention.pdf",
  p_3f,
  width = 6,
  height = 4.5,
  device = grDevices::cairo_pdf
)
ggsave(
  "Figure_3G_generalist_vs_retention.pdf",
  p_3g,
  width = 6,
  height = 4.5,
  device = grDevices::cairo_pdf
)


# ==============================================================================
# 5. Console summary
# ==============================================================================

cat("\nFigure 3F | Whole-community FRI\n")
print(fri_result$table, n = Inf, width = Inf)

cat("\nFigure 3G | Generalist richness\n")
print(generalist_result$table, n = Inf, width = Inf)

cat(
  "\nInference: Estimate, SE, 95% CI and P use classical OLS inference.\n",
  "Effect size: Model R2 is ordinary R2; Delta R2 is the stated R2 difference.\n",
  "The P value tests the corresponding coefficient, not Delta R2 itself.\n",
  sep = ""
)

print(p_3f)
print(p_3g)
