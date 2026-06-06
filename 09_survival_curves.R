# =============================================================================
# TASTE Generalizability Analysis — 08_survival_curves.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Project:
#   Extending inferences from a randomized trial to its nested population:
#   a methodological illustration of coronary thrombus aspiration
#
# Purpose:
#   Generates standardized survival curves for all four estimands using
#   g-formula standardization with discrete-time survival models (weekly
#   intervals, natural splines for time). Bootstrap confidence intervals
#   computed with 1000 replicates per curve.
#
#   Analyses:
#     1. ITT — Trial population
#     2. ITT — Target population
#     3. PP  — Trial population
#     4. PP  — Target population
#
#   Output: PNG figures (individual and combined) and saved results object.
#
# Input:
#   target_population   — prepared dataset from 05_cr_preparation.R
#
# Output:
#   Survival_Curves_*.png           — individual curve figures
#   Combined_Figure_ITT_*.png       — combined ITT figure
#   Combined_Figure_PP_*.png        — combined PP figure
#   survival_curves_all_results.rds — saved results object
#
# Dependencies:
#   01_functions.R
#
# Called by: 00_master.R
# =============================================================================

setwd("W:/C6_Berglund/abosi/TASTE Generalizability/outputs/")

# =============================================================================
# STEP 1: Load Data
# =============================================================================

cat("\n=== Survival Curves Analysis ===\n")
cat("Loading data...\n")

target_population <- readRDS("W:/C6_Berglund/abosi/TASTE Generalizability/outputs/target_population.rds")

# Verify key variables
stopifnot("death_within_1yr_num" %in% names(target_population))
stopifnot("treat_indicator_ITT"  %in% names(target_population))
stopifnot("survival.time"        %in% names(target_population))
stopifnot("treat.assigned"       %in% names(target_population))
stopifnot("treat.received"       %in% names(target_population))

covariates <- c(
  "age", "sex", "diabetes", "BMI.cat", "smoking.status", "hyperlipidemia",
  "hypertension", "previous.MI", "previous.CABG", "previous.PCI",
  "angiography.finding", "killip", "lab.complication", "thrombolysis",
  "warfarine", "aspirine", "clopidogrel", "prasugrel", "heparine",
  "bivalirudin", "low.heparine", "glycoprotein.inhibitors",
  "birthcountry_cat", "migration_3ybefore", "region", "degurba_code",
  "moved_year_before", "family_position", "separation_widow_3y",
  "education_area", "education_length", "occupational_status",
  "unemployed_3ybefore", "income_disposable_q5"
)

cat("Data loaded.\n")

# =============================================================================
# STEP 2: Create Weekly Long Format Data
# =============================================================================

cat("Creating weekly long format data...\n")

long_data_weekly <- create_long_data_weekly(target_population)

long_data_trial  <- long_data_weekly %>% filter(enrol == "Randomised")
long_data_target <- long_data_weekly

cat("Long format data created.\n")

# =============================================================================
# STEP 3: Define Model Formulas
# =============================================================================

formula_ITT <- as.formula(paste(
  "event ~ ns(time_period, df = 3) +",
  paste(covariates, collapse = " + ")
))

formula_PP <- as.formula(paste(
  "event ~ ns(time_period, df = 3) + treat_indicator_ITT +",
  paste(covariates, collapse = " + ")
))

# =============================================================================
# STEP 4: Fit Outcome Models
# =============================================================================

cat("\nFitting outcome models...\n")

model_ITT_trial_Z1 <- glm(formula_ITT,
                          data   = long_data_trial %>% filter(treat.assigned == "Intervention"),
                          family = binomial())

model_ITT_trial_Z0 <- glm(formula_ITT,
                          data   = long_data_trial %>% filter(treat.assigned == "Control"),
                          family = binomial())

model_PP_trial_A1  <- glm(formula_PP,
                          data   = long_data_trial %>% filter(treat.received == "Intervention"),
                          family = binomial())

model_PP_trial_A0  <- glm(formula_PP,
                          data   = long_data_trial %>% filter(treat.received == "Control"),
                          family = binomial())

cat("Models fitted.\n")

# =============================================================================
# STEP 5: Plotting Function
# =============================================================================

create_survival_plot <- function(cuminc_curves, at_risk_data, filename,
                                 title_suffix = "") {
  
  all_values <- c(cuminc_curves$control$mean_cuminc,
                  cuminc_curves$treated$mean_cuminc)
  
  if ("ci_lower" %in% names(cuminc_curves$control)) {
    all_values <- c(all_values,
                    cuminc_curves$control$ci_lower, cuminc_curves$control$ci_upper,
                    cuminc_curves$treated$ci_lower, cuminc_curves$treated$ci_upper)
  }
  
  y_max    <- max(all_values, na.rm = TRUE)
  y_limits <- c(0, min(1, y_max * 1.1))
  colors   <- c("Control" = "#FF0000", "Intervention" = "#0000FF")
  
  png(filename, width = 12, height = 10, units = "in", res = 300)
  par(mar = c(10, 10, 4, 2))
  
  control_data <- cuminc_curves$control %>% mutate(time_months = time_years * 12)
  treated_data <- cuminc_curves$treated %>% mutate(time_months = time_years * 12)
  
  plot(control_data$time_months, control_data$mean_cuminc,
       type = "s", lwd = 3, col = colors["Control"], lty = 1,
       xlim = c(0, 12), ylim = y_limits,
       xlab = "", ylab = "Cumulative Incidence",
       main = paste0("Standardized Survival Curves", title_suffix),
       cex.main = 1.5, cex.lab = 1.3, bty = "n", xaxt = "n")
  
  axis(1, at = 0:12, labels = 0:12, cex.axis = 1.0)
  
  if ("ci_lower" %in% names(control_data)) {
    lines(control_data$time_months, control_data$ci_lower,
          type = "s", lwd = 2, col = colors["Control"], lty = 3)
    lines(control_data$time_months, control_data$ci_upper,
          type = "s", lwd = 2, col = colors["Control"], lty = 3)
  }
  
  lines(treated_data$time_months, treated_data$mean_cuminc,
        type = "s", lwd = 3, col = colors["Intervention"], lty = 2)
  
  if ("ci_lower" %in% names(treated_data)) {
    lines(treated_data$time_months, treated_data$ci_lower,
          type = "s", lwd = 2, col = colors["Intervention"], lty = 3)
    lines(treated_data$time_months, treated_data$ci_upper,
          type = "s", lwd = 2, col = colors["Intervention"], lty = 3)
  }
  
  legend("topleft",
         legend = c("No Thrombus Aspiration", "Thrombus Aspiration"),
         col = colors, lty = c(1, 2), lwd = c(3, 3),
         bty = "n", cex = 1.2, text.font = 2)
  
  time_points <- at_risk_data$Time
  
  mtext("Follow-up time from randomization (months)", side = 1, line = 2.5,
        at = 6, cex = 1.2)
  mtext("At Risk",                  cex = 1.0, font = 2, side = 1, line = 4.5, at = -1.5)
  axis(side = 1, at = time_points, tick = FALSE,
       labels = at_risk_data$Control, line = 4.5, cex.axis = 0.9)
  mtext("No Thrombus Aspiration",   cex = 1.0, font = 2, side = 1, line = 5.5, at = -1.8)
  axis(side = 1, at = time_points, tick = FALSE,
       labels = at_risk_data$Intervention, line = 5.5, cex.axis = 0.9)
  mtext("Thrombus Aspiration",      cex = 1.0, font = 2, side = 1, line = 6.5, at = -1.8)
  
  dev.off()
}

# =============================================================================
# STEP 6: Run All Four Analyses
# =============================================================================

cat("\n=== Analysis 1/4: ITT Trial ===\n")
survival_ITT_trial       <- standardization_analysis(long_data_trial,
                                                     model_ITT_trial_Z1,
                                                     model_ITT_trial_Z0,
                                                     set_Z = NULL)
cuminc_ITT_trial         <- convert_to_cumulative_incidence(survival_ITT_trial)
at_risk_ITT_trial        <- calculate_numbers_at_risk(long_data_trial, "treat.assigned")
bootstrap_ITT_trial      <- bootstrap_survival_curves(
  data         = long_data_trial,
  formula_model = formula_ITT,
  filter_var   = "treat.assigned",
  filter_val_0 = "Control",
  filter_val_1 = "Intervention",
  use_Z        = FALSE,
  B            = 1000
)
cuminc_ITT_trial_final   <- add_bootstrap_ci(cuminc_ITT_trial, bootstrap_ITT_trial)
risk_ITT_trial           <- calculate_risk_measures(cuminc_ITT_trial_final, 1)
create_survival_plot(cuminc_ITT_trial_final, at_risk_ITT_trial,
                     "Survival_Curves_ITT_Trial.png",
                     ": Intention-to-Treat (Trial Population, 1-Year)")
cat("Analysis 1/4 complete.\n\n")


cat("=== Analysis 2/4: ITT Target ===\n")
survival_ITT_target      <- standardization_analysis(long_data_target,
                                                     model_ITT_trial_Z1,
                                                     model_ITT_trial_Z0,
                                                     set_Z = NULL)
cuminc_ITT_target        <- convert_to_cumulative_incidence(survival_ITT_target)
at_risk_ITT_target       <- calculate_numbers_at_risk(long_data_target, "treat.assigned")
bootstrap_ITT_target     <- bootstrap_survival_curves(
  data         = long_data_target,
  formula_model = formula_ITT,
  filter_var   = "treat.assigned",
  filter_val_0 = "Control",
  filter_val_1 = "Intervention",
  use_Z        = FALSE,
  B            = 1000
)
cuminc_ITT_target_final  <- add_bootstrap_ci(cuminc_ITT_target, bootstrap_ITT_target)
risk_ITT_target          <- calculate_risk_measures(cuminc_ITT_target_final, 1)
create_survival_plot(cuminc_ITT_target_final, at_risk_ITT_target,
                     "Survival_Curves_ITT_Target.png",
                     ": Intention-to-Treat (Target Population, 1-Year)")
cat("Analysis 2/4 complete.\n\n")


cat("=== Analysis 3/4: PP Trial ===\n")
survival_PP_trial        <- standardization_analysis(long_data_trial,
                                                     model_PP_trial_A1,
                                                     model_PP_trial_A0,
                                                     set_Z = TRUE)
cuminc_PP_trial          <- convert_to_cumulative_incidence(survival_PP_trial)
at_risk_PP_trial         <- calculate_numbers_at_risk(long_data_trial, "treat.received")
bootstrap_PP_trial       <- bootstrap_survival_curves(
  data         = long_data_trial,
  formula_model = formula_PP,
  filter_var   = "treat.received",
  filter_val_0 = "Control",
  filter_val_1 = "Intervention",
  use_Z        = TRUE,
  B            = 1000
)
cuminc_PP_trial_final    <- add_bootstrap_ci(cuminc_PP_trial, bootstrap_PP_trial)
risk_PP_trial            <- calculate_risk_measures(cuminc_PP_trial_final, 1)
create_survival_plot(cuminc_PP_trial_final, at_risk_PP_trial,
                     "Survival_Curves_PP_Trial.png",
                     ": Per-Protocol (Trial Population, 1-Year)")
cat("Analysis 3/4 complete.\n\n")


cat("=== Analysis 4/4: PP Target ===\n")
survival_PP_target       <- standardization_analysis(long_data_target,
                                                     model_PP_trial_A1,
                                                     model_PP_trial_A0,
                                                     set_Z = TRUE)
cuminc_PP_target         <- convert_to_cumulative_incidence(survival_PP_target)
at_risk_PP_target        <- calculate_numbers_at_risk(long_data_target, "treat.received")
bootstrap_PP_target      <- bootstrap_survival_curves(
  data         = long_data_target,
  formula_model = formula_PP,
  filter_var   = "treat.received",
  filter_val_0 = "Control",
  filter_val_1 = "Intervention",
  use_Z        = TRUE,
  B            = 1000
)
cuminc_PP_target_final   <- add_bootstrap_ci(cuminc_PP_target, bootstrap_PP_target)
risk_PP_target           <- calculate_risk_measures(cuminc_PP_target_final, 1)
create_survival_plot(cuminc_PP_target_final, at_risk_PP_target,
                     "Survival_Curves_PP_Target.png",
                     ": Per-Protocol (Target Population, 1-Year)")
cat("Analysis 4/4 complete.\n\n")

# =============================================================================
# STEP 7: Create Combined Figures
# =============================================================================

cat("Creating combined figures...\n")

img_ITT_trial  <- readPNG("Survival_Curves_ITT_Trial.png")
img_ITT_target <- readPNG("Survival_Curves_ITT_Target.png")
img_PP_trial   <- readPNG("Survival_Curves_PP_Trial.png")
img_PP_target  <- readPNG("Survival_Curves_PP_Target.png")

grob_ITT_trial  <- rasterGrob(img_ITT_trial,  interpolate = TRUE)
grob_ITT_target <- rasterGrob(img_ITT_target, interpolate = TRUE)
grob_PP_trial   <- rasterGrob(img_PP_trial,   interpolate = TRUE)
grob_PP_target  <- rasterGrob(img_PP_target,  interpolate = TRUE)

png("Combined_Figure_ITT.png", width = 20, height = 10, units = "in", res = 300)
grid.arrange(grob_ITT_trial, grob_ITT_target, ncol = 2)
dev.off()

png("Combined_Figure_PP.png", width = 20, height = 10, units = "in", res = 300)
grid.arrange(grob_PP_trial, grob_PP_target, ncol = 2)
dev.off()

# =============================================================================
# STEP 8: Save Results
# =============================================================================

cat("Saving results...\n")

all_results <- list(
  ITT_trial  = list(curves = cuminc_ITT_trial_final,  risk = risk_ITT_trial,  at_risk = at_risk_ITT_trial),
  ITT_target = list(curves = cuminc_ITT_target_final, risk = risk_ITT_target, at_risk = at_risk_ITT_target),
  PP_trial   = list(curves = cuminc_PP_trial_final,   risk = risk_PP_trial,   at_risk = at_risk_PP_trial),
  PP_target  = list(curves = cuminc_PP_target_final,  risk = risk_PP_target,  at_risk = at_risk_PP_target)
)

saveRDS(all_results,
        "survival_curves_all_results.rds")

cat("\n=== All analyses complete ===\n")
cat("Results saved to: survival_curves_all_results.rds\n")