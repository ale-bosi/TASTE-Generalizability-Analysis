# =============================================================================
# TASTE Generalizability Analysis — 07_bootstrap.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Project:
#   Extending inferences from a randomized trial to its nested population:
#   a methodological illustration of coronary thrombus aspiration
#
# Purpose:
#   Computes percentile bootstrap confidence intervals for all G-formula
#   and IPW estimates from 06_analysis.R. Uses 1000 bootstrap replicates
#   with the theta_fn statistic function defined in 01_functions.R.
#
#   Estimands covered:
#     1. Trial ITT   — G-formula and IPW
#     2. Trial PP    — G-formula and IPW
#     3. Target ITT  — G-formula and IPW
#     4. Target PP   — G-formula and IPW
#
#   Outcome: 1-year all-cause mortality.
#   Discrete-time survival with weekly intervals and restricted cubic splines.
#
# Input:
#   target_population     — prepared dataset from 05_cr_preparation.R
#   main_analysis_results — point estimates from 06_analysis.R
#
# Output:
#   bootstrap_results     — list with bootstrap object, CIs, and results
#                           table, saved to disk
#
# Dependencies:
#   01_functions.R (theta_fn)
#
# Called by: 00_master.R
# =============================================================================

# =============================================================================
# STEP 1: Load data and define parameters
# =============================================================================

target_population <- readRDS("W:/C6_Berglund/abosi/TASTE Generalizability/outputs/target_population.rds")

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

spline_knots <- c(1, 2, 7, 43)

cat("\n=== Bootstrap Analysis ===\n")
cat("Normalized weights without stabilization\n")
cat("Knots placed at weeks:", paste(spline_knots, collapse = ", "), "\n\n")

boot_data <- target_population

# =============================================================================
# STEP 2: Run Bootstrap
# =============================================================================

set.seed(2300)

bootstrap_total     <- 1000
bootstrap_iteration <- 0
bootstrap_start_time <- Sys.time()

cat(sprintf("Running bootstrap with %d replications...\n\n", bootstrap_total))

boot_results <- boot(data = boot_data, statistic = theta_fn, R = bootstrap_total)

cat("\n\nBootstrap completed!\n\n")

# =============================================================================
# STEP 3: Calculate Confidence Intervals
# =============================================================================

ci_gform_RD_PP_target  <- boot.ci(boot_results, type = "perc", index = 1)$percent[4:5]
ci_gform_RR_PP_target  <- boot.ci(boot_results, type = "perc", index = 2)$percent[4:5]
ci_gform_RD_ITT_target <- boot.ci(boot_results, type = "perc", index = 3)$percent[4:5]
ci_gform_RR_ITT_target <- boot.ci(boot_results, type = "perc", index = 4)$percent[4:5]
ci_gform_RD_PP_trial   <- boot.ci(boot_results, type = "perc", index = 5)$percent[4:5]
ci_gform_RR_PP_trial   <- boot.ci(boot_results, type = "perc", index = 6)$percent[4:5]
ci_gform_RD_ITT_trial  <- boot.ci(boot_results, type = "perc", index = 7)$percent[4:5]
ci_gform_RR_ITT_trial  <- boot.ci(boot_results, type = "perc", index = 8)$percent[4:5]

ci_ipw_RD_PP_target    <- boot.ci(boot_results, type = "perc", index = 9)$percent[4:5]
ci_ipw_RR_PP_target    <- boot.ci(boot_results, type = "perc", index = 10)$percent[4:5]
ci_ipw_RD_ITT_target   <- boot.ci(boot_results, type = "perc", index = 11)$percent[4:5]
ci_ipw_RR_ITT_target   <- boot.ci(boot_results, type = "perc", index = 12)$percent[4:5]
ci_ipw_RD_PP_trial     <- boot.ci(boot_results, type = "perc", index = 13)$percent[4:5]
ci_ipw_RR_PP_trial     <- boot.ci(boot_results, type = "perc", index = 14)$percent[4:5]
ci_ipw_RD_ITT_trial    <- boot.ci(boot_results, type = "perc", index = 15)$percent[4:5]
ci_ipw_RR_ITT_trial    <- boot.ci(boot_results, type = "perc", index = 16)$percent[4:5]

# =============================================================================
# STEP 4: Create Results Table
# =============================================================================

main_results <- readRDS("W:/C6_Berglund/abosi/TASTE Generalizability/outputs/main_analysis_results.rds")

gform_main_estimates <- c(
  main_results$gform$target$PP$RD,  main_results$gform$target$PP$RR,
  main_results$gform$target$ITT$RD, main_results$gform$target$ITT$RR,
  main_results$gform$trial$PP$RD,   main_results$gform$trial$PP$RR,
  main_results$gform$trial$ITT$RD,  main_results$gform$trial$ITT$RR
)

ipw_main_estimates <- c(
  main_results$ipw$target$PP$RD,  main_results$ipw$target$PP$RR,
  main_results$ipw$target$ITT$RD, main_results$ipw$target$ITT$RR,
  main_results$ipw$trial$PP$RD,   main_results$ipw$trial$PP$RR,
  main_results$ipw$trial$ITT$RD,  main_results$ipw$trial$ITT$RR
)

results_table_combined <- rbind(
  data.frame(
    Method     = "G-formula",
    Population = rep(c("Target Population", "Target Population",
                       "Trial Participants", "Trial Participants"), each = 2),
    Analysis   = rep(c("Per-Protocol", "Per-Protocol",
                       "Intention-to-Treat", "Intention-to-Treat"), 2),
    Estimand   = rep(c("Risk Difference, %", "Risk Ratio"), 4),
    Estimate   = gform_main_estimates,
    CI_Lower   = c(ci_gform_RD_PP_target[1],  ci_gform_RR_PP_target[1],
                   ci_gform_RD_ITT_target[1], ci_gform_RR_ITT_target[1],
                   ci_gform_RD_PP_trial[1],   ci_gform_RR_PP_trial[1],
                   ci_gform_RD_ITT_trial[1],  ci_gform_RR_ITT_trial[1]),
    CI_Upper   = c(ci_gform_RD_PP_target[2],  ci_gform_RR_PP_target[2],
                   ci_gform_RD_ITT_target[2], ci_gform_RR_ITT_target[2],
                   ci_gform_RD_PP_trial[2],   ci_gform_RR_PP_trial[2],
                   ci_gform_RD_ITT_trial[2],  ci_gform_RR_ITT_trial[2])
  ),
  data.frame(
    Method     = "IPW",
    Population = rep(c("Target Population", "Target Population",
                       "Trial Participants", "Trial Participants"), each = 2),
    Analysis   = rep(c("Per-Protocol", "Per-Protocol",
                       "Intention-to-Treat", "Intention-to-Treat"), 2),
    Estimand   = rep(c("Risk Difference, %", "Risk Ratio"), 4),
    Estimate   = ipw_main_estimates,
    CI_Lower   = c(ci_ipw_RD_PP_target[1],  ci_ipw_RR_PP_target[1],
                   ci_ipw_RD_ITT_target[1], ci_ipw_RR_ITT_target[1],
                   ci_ipw_RD_PP_trial[1],   ci_ipw_RR_PP_trial[1],
                   ci_ipw_RD_ITT_trial[1],  ci_ipw_RR_ITT_trial[1]),
    CI_Upper   = c(ci_ipw_RD_PP_target[2],  ci_ipw_RR_PP_target[2],
                   ci_ipw_RD_ITT_target[2], ci_ipw_RR_ITT_target[2],
                   ci_ipw_RD_PP_trial[2],   ci_ipw_RR_PP_trial[2],
                   ci_ipw_RD_ITT_trial[2],  ci_ipw_RR_ITT_trial[2])
  )
)

# Display results
results_display <- results_table_combined %>%
  mutate(
    Estimate = ifelse(grepl("Difference", Estimand), Estimate * 100, Estimate),
    CI_Lower = ifelse(grepl("Difference", Estimand), CI_Lower * 100, CI_Lower),
    CI_Upper = ifelse(grepl("Difference", Estimand), CI_Upper * 100, CI_Upper),
    `95% CI` = paste0("(", sprintf("%.2f", CI_Lower), " to ", sprintf("%.2f", CI_Upper), ")"),
    Estimate = sprintf("%.2f", Estimate)
  ) %>%
  select(Method, Population, Analysis, Estimand, Estimate, `95% CI`)

cat("\n=== Final results with 95% confidence intervals ===\n\n")
cat("G-formula:\n")
print(results_display %>% filter(Method == "G-formula"))
cat("\n\nIPW:\n")
print(results_display %>% filter(Method == "IPW"))

# =============================================================================
# STEP 5: Save Results
# =============================================================================

bootstrap_results <- list(
  boot_object          = boot_results,
  confidence_intervals = list(
    gform = list(
      target_RD_PP  = ci_gform_RD_PP_target,
      target_RR_PP  = ci_gform_RR_PP_target,
      target_RD_ITT = ci_gform_RD_ITT_target,
      target_RR_ITT = ci_gform_RR_ITT_target,
      trial_RD_PP   = ci_gform_RD_PP_trial,
      trial_RR_PP   = ci_gform_RR_PP_trial,
      trial_RD_ITT  = ci_gform_RD_ITT_trial,
      trial_RR_ITT  = ci_gform_RR_ITT_trial
    ),
    ipw = list(
      target_RD_PP  = ci_ipw_RD_PP_target,
      target_RR_PP  = ci_ipw_RR_PP_target,
      target_RD_ITT = ci_ipw_RD_ITT_target,
      target_RR_ITT = ci_ipw_RR_ITT_target,
      trial_RD_PP   = ci_ipw_RD_PP_trial,
      trial_RR_PP   = ci_ipw_RR_PP_trial,
      trial_RD_ITT  = ci_ipw_RD_ITT_trial,
      trial_RR_ITT  = ci_ipw_RR_ITT_trial
    )
  ),
  results_table        = results_table_combined,
  main_estimates_gform = gform_main_estimates,
  main_estimates_ipw   = ipw_main_estimates,
  spline_knots         = spline_knots,
  method               = "Normalized IPW without stabilization"
)

saveRDS(bootstrap_results,
        file = "W:/C6_Berglund/abosi/TASTE Generalizability/outputs/bootstrap_results.rds")

cat("\nResults saved to: bootstrap_results.rds\n")
cat("\n=== Bootstrap analysis complete ===\n")