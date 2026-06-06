# =============================================================================
# TASTE Generalizability Analysis — 06_analysis.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Project:
#   Extending inferences from a randomized trial to its nested population:
#   a methodological illustration of coronary thrombus aspiration
#
# Purpose:
#   Main analysis script. Fits outcome models and propensity score models,
#   computes normalized IPW weights, and estimates treatment effects using
#   both g-formula standardization and IPW for four estimands:
#
#     1. Trial ITT:   IPW: 1 / Pr(Z|L,S), then normalize
#     2. Trial PP:    IPW: (1/Pr(Z|L,S)) * (1/Pr(A|Z,L,S)), then normalize
#     3. Target ITT:  IPW: (1/Pr(S|L)) * (1/Pr(Z|L,S)), then normalize
#     4. Target PP:   IPW: (1/Pr(S|L)) * (1/Pr(Z|L,S)) * (1/Pr(A|Z,L,S)), then normalize
#
#   Outcome: 1-year all-cause mortality.
#   Discrete-time survival analysis with weekly intervals and restricted
#   cubic splines for the time effect.
#
# Input:
#   target_population   — prepared dataset from 05_cr_preparation.R
#   long_data           — weekly long-format dataset from 05_cr_preparation.R
#
# Output:
#   target_population   — augmented with predicted risks and IPW weights
#   main_analysis_results — list of point estimates saved to disk
#
# Dependencies:
#   01_functions.R
#
# Called by: 00_master.R
# =============================================================================

spline_knots <- c(1, 2, 7, 43)

cat("\n=== Using Restricted Cubic Splines for Time ===\n")
cat("Knots placed at weeks:", paste(spline_knots, collapse = ", "), "\n\n")

# =============================================================================
# STEP 1: Fit Outcome Models (separate per arm, with splines)
# =============================================================================

cat("Fitting outcome models...\n")

# PP models — fitted on trial participants only, stratified by treatment received
# Treatment assignment Z included as covariate
cat("  Fitting PP model for A=1...\n")
model_PP_a1 <- glm(
  as.formula(paste("event ~ rcs(time, c(", paste(spline_knots, collapse = ", "),
                   ")) + treat_indicator_ITT +", paste(covariates, collapse = " + "))),
  data   = long_data %>% filter(enrol == "Randomised", treat.received == "Intervention"),
  family = binomial()
)

cat("  Fitting PP model for A=0...\n")
model_PP_a0 <- glm(
  as.formula(paste("event ~ rcs(time, c(", paste(spline_knots, collapse = ", "),
                   ")) + treat_indicator_ITT +", paste(covariates, collapse = " + "))),
  data   = long_data %>% filter(enrol == "Randomised", treat.received == "Control"),
  family = binomial()
)

# ITT models — fitted on trial participants only, stratified by treatment assigned
cat("  Fitting ITT model for Z=1...\n")
model_ITT_z1 <- glm(
  as.formula(paste("event ~ rcs(time, c(", paste(spline_knots, collapse = ", "),
                   ")) +", paste(covariates, collapse = " + "))),
  data   = long_data %>% filter(enrol == "Randomised", treat.assigned == "Intervention"),
  family = binomial()
)

cat("  Fitting ITT model for Z=0...\n")
model_ITT_z0 <- glm(
  as.formula(paste("event ~ rcs(time, c(", paste(spline_knots, collapse = ", "),
                   ")) +", paste(covariates, collapse = " + "))),
  data   = long_data %>% filter(enrol == "Randomised", treat.assigned == "Control"),
  family = binomial()
)

cat("All outcome models fitted.\n\n")

# =============================================================================
# STEP 2: Predict Counterfactual Risks (G-formula)
# =============================================================================

cat("Generating predictions for G-formula...\n")

pred_Y1_PP_df  <- get_cumulative_risk(long_data, model_PP_a1,  set_Z_value = 1)
pred_Y0_PP_df  <- get_cumulative_risk(long_data, model_PP_a0,  set_Z_value = 0)
pred_Y1_ITT_df <- get_cumulative_risk(long_data, model_ITT_z1, set_Z_value = NULL)
pred_Y0_ITT_df <- get_cumulative_risk(long_data, model_ITT_z0, set_Z_value = NULL)

target_population <- target_population %>%
  left_join(pred_Y1_PP_df  %>% rename(pred_Y1_PP  = cumrisk), by = "rowid") %>%
  left_join(pred_Y0_PP_df  %>% rename(pred_Y0_PP  = cumrisk), by = "rowid") %>%
  left_join(pred_Y1_ITT_df %>% rename(pred_Y1_ITT = cumrisk), by = "rowid") %>%
  left_join(pred_Y0_ITT_df %>% rename(pred_Y0_ITT = cumrisk), by = "rowid")

cat("Predictions completed.\n\n")

# =============================================================================
# STEP 3: Fit Propensity Score Models (IPW)
# =============================================================================

cat("Fitting propensity score models...\n")

# Trial participation model: Pr(S=1|L)
trial_participation_model <- glm(
  as.formula(paste("trial_indicator ~", paste(covariates, collapse = " + "))),
  data      = target_population,
  family    = binomial(),
  na.action = na.exclude
)
target_population$predicted_pS <- predict(trial_participation_model, type = "response")

# Pr(A=1|Z,L,S=1) — for PP denominator
treat_model_PP <- glm(
  as.formula(paste("treat_indicator ~ treat_indicator_ITT +",
                   paste(covariates, collapse = " + "))),
  data   = target_population %>% filter(trial_indicator == 1),
  family = binomial()
)
target_population$treat_score_PP <- predict(treat_model_PP,
                                            newdata = target_population,
                                            type    = "response")

# Pr(Z=1|L,S=1) — for ITT denominator
treat_model_ITT <- glm(
  as.formula(paste("treat_indicator_ITT ~", paste(covariates, collapse = " + "))),
  data   = target_population %>% filter(trial_indicator == 1),
  family = binomial()
)
target_population$treat_score_ITT <- predict(treat_model_ITT,
                                             newdata = target_population,
                                             type    = "response")

cat("Propensity score models fitted.\n\n")

# =============================================================================
# STEP 4: Calculate Normalized IPW Weights (no stabilization)
# =============================================================================

cat("=== Calculating normalized IPW weights ===\n\n")

# Helper: compute normalization constant for a given arm
norm_const <- function(w, cond) {
  sum(w[cond], na.rm = TRUE) / sum(cond, na.rm = TRUE)
}

# --- 1. Trial ITT weights: 1 / Pr(Z|L,S) ---
target_population <- target_population %>%
  mutate(
    weight_ITT_trial = case_when(
      trial_indicator == 1 & treat_indicator_ITT == 1 ~ 1 / treat_score_ITT,
      trial_indicator == 1 & treat_indicator_ITT == 0 ~ 1 / (1 - treat_score_ITT),
      TRUE ~ NA_real_
    )
  )

nc_ITT_trial_1 <- norm_const(target_population$weight_ITT_trial,
                             target_population$trial_indicator == 1 & target_population$treat_indicator_ITT == 1)
nc_ITT_trial_0 <- norm_const(target_population$weight_ITT_trial,
                             target_population$trial_indicator == 1 & target_population$treat_indicator_ITT == 0)

target_population <- target_population %>%
  mutate(weight_ITT_trial_norm = case_when(
    trial_indicator == 1 & treat_indicator_ITT == 1 ~ weight_ITT_trial / nc_ITT_trial_1,
    trial_indicator == 1 & treat_indicator_ITT == 0 ~ weight_ITT_trial / nc_ITT_trial_0,
    TRUE ~ NA_real_
  ))

# --- 2. Trial PP weights: (1/Pr(Z|L,S)) * (1/Pr(A|Z,L,S)) ---
target_population <- target_population %>%
  mutate(
    weight_PP_trial = case_when(
      trial_indicator == 1 & treat_indicator == 1 & treat_indicator_ITT == 1 ~
        (1 / treat_score_ITT) * (1 / treat_score_PP),
      trial_indicator == 1 & treat_indicator == 0 & treat_indicator_ITT == 0 ~
        (1 / (1 - treat_score_ITT)) * (1 / (1 - treat_score_PP)),
      TRUE ~ NA_real_
    )
  )

nc_PP_trial_1 <- norm_const(target_population$weight_PP_trial,
                            target_population$trial_indicator == 1 & target_population$treat_indicator == 1)
nc_PP_trial_0 <- norm_const(target_population$weight_PP_trial,
                            target_population$trial_indicator == 1 & target_population$treat_indicator == 0)

target_population <- target_population %>%
  mutate(weight_PP_trial_norm = case_when(
    trial_indicator == 1 & treat_indicator == 1 ~ weight_PP_trial / nc_PP_trial_1,
    trial_indicator == 1 & treat_indicator == 0 ~ weight_PP_trial / nc_PP_trial_0,
    TRUE ~ NA_real_
  ))

# --- 3. Target ITT weights: (1/Pr(S|L)) * (1/Pr(Z|L,S)) ---
target_population <- target_population %>%
  mutate(
    weight_ITT_target = case_when(
      trial_indicator == 1 & treat_indicator_ITT == 1 ~
        (1 / predicted_pS) * (1 / treat_score_ITT),
      trial_indicator == 1 & treat_indicator_ITT == 0 ~
        (1 / predicted_pS) * (1 / (1 - treat_score_ITT)),
      TRUE ~ NA_real_
    )
  )

nc_ITT_target_1 <- norm_const(target_population$weight_ITT_target,
                              target_population$trial_indicator == 1 & target_population$treat_indicator_ITT == 1)
nc_ITT_target_0 <- norm_const(target_population$weight_ITT_target,
                              target_population$trial_indicator == 1 & target_population$treat_indicator_ITT == 0)

target_population <- target_population %>%
  mutate(weight_ITT_target_norm = case_when(
    trial_indicator == 1 & treat_indicator_ITT == 1 ~ weight_ITT_target / nc_ITT_target_1,
    trial_indicator == 1 & treat_indicator_ITT == 0 ~ weight_ITT_target / nc_ITT_target_0,
    TRUE ~ NA_real_
  ))

# --- 4. Target PP weights: (1/Pr(S|L)) * (1/Pr(Z|L,S)) * (1/Pr(A|Z,L,S)) ---
target_population <- target_population %>%
  mutate(
    weight_PP_target = case_when(
      trial_indicator == 1 & treat_indicator == 1 & treat_indicator_ITT == 1 ~
        (1 / predicted_pS) * (1 / treat_score_ITT) * (1 / treat_score_PP),
      trial_indicator == 1 & treat_indicator == 0 & treat_indicator_ITT == 0 ~
        (1 / predicted_pS) * (1 / (1 - treat_score_ITT)) * (1 / (1 - treat_score_PP)),
      TRUE ~ NA_real_
    )
  )

nc_PP_target_1 <- norm_const(target_population$weight_PP_target,
                             target_population$trial_indicator == 1 & target_population$treat_indicator == 1)
nc_PP_target_0 <- norm_const(target_population$weight_PP_target,
                             target_population$trial_indicator == 1 & target_population$treat_indicator == 0)

target_population <- target_population %>%
  mutate(weight_PP_target_norm = case_when(
    trial_indicator == 1 & treat_indicator == 1 ~ weight_PP_target / nc_PP_target_1,
    trial_indicator == 1 & treat_indicator == 0 ~ weight_PP_target / nc_PP_target_0,
    TRUE ~ NA_real_
  ))

trial_only <- target_population %>% filter(trial_indicator == 1)

# Weight distribution summary
cat("=== Weight distributions ===\n\n")
cat("1. Trial ITT weights:\n");   print(summary(trial_only$weight_ITT_trial_norm))
cat("\n2. Trial PP weights:\n");  print(summary(trial_only$weight_PP_trial_norm))
cat("\n3. Target ITT weights:\n"); print(summary(target_population$weight_ITT_target_norm[target_population$trial_indicator == 1]))
cat("\n4. Target PP weights:\n");  print(summary(target_population$weight_PP_target_norm[target_population$trial_indicator == 1]))

# =============================================================================
# STEP 5: G-formula Estimates
# =============================================================================

cat("\n\n=== G-formula standardization ===\n\n")

gform_risk1_ITT_trial  <- mean(trial_only$pred_Y1_ITT, na.rm = TRUE)
gform_risk0_ITT_trial  <- mean(trial_only$pred_Y0_ITT, na.rm = TRUE)
gform_RD_ITT_trial     <- gform_risk1_ITT_trial - gform_risk0_ITT_trial
gform_RR_ITT_trial     <- gform_risk1_ITT_trial / gform_risk0_ITT_trial

gform_risk1_PP_trial   <- mean(trial_only$pred_Y1_PP, na.rm = TRUE)
gform_risk0_PP_trial   <- mean(trial_only$pred_Y0_PP, na.rm = TRUE)
gform_RD_PP_trial      <- gform_risk1_PP_trial - gform_risk0_PP_trial
gform_RR_PP_trial      <- gform_risk1_PP_trial / gform_risk0_PP_trial

gform_risk1_ITT_target <- mean(target_population$pred_Y1_ITT, na.rm = TRUE)
gform_risk0_ITT_target <- mean(target_population$pred_Y0_ITT, na.rm = TRUE)
gform_RD_ITT_target    <- gform_risk1_ITT_target - gform_risk0_ITT_target
gform_RR_ITT_target    <- gform_risk1_ITT_target / gform_risk0_ITT_target

gform_risk1_PP_target  <- mean(target_population$pred_Y1_PP, na.rm = TRUE)
gform_risk0_PP_target  <- mean(target_population$pred_Y0_PP, na.rm = TRUE)
gform_RD_PP_target     <- gform_risk1_PP_target - gform_risk0_PP_target
gform_RR_PP_target     <- gform_risk1_PP_target / gform_risk0_PP_target

cat("Trial participants — G-formula:\n")
cat(sprintf("  ITT - Risk1: %.4f  Risk0: %.4f  RD: %.2f%%  RR: %.3f\n",
            gform_risk1_ITT_trial, gform_risk0_ITT_trial,
            gform_RD_ITT_trial * 100, gform_RR_ITT_trial))
cat(sprintf("  PP  - Risk1: %.4f  Risk0: %.4f  RD: %.2f%%  RR: %.3f\n\n",
            gform_risk1_PP_trial, gform_risk0_PP_trial,
            gform_RD_PP_trial * 100, gform_RR_PP_trial))

cat("Target population — G-formula:\n")
cat(sprintf("  ITT - Risk1: %.4f  Risk0: %.4f  RD: %.2f%%  RR: %.3f\n",
            gform_risk1_ITT_target, gform_risk0_ITT_target,
            gform_RD_ITT_target * 100, gform_RR_ITT_target))
cat(sprintf("  PP  - Risk1: %.4f  Risk0: %.4f  RD: %.2f%%  RR: %.3f\n",
            gform_risk1_PP_target, gform_risk0_PP_target,
            gform_RD_PP_target * 100, gform_RR_PP_target))

# =============================================================================
# STEP 6: IPW Estimates
# =============================================================================

cat("\n\n=== Inverse probability weighting ===\n\n")

wm <- function(y, w) weighted.mean(y, w = w, na.rm = TRUE)

ipw_risk1_ITT_trial <- wm(trial_only$death_within_1yr_num[trial_only$treat_indicator_ITT == 1],
                          trial_only$weight_ITT_trial_norm[trial_only$treat_indicator_ITT == 1])
ipw_risk0_ITT_trial <- wm(trial_only$death_within_1yr_num[trial_only$treat_indicator_ITT == 0],
                          trial_only$weight_ITT_trial_norm[trial_only$treat_indicator_ITT == 0])
ipw_RD_ITT_trial    <- ipw_risk1_ITT_trial - ipw_risk0_ITT_trial
ipw_RR_ITT_trial    <- ipw_risk1_ITT_trial / ipw_risk0_ITT_trial

ipw_risk1_PP_trial  <- wm(trial_only$death_within_1yr_num[trial_only$treat_indicator == 1 & trial_only$treat_indicator_ITT == 1],
                          trial_only$weight_PP_trial_norm[trial_only$treat_indicator == 1 & trial_only$treat_indicator_ITT == 1])
ipw_risk0_PP_trial  <- wm(trial_only$death_within_1yr_num[trial_only$treat_indicator == 0 & trial_only$treat_indicator_ITT == 0],
                          trial_only$weight_PP_trial_norm[trial_only$treat_indicator == 0 & trial_only$treat_indicator_ITT == 0])
ipw_RD_PP_trial     <- ipw_risk1_PP_trial - ipw_risk0_PP_trial
ipw_RR_PP_trial     <- ipw_risk1_PP_trial / ipw_risk0_PP_trial

ipw_risk1_ITT_target <- wm(target_population$death_within_1yr_num[target_population$trial_indicator == 1 & target_population$treat_indicator_ITT == 1],
                           target_population$weight_ITT_target_norm[target_population$trial_indicator == 1 & target_population$treat_indicator_ITT == 1])
ipw_risk0_ITT_target <- wm(target_population$death_within_1yr_num[target_population$trial_indicator == 1 & target_population$treat_indicator_ITT == 0],
                           target_population$weight_ITT_target_norm[target_population$trial_indicator == 1 & target_population$treat_indicator_ITT == 0])
ipw_RD_ITT_target    <- ipw_risk1_ITT_target - ipw_risk0_ITT_target
ipw_RR_ITT_target    <- ipw_risk1_ITT_target / ipw_risk0_ITT_target

ipw_risk1_PP_target  <- wm(target_population$death_within_1yr_num[target_population$trial_indicator == 1 & target_population$treat_indicator == 1 & target_population$treat_indicator_ITT == 1],
                           target_population$weight_PP_target_norm[target_population$trial_indicator == 1 & target_population$treat_indicator == 1 & target_population$treat_indicator_ITT == 1])
ipw_risk0_PP_target  <- wm(target_population$death_within_1yr_num[target_population$trial_indicator == 1 & target_population$treat_indicator == 0 & target_population$treat_indicator_ITT == 0],
                           target_population$weight_PP_target_norm[target_population$trial_indicator == 1 & target_population$treat_indicator == 0 & target_population$treat_indicator_ITT == 0])
ipw_RD_PP_target     <- ipw_risk1_PP_target - ipw_risk0_PP_target
ipw_RR_PP_target     <- ipw_risk1_PP_target / ipw_risk0_PP_target

cat("Trial participants — IPW:\n")
cat(sprintf("  ITT - Risk1: %.4f  Risk0: %.4f  RD: %.2f%%  RR: %.3f\n",
            ipw_risk1_ITT_trial, ipw_risk0_ITT_trial,
            ipw_RD_ITT_trial * 100, ipw_RR_ITT_trial))
cat(sprintf("  PP  - Risk1: %.4f  Risk0: %.4f  RD: %.2f%%  RR: %.3f\n\n",
            ipw_risk1_PP_trial, ipw_risk0_PP_trial,
            ipw_RD_PP_trial * 100, ipw_RR_PP_trial))

cat("Target population — IPW:\n")
cat(sprintf("  ITT - Risk1: %.4f  Risk0: %.4f  RD: %.2f%%  RR: %.3f\n",
            ipw_risk1_ITT_target, ipw_risk0_ITT_target,
            ipw_RD_ITT_target * 100, ipw_RR_ITT_target))
cat(sprintf("  PP  - Risk1: %.4f  Risk0: %.4f  RD: %.2f%%  RR: %.3f\n",
            ipw_risk1_PP_target, ipw_risk0_PP_target,
            ipw_RD_PP_target * 100, ipw_RR_PP_target))

# =============================================================================
# STEP 7: Save Results
# =============================================================================

cat("\nSaving results...\n")

main_analysis_results <- list(
  gform = list(
    trial = list(
      ITT = list(risk1 = gform_risk1_ITT_trial, risk0 = gform_risk0_ITT_trial,
                 RD = gform_RD_ITT_trial, RR = gform_RR_ITT_trial),
      PP  = list(risk1 = gform_risk1_PP_trial,  risk0 = gform_risk0_PP_trial,
                 RD = gform_RD_PP_trial,  RR = gform_RR_PP_trial)
    ),
    target = list(
      ITT = list(risk1 = gform_risk1_ITT_target, risk0 = gform_risk0_ITT_target,
                 RD = gform_RD_ITT_target, RR = gform_RR_ITT_target),
      PP  = list(risk1 = gform_risk1_PP_target,  risk0 = gform_risk0_PP_target,
                 RD = gform_RD_PP_target,  RR = gform_RR_PP_target)
    )
  ),
  ipw = list(
    trial = list(
      ITT = list(risk1 = ipw_risk1_ITT_trial, risk0 = ipw_risk0_ITT_trial,
                 RD = ipw_RD_ITT_trial, RR = ipw_RR_ITT_trial),
      PP  = list(risk1 = ipw_risk1_PP_trial,  risk0 = ipw_risk0_PP_trial,
                 RD = ipw_RD_PP_trial,  RR = ipw_RR_PP_trial)
    ),
    target = list(
      ITT = list(risk1 = ipw_risk1_ITT_target, risk0 = ipw_risk0_ITT_target,
                 RD = ipw_RD_ITT_target, RR = ipw_RR_ITT_target),
      PP  = list(risk1 = ipw_risk1_PP_target,  risk0 = ipw_risk0_PP_target,
                 RD = ipw_RD_PP_target,  RR = ipw_RR_PP_target)
    )
  ),
  n_target   = nrow(target_population),
  n_trial    = sum(target_population$trial_indicator == 1),
  n_nontrial = sum(target_population$trial_indicator == 0),
  method     = "Normalized IPW without stabilization"
)

saveRDS(target_population,
        file = "W:/C6_Berglund/abosi/TASTE Generalizability/outputs/target_population.rds")
saveRDS(main_analysis_results,
        file = "W:/C6_Berglund/abosi/TASTE Generalizability/outputs/main_analysis_results.rds")

cat("\n=== Analysis complete ===\n")