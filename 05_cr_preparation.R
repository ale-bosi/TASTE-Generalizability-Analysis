# =============================================================================
# TASTE Generalizability Analysis — 05_cr_preparation.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Project:
#   Extending inferences from a randomized trial to its nested population:
#   a methodological illustration of coronary thrombus aspiration
#
# Purpose:
#   Final data preparation before analysis. Creates analysis-specific
#   variables (treatment indicators, survival week, numeric outcome) and
#   expands the dataset to long format for discrete-time survival analysis.
#
#   Steps:
#     1. Define covariate list
#     2. Create analysis indicators (treatment, trial, survival week)
#     3. Expand to weekly long format
#
# Input:
#   target_population   — dataset created in 03_cr_eligibility.R and
#                         extended in 04_cr_lisa.R
#
# Output:
#   target_population   — fully prepared dataset (wide format)
#   long_data           — weekly long-format dataset for outcome models
#
# Dependencies:
#   01_functions.R
#
# Called by: 00_master.R
# =============================================================================

# =============================================================================
# STEP 1: Define covariates
# =============================================================================

covariates <- c(
  # Clinical variables
  "age", "sex", "diabetes", "BMI.cat", "smoking.status", "hyperlipidemia",
  "hypertension", "previous.MI", "previous.CABG", "previous.PCI",
  "angiography.finding", "killip", "lab.complication", "thrombolysis",
  "warfarine", "aspirine", "clopidogrel", "prasugrel", "heparine",
  "bivalirudin", "low.heparine", "glycoprotein.inhibitors",
  # SES variables
  "birthcountry_cat", "migration_3ybefore", "region", "degurba_code",
  "moved_year_before", "family_position", "separation_widow_3y",
  "education_area", "education_length", "occupational_status",
  "unemployed_3ybefore", "income_disposable_q5"
)

# =============================================================================
# STEP 2: Create analysis indicators
# =============================================================================

target_population <- target_population %>%
  mutate(
    # Weekly survival time (capped at 52 weeks)
    survival_week = pmin(ceiling(survival.time / 7), 52),
    
    # Numeric outcome indicator
    death_within_1yr_num = case_when(
      as.character(death_within_1yr) == "Yes" ~ 1,
      as.character(death_within_1yr) == "No"  ~ 0,
      TRUE ~ NA_real_
    ),
    
    # Treatment received indicator (A): 1 = Intervention, 0 = Control
    treat_indicator     = ifelse(treat.received == "Intervention", 1, 0),
    
    # Treatment assigned indicator (Z): 1 = Intervention, 0 = Control
    treat_indicator_ITT = ifelse(treat.assigned == "Intervention", 1, 0),
    
    # Trial participation indicator (S): 1 = Randomised, 0 = Not randomised
    trial_indicator     = ifelse(enrol == "Randomised", 1, 0)
  )

# =============================================================================
# STEP 3: Expand to weekly long format for discrete-time survival analysis
# =============================================================================

target_population <- target_population %>%
  mutate(rowid = row_number())

cat("\n=== Expanding data to weekly intervals ===\n")

long_data <- target_population %>%
  filter(!is.na(survival_week) & survival_week > 0) %>%
  rowwise() %>%
  mutate(time_points = list(1:survival_week)) %>%
  unnest(time_points) %>%
  rename(time = time_points) %>%
  ungroup() %>%
  mutate(
    event = case_when(
      death_within_1yr_num == 1 & time == survival_week ~ 1,
      is.na(death_within_1yr_num)                       ~ NA_real_,
      TRUE                                              ~ 0
    )
  )

cat(sprintf("Long dataset created with %d rows\n", nrow(long_data)))