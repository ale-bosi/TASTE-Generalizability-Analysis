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
#   Final data preparation before analysis. This script handles all remaining
#   variable recoding, collapsing of rare factor levels, creation of analysis
#   indicators, and expansion of the dataset to long format for discrete-time
#   survival analysis.
#
#   Steps:
#     1. Define covariate list
#     2. Recode angiography findings and previous procedures
#     3. Check and collapse rare factor levels in trial subset
#     4. Create analysis indicators (treatment, trial, survival week)
#     5. Expand to weekly long format
#
# Input:
#   target_population   — dataset created in 04_cr_lisa.R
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
# STEP 2: Recode variables
# =============================================================================

# Recode angiography findings into interpretable categories
target_population <- target_population %>%
  mutate(
    angiography.finding = case_when(
      angiography.finding == 0 | angiography.finding == 9 ~ "Missing",
      angiography.finding == 1                            ~ "Normal",
      angiography.finding == 2                            ~ "1 vessel",
      angiography.finding == 3                            ~ "2 vessels",
      angiography.finding == 4                            ~ "3 vessels",
      angiography.finding %in% c(5, 6, 7, 8)             ~ "Left main",
      is.na(angiography.finding)                          ~ "Missing",
      TRUE                                                ~ "Missing"
    ),
    angiography.finding = factor(angiography.finding,
                                 levels = c("Normal", "1 vessel", "2 vessels",
                                            "3 vessels", "Left main", "Missing"))
  )

# Recode unknown values to 'No' for previous procedures
target_population <- target_population %>%
  mutate(across(c(previous.CABG, previous.MI, previous.PCI),
                ~ fct_explicit_na(.x, na_level = "Unknown"))) %>%
  mutate(across(c(previous.CABG, previous.MI, previous.PCI),
                ~ if_else((is.na(.x) | .x == "Unknown"), "No", as.character(.x)))) %>%
  mutate(across(c(previous.CABG, previous.MI, previous.PCI),
                ~ factor(.x, levels = c("No", "Yes"))))

# =============================================================================
# STEP 3: Check and collapse rare factor levels in trial subset
# =============================================================================

trial_data <- target_population %>% filter(enrol == "Randomised")

# Check variable types
cat("Checking variable types in covariates...\n")
for (var in covariates) {
  if (var %in% names(target_population)) {
    cat(paste0(var, ": ", class(target_population[[var]])[1], "\n"))
  } else {
    cat(paste0("WARNING: Variable '", var, "' not found in dataset!\n"))
  }
}

# Identify categorical variables
cat_vars <- covariates[sapply(covariates, function(x) {
  x %in% names(target_population) && is.factor(target_population[[x]])
})]

# Summarise rare levels (< 10 observations in trial)
if (length(cat_vars) > 0) {
  rare_levels_summary <- lapply(cat_vars, function(var) {
    if (var %in% names(trial_data)) {
      tbl <- table(trial_data[[var]], useNA = "ifany")
      data.frame(variable = var, level = names(tbl),
                 count = as.vector(tbl), stringsAsFactors = FALSE)
    }
  }) %>% bind_rows()
  
  rare_levels <- rare_levels_summary %>% filter(count < 10 & count > 0)
  if (nrow(rare_levels) > 0) {
    cat("\nRare levels found (< 10 observations in trial):\n")
    print(rare_levels)
  } else {
    cat("\nNo rare levels found.\n")
  }
}

# Collapse rare levels
target_population <- target_population %>%
  mutate(
    # Collapse Normal and Missing into "1 vessel" for angiography
    angiography.finding = fct_recode(angiography.finding,
                                     `1 vessel` = "Normal",
                                     `1 vessel` = "Missing")
  ) %>%
  mutate(across(
    c(aspirine, bivalirudin, clopidogrel, glycoprotein.inhibitors,
      heparine, low.heparine, prasugrel, thrombolysis, warfarine),
    ~ forcats::fct_recode(.x, No = "Unknown")
  ))

# Handle rare levels in SES variables
ses_vars_to_check <- c("birthcountry_cat", "region", "education_area",
                       "education_length", "occupational_status")

for (var in ses_vars_to_check) {
  if (var %in% names(target_population) && is.factor(target_population[[var]])) {
    trial_counts <- table(trial_data[[var]], useNA = "ifany")
    rare          <- names(trial_counts)[trial_counts < 10 & trial_counts > 0]
    
    if (length(rare) > 0) {
      cat(paste0("\nHandling rare levels in ", var, ": ", paste(rare, collapse = ", "), "\n"))
      
      if (var == "birthcountry_cat") {
        target_population <- target_population %>%
          mutate(birthcountry_cat = fct_collapse(birthcountry_cat,
                                                 Other = rare[rare != "Missing"]))
      }
      if (var == "region") {
        target_population <- target_population %>%
          mutate(region = fct_collapse(region,
                                       Missing = rare[rare != "Missing"]))
      }
    }
  }
}

# Recode missing birth country to Sweden (reference category)
target_population <- target_population %>%
  mutate(birthcountry_cat = case_when(
    birthcountry_cat == "Missing" ~ "Sweden",
    TRUE ~ as.character(birthcountry_cat)
  )) %>%
  mutate(birthcountry_cat = factor(birthcountry_cat,
                                   levels = c("Sweden", "Other Nordic countries",
                                              "Europe excluding Nordics",
                                              "North and South America", "Other")))

# =============================================================================
# STEP 4: Create analysis indicators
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
# STEP 5: Expand to weekly long format for discrete-time survival analysis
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