# =============================================================================
# TASTE Generalizability Analysis — 03_cr_eligibility.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Project:
#   Extending inferences from a randomized trial to its nested population:
#   a methodological illustration of coronary thrombus aspiration
#
# Purpose:
#   Defines the target population by applying the TASTE trial eligibility
#   criteria to non-randomised SCAAR patients, then combining them with
#   trial participants to form the full analysis dataset. Also collapses
#   rare factor levels in the trial subset to ensure stable model fitting.
#
#   Eligibility criteria applied to non-randomised patients:
#     1. TASTE trial study period (15 June 2010 – 25 March 2013)
#     2. STEMI diagnosis (indication code 3)
#     3. Age >= 18 years at time of PCI
#     4. Survived at least 1 day after PCI
#     5. Planned PCI (PCI.decision code 9)
#     6. Swedish PCI centre
#     7. No emergency CABG or major lab complications during PCI
#     8. >= 50% stenosis in culprit artery (angiography.finding 2-8)
#
# Input:
#   taste               — cleaned trial dataset from 02_cr_trial.R
#
# Output:
#   target_population   — combined dataset of trial participants and
#                         eligible non-randomised patients
#
# Dependencies:
#   01_functions.R
#
# Called by: 00_master.R
# =============================================================================

# Step 0: Ensure date variables are in proper format
taste <- taste %>%
  mutate(
    PCI.date      = as.Date(PCI.date),
    survival.time = as.numeric(survival.time)
  )

# Step 1-9: Build eligible non-randomised population
eligible_population <- taste %>%
  
  # Step 1: Exclude TASTE trial participants (keep only non-randomised individuals)
  filter(enrol == "Not randomised") %>%
  
  # Step 2: Restrict to TASTE trial study period (June 15, 2010 – March 25, 2013)
  filter(PCI.date >= as.Date("2010-06-15") & PCI.date <= as.Date("2013-03-25")) %>%
  
  # Step 3: Include only patients with STEMI diagnosis (indication code 3)
  filter(indication == 3) %>%
  
  # Step 4: Include only adults (age >= 18 years at time of PCI)
  filter(age >= 18) %>%
  
  # Step 5: Exclude patients who died on the same day as PCI (must survive at least 1 day)
  filter(is.na(survival.time) | survival.time > 0) %>%
  
  # Step 6: Include only patients who underwent planned PCI (PCI.decision code 9)
  filter(PCI.decision == 9) %>%
  
  # Step 7: Include only procedures performed at Swedish PCI centers
  filter(!centre %in% c("DE10000PCI", "IS10000PCI")) %>%
  
  # Step 8: Exclude patients with emergency CABG or major lab complications during PCI
  filter(lab.complication == "No") %>%
  
  # Step 9: Include only patients with >= 50% stenosis in culprit artery
  filter(angiography.finding %in% c(2, 3, 4, 5, 6, 7, 8))

# Step 10: Select trial participants
trial_participants <- taste %>%
  filter(enrol == "Randomised")

# Step 11: Combine eligible non-randomised population with trial participants
target_population <- bind_rows(eligible_population, trial_participants)

# Step 12: Collapse rare factor levels in trial subset
# Rare levels (< 10 observations in the trial) can cause instability in
# propensity score and outcome models. Identified and collapsed here.
trial_data <- target_population %>% filter(enrol == "Randomised")

# Collapse Normal and Missing into "1 vessel" for angiography
target_population <- target_population %>%
  mutate(
    angiography.finding = fct_recode(angiography.finding,
                                     `1 vessel` = "Normal",
                                     `1 vessel` = "Missing")
  )

# Recode Unknown to No for medication variables
target_population <- target_population %>%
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
    rare         <- names(trial_counts)[trial_counts < 10 & trial_counts > 0]
    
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