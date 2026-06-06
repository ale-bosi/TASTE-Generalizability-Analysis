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
#   trial participants to form the full analysis dataset.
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