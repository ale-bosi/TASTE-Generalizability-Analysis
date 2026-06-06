# =============================================================================
# TASTE Generalizability Analysis — 02_cr_trial.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Project:
#   Extending inferences from a randomized trial to its nested population:
#   a methodological illustration of coronary thrombus aspiration
#
# Purpose:
#   Cleans and prepares the TASTE trial dataset from raw SAS files.
#   Steps include: variable selection and renaming, creation of derived
#   variables (BMI categories, medication indicators, lab complications),
#   factor conversion, linkage with LopNr identifier, exclusion of
#   individuals with zero follow-up time or from non-Swedish centres,
#   and recoding of angiography findings and previous procedure variables.
#
# Input:
#   taste.data      — raw TASTE trial data (SCAAR+)
#   taste_lopnr     — LopNr linkage file
#
# Output:
#   taste           — cleaned trial dataset
#
# Dependencies:
#   01_functions.R
#
# Called by: 00_master.R
# =============================================================================

taste <- taste.data %>%
  # Step 1: Select relevant variables
  dplyr::select(
    patno, FAS, interdat, indikation, rndgroup, adjtromb,
    dead, d_surv_time, dead1Y,
    d_age_angiopci, d_gender, centreid,
    diabetes, bmi2, smoking_status, hyperlip,
    hyperton, tidinf, tidcabg, tidpci,
    fynd,
    trofore, tround, warfore, warund,
    asafore, asaund, clofore, clound,
    prafore, praund, hepfore, hepund,
    enofore, enound, fonfore, fonund,
    annfore, annund, bivfore, bivund,
    abcfore, abcund, eptfore, eptund,
    tirfore, tirund,
    sticktid, SYMPTOM_ONSET_DATE, SYMPTOM_ONSET_TIME,
    prehospital_ecg_date, prehospital_ecg_time,
    killipklass, primbes, labakutcabg, d_labkomp,
    pid
  ) %>%
  
  # Step 2: Rename variables to human-readable names
  rename(
    ID                  = patno,
    PCI.date            = interdat,
    indication          = indikation,
    treat.assigned      = rndgroup,
    treat.received      = adjtromb,
    death               = dead,
    survival.time       = d_surv_time,
    death_within_1yr    = dead1Y,
    age                 = d_age_angiopci,
    sex                 = d_gender,
    centre              = centreid,
    BMI                 = bmi2,
    smoking.status      = smoking_status,
    hyperlipidemia      = hyperlip,
    hypertension        = hyperton,
    previous.MI         = tidinf,
    previous.PCI        = tidpci,
    previous.CABG       = tidcabg,
    angiography.finding = fynd,
    puncture.time       = sticktid,
    symptom.onset.date  = SYMPTOM_ONSET_DATE,
    symptom.onset.time  = SYMPTOM_ONSET_TIME,
    ECG.date            = prehospital_ecg_date,
    ECG.time            = prehospital_ecg_time,
    killip              = killipklass,
    PCI.decision        = primbes
  ) %>%
  
  # Step 3: Create derived variables
  mutate(
    # Randomisation indicator
    enrol = ifelse(is.na(FAS), 0, 1),
    
    # BMI categories (WHO classification)
    BMI.cat = ifelse(is.na(BMI), "Unknown",
                     ifelse(BMI >= 30, "Obesity",
                            ifelse(BMI >= 25, "Overweight",
                                   ifelse(BMI >= 18.5, "Normal", "Underweight")))),
    
    # Laboratory complication: either acute CABG or other lab complication
    lab.complication = ifelse(labakutcabg == 0 & d_labkomp == 0, 0, 1),
    
    # Medication indicators: combine pre- and peri-procedural use
    thrombolysis        = combine.fore.und(trofore, tround),
    warfarine           = combine.fore.und(warfore, warund),
    aspirine            = combine.fore.und(asafore, asaund),
    clopidogrel         = combine.fore.und(clofore, clound),
    prasugrel           = combine.fore.und(prafore, praund),
    heparine            = combine.fore.und(hepfore, hepund),
    bivalirudin         = combine.fore.und(bivfore, bivund),
    
    # Low molecular weight heparin (enoxaparin, fondaparinux, other)
    low.heparine = ifelse(
      enofore == 0 & fonfore == 0 & annfore == 0 &
        enound == 0 & fonund == 0 & annund == 0, 0,
      ifelse(enofore == 1 | fonfore == 1 | annfore == 1 |
               enound == 1 | fonund == 1 | annund == 1, 1, 9)
    ),
    
    # Glycoprotein IIb/IIIa inhibitors (abciximab, eptifibatide, tirofiban)
    glycoprotein.inhibitors = ifelse(
      abcfore == 0 & eptfore == 0 & tirfore == 0 &
        abcund == 0 & eptund == 0 & tirund == 0, 0,
      ifelse(abcfore == 1 | eptfore == 1 | tirfore == 1 |
               abcund == 1 | eptund == 1 | tirund == 1, 1, 9)
    )
  ) %>%
  
  # Step 4: Convert variables to factors with standardized levels
  mutate(
    ID               = as_factor(ID),
    enrol            = factor(enrol, labels = c("Not randomised", "Randomised")),
    treat.assigned   = factor(treat.assigned, labels = c("Not randomised", "Control", "Intervention")),
    treat.received   = factor(treat.received, labels = c("Control", "Intervention")),
    death            = factor(death, labels = c("No", "Yes")),
    death_within_1yr = factor(death_within_1yr, labels = c("No", "Yes")),
    indication       = as_factor(indication),
    sex              = factor(sex, labels = c("Male", "Female")),
    smoking.status   = factor(smoking.status, labels = c("Never", "Former", "Current", "Unknown")),
    BMI.cat          = as_factor(BMI.cat),
    killip           = factor(killip, labels = c("Killip I", "Killip II", "Killip III", "Killip IV", "Unknown")),
    lab.complication = factor(lab.complication, levels = c(0, 1), labels = c("No", "Yes")),
    across(c(diabetes, hyperlipidemia, hypertension,
             previous.MI, previous.CABG, previous.PCI,
             thrombolysis, warfarine, aspirine, clopidogrel,
             prasugrel, heparine, bivalirudin,
             low.heparine, glycoprotein.inhibitors),
           convert.factor)
  ) %>%
  
  replace_na(list(killip = "Unknown")) %>%
  
  # Step 5: Remove raw medication columns (now captured in derived variables)
  dplyr::select(-FAS, -trofore, -tround, -warfore, -warund,
                -asafore, -asaund, -clofore, -clound,
                -prafore, -praund, -hepfore, -hepund,
                -bivfore, -bivund, -enofore, -enound,
                -fonfore, -fonund, -annfore, -annund,
                -abcfore, -abcund, -eptfore, -eptund,
                -tirfore, -tirund, -labakutcabg, -d_labkomp) %>%
  
  # Step 6: Link with national LopNr identifier and remove SAS labels
  left_join(taste_lopnr, by = "pid") %>%
  rename(lopnr = LopNr) %>%
  select(lopnr, everything(), -pid) %>%
  mutate(across(everything(), ~ zap_label(.))) %>%
  
  # Step 7: Exclude individuals with zero follow-up time
  # Follow-up begins the day AFTER PCI — individuals who died on day 0
  # or had no follow-up are excluded entirely
  {
    n_before        <- nrow(.)
    n_excluded_day0 <- sum(.$enrol == "Randomised" & .$survival.time == 0, na.rm = TRUE)
    result          <- filter(., !(enrol == "Randomised" & survival.time == 0))
    cat(sprintf("\nExcluded %d randomised individuals with survival.time = 0\n", n_excluded_day0))
    cat(sprintf("(This includes deaths on day 0 and immediate dropouts)\n"))
    cat(sprintf("Dataset size: %d -> %d\n", n_before, nrow(result)))
    result
  }

# Step 8: Exclude non-Swedish centres
# SES data (LISA register) is only available for Swedish centres
taste <- taste %>%
  {
    n_before           <- nrow(.)
    result             <- filter(., grepl("^SE", centre))
    n_excluded_nonSE   <- n_before - nrow(result)
    cat(sprintf("\nExcluded %d individuals from non-Swedish centres\n", n_excluded_nonSE))
    cat(sprintf("Dataset size: %d -> %d\n", n_before, nrow(result)))
    result
  }

# Step 9: Recode clinical variables
# Angiography findings into interpretable categories
taste <- taste %>%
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
taste <- taste %>%
  mutate(across(c(previous.CABG, previous.MI, previous.PCI),
                ~ fct_explicit_na(.x, na_level = "Unknown"))) %>%
  mutate(across(c(previous.CABG, previous.MI, previous.PCI),
                ~ if_else((is.na(.x) | .x == "Unknown"), "No", as.character(.x)))) %>%
  mutate(across(c(previous.CABG, previous.MI, previous.PCI),
                ~ factor(.x, levels = c("No", "Yes"))))