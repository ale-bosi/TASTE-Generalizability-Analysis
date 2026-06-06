# =============================================================================
# TASTE Generalizability Analysis — 04_cr_lisa.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Project:
#   Extending inferences from a randomized trial to its nested population:
#   a methodological illustration of coronary thrombus aspiration
#
# Purpose:
#   Loads and processes socioeconomic status (SES) variables from Swedish
#   national registers for the target population. Data sources include:
#   civil status, birth country, LISA (income, employment, family structure,
#   region), migration, education, and occupation registers (SCB).
#   All variables are formatted and linked to the target population by lopnr.
#
# Functions defined in 01_functions.R used here:
#   load_yearly_data()   — loads yearly SAS files and combines them
#   func_formatting()    — formats all SES variables for a given population
#
# Input:
#   target_population   — dataset created in 03_cr_eligibility.R
#   Swedish register data (civil status, LISA, birth country, migration,
#   education, occupation) — internal KI servers, not publicly available
#
# Output:
#   target_population   — extended with final SES variables
#
# Note:
#   Raw data paths point to internal KI servers and are not publicly available.
#   The analysis uses Swedish national health register data (LISA, SCB)
#   which are subject to data sharing restrictions.
#
# Called by: 00_master.R
# =============================================================================

#-------------------------------------------------------------------------------
# 1. DEFINE STUDY POPULATION
#-------------------------------------------------------------------------------

target_population <- target_population %>%
  mutate(
    PCI.date       = as.Date(PCI.date),
    year_interdat  = year(PCI.date)
  ) %>%
  filter(PCI.date >= as.Date("2010-06-15") & PCI.date <= as.Date("2013-03-25"))

#-------------------------------------------------------------------------------
# 2. DATA LOADING
#-------------------------------------------------------------------------------

# Civil status data (1990-2016)
years_civil      <- 1990:2016
file_names_civil <- paste0("W:/C6_Berglund/data/rawdata/SCB TASTE/taste_lev_civil_", years_civil, ".sas7bdat")

data_list_civil <- map2(file_names_civil, years_civil, ~ {
  read_sas(.x) %>% mutate(year = .y)
})

cr_civil <- bind_rows(data_list_civil) %>%
  rename_all(tolower) %>%
  select(lopnr, civil, year)

# Birth country data
cr_birthcountry <- read_sas("W:/C6_Berglund/data/rawdata/SCB TASTE/FodLand 2024-11-29/taste_lev_fodland_eu27_2020.sas7bdat") %>%
  rename_all(tolower) %>%
  select(lopnr, fodgreg5)

# Region and urbanization data
region_size <- read_sas("W:/C6_Berglund/data/rawdata/SCB VALIDATE/degurba.sas7bdat") %>%
  rename_all(tolower)

# LISA data (1990-2018)
cr_lisa <- load_yearly_data("taste_lev_lisa", 1990:2018, "W:/C6_Berglund/data/rawdata/SCB TASTE") %>%
  relocate(year, .after = lopnr) %>%
  mutate_if(is.character, ~ na_if(., "")) %>%
  left_join(select(region_size, kommun, degurba_code), by = "kommun")

# Migration data
cr_migration <- read_sas("W:/C6_Berglund/data/rawdata/SCB TASTE/Migrationer_240926/taste_lev_migr_240926.sas7bdat") %>%
  rename_all(tolower) %>%
  mutate_if(is.character, ~ na_if(., "")) %>%
  select(-varldsdelnamn) %>%
  filter(datum != "19420000") %>%
  mutate(migration_date = ymd(datum))

# Education and occupation data (1990-2022)
years_education      <- 1990:2022
file_names_education <- paste0("W:/C6_Berglund/data/rawdata/SCB TASTE/TASTE_Utbildning/taste_lev_lisa_", years_education, ".sas7bdat")

data_list_education <- map2(file_names_education, years_education, ~ {
  read_sas(.x) %>% mutate(year = .y)
})

cr_lisa_utbildning <- bind_rows(data_list_education) %>%
  mutate_if(is.character, ~ na_if(., "")) %>%
  mutate(across(everything(), ~ ifelse(grepl("^\\*", .), NA, .)))

# Education dataset
cr_lisa_education <- cr_lisa_utbildning %>%
  mutate(sun2000niva_old_complete = coalesce(Sun2000niva_old, Sun2000niva_Old,
                                             Sun2000Niva_old, Sun2020Niva_Old)) %>%
  select(LopNr, year, sun2000niva_old_complete, Sun2000Inr) %>%
  rename_all(tolower) %>%
  filter(!is.na(sun2000niva_old_complete) | !is.na(sun2000inr))

# Occupation dataset
cr_lisa_ssyk <- cr_lisa_utbildning %>%
  mutate(
    SsykAr        = as.numeric(SsykAr),
    yseg_complete = coalesce(YSEG, YSeG)
  ) %>%
  filter(is.na(SsykAr) | SsykAr <= year) %>%
  select(LopNr, year, Ssyk3, yseg_complete) %>%
  filter(!is.na(Ssyk3) | !is.na(yseg_complete)) %>%
  rename_all(tolower)

# Combine into list
cr_data <- list(
  cr_civil            = cr_civil,
  cr_birthcountry     = cr_birthcountry,
  cr_lisa             = cr_lisa,
  cr_migration        = cr_migration,
  cr_lisa_education   = cr_lisa_education,
  cr_lisa_ssyk        = cr_lisa_ssyk
)

# Clean up intermediate objects
rm(data_list_civil, data_list_education, cr_lisa_utbildning, region_size)

#-------------------------------------------------------------------------------
# 3. APPLY FORMATTING AND CREATE FINAL DATASET
#-------------------------------------------------------------------------------

# Apply formatting function (defined in 01_functions.R)
cr_covariate <- func_formatting(cr_data, target_population)

# Join all SES data to target population
target_population <- target_population %>%
  left_join(cr_covariate$cr_civil_formatted,          by = "lopnr") %>%
  left_join(cr_covariate$cr_birthcountry_formatted,   by = "lopnr") %>%
  left_join(cr_covariate$cr_lisa_formatted,           by = "lopnr") %>%
  left_join(cr_covariate$cr_migration_formatted,      by = "lopnr") %>%
  left_join(cr_covariate$cr_lisa_education_formatted, by = "lopnr") %>%
  left_join(cr_covariate$cr_lisa_ssyk_formatted,      by = "lopnr")

#-------------------------------------------------------------------------------
# 4. CREATE FINAL CATEGORICAL VARIABLES (Table 1 format)
#-------------------------------------------------------------------------------

target_population <- target_population %>%
  mutate(
    # Demographics and migration
    birthcountry_cat = case_when(
      birthcountry_cat == 1 ~ "Sweden",
      birthcountry_cat == 2 ~ "Other Nordic countries",
      birthcountry_cat == 3 ~ "Europe excluding Nordics",
      birthcountry_cat == 4 ~ "North and South America",
      birthcountry_cat == 5 ~ "Other",
      TRUE ~ NA_character_
    ),
    migration_3ybefore = case_when(
      migration_3ybefore == 1 ~ "Yes",
      TRUE ~ "No"
    ),
    
    # Geographic
    region = case_when(
      baseline_swedish_region == 1 ~ "Stockholm",
      baseline_swedish_region == 2 ~ "Uppsala",
      baseline_swedish_region == 3 ~ "Linkoping",
      baseline_swedish_region == 4 ~ "Lund-Malmo",
      baseline_swedish_region == 5 ~ "Gothenburg",
      TRUE ~ NA_character_
    ),
    degurba_code = case_when(
      baseline_degurba_code == 1 ~ "Most urbanised",
      baseline_degurba_code == 2 ~ "Mid urbanised",
      baseline_degurba_code == 3 ~ "Least urbanised",
      TRUE ~ NA_character_
    ),
    moved_year_before = case_when(
      moved_year_before == 1 ~ "Yes",
      TRUE ~ "No"
    ),
    
    # Family structure
    family_position = case_when(
      baseline_family_overall == 1 ~ "Single",
      baseline_family_overall == 2 ~ "Single parent",
      baseline_family_overall == 3 ~ "Married, cohabiting, or in a partnership",
      baseline_family_overall == 4 ~ "Unknown",
      TRUE ~ NA_character_
    ),
    separation_widow_3y = case_when(
      separation_widow_3y == 1 ~ "Yes",
      TRUE ~ "No"
    ),
    
    # Education
    education_area = case_when(
      baseline_education_cat == 1 ~ "General education",
      baseline_education_cat == 2 ~ "Social sciences",
      baseline_education_cat == 3 ~ "Science, technology, agriculture, health and social care",
      baseline_education_cat == 4 ~ "Services",
      TRUE ~ NA_character_
    ),
    education_length = case_when(
      baseline_education_length == 1 ~ "Primary education <=9yrs",
      baseline_education_length == 2 ~ "Secondary education <=3yrs",
      baseline_education_length == 3 ~ "Tertiary education </>3yrs",
      TRUE ~ NA_character_
    ),
    
    # Employment and income
    occupational_status = case_when(
      baseline_yseg_cat == 1 ~ "Senior Officials, managers and professionals",
      baseline_yseg_cat == 2 ~ "Small business owners and farmers",
      baseline_yseg_cat == 3 ~ "Supervisors, technicians and skilled manual workers",
      baseline_yseg_cat == 4 ~ "Office employees and skilled workers in trade, services, and care",
      baseline_yseg_cat == 5 ~ "Other manual worker",
      baseline_yseg_cat == 6 ~ "No occupational status or unemployed",
      TRUE ~ NA_character_
    ),
    unemployed_3ybefore = case_when(
      unemployed_3ybefore == 1 ~ "Yes",
      TRUE ~ "No"
    ),
    income_disposable_q5 = case_when(
      income_disposable_3ymean_q5 == 1 ~ "1",
      income_disposable_3ymean_q5 == 2 ~ "2",
      income_disposable_3ymean_q5 == 3 ~ "3",
      income_disposable_3ymean_q5 == 4 ~ "4",
      income_disposable_3ymean_q5 == 5 ~ "5",
      TRUE ~ NA_character_
    )
  )

#-------------------------------------------------------------------------------
# 5. HANDLE MISSING VALUES AND CREATE FACTORS
#-------------------------------------------------------------------------------

target_population <- target_population %>%
  mutate(
    birthcountry_cat    = ifelse(is.na(birthcountry_cat),    "Missing", birthcountry_cat),
    migration_3ybefore  = ifelse(is.na(migration_3ybefore),  "No",      migration_3ybefore),
    region              = ifelse(is.na(region),              "Missing", region),
    degurba_code        = ifelse(is.na(degurba_code),        "Missing", degurba_code),
    moved_year_before   = ifelse(is.na(moved_year_before),   "No",      moved_year_before),
    family_position     = ifelse(is.na(family_position),     "Missing", family_position),
    separation_widow_3y = ifelse(is.na(separation_widow_3y), "Missing", separation_widow_3y),
    education_area      = ifelse(is.na(education_area),      "Missing", education_area),
    education_length    = ifelse(is.na(education_length),    "Missing", education_length),
    occupational_status = ifelse(is.na(occupational_status), "Missing", occupational_status),
    unemployed_3ybefore = ifelse(is.na(unemployed_3ybefore), "Missing", unemployed_3ybefore),
    income_disposable_q5 = ifelse(is.na(income_disposable_q5), "Missing", income_disposable_q5)
  ) %>%
  mutate(
    birthcountry_cat    = factor(birthcountry_cat,    levels = c("Sweden", "Other Nordic countries", "Europe excluding Nordics", "North and South America", "Other", "Missing")),
    migration_3ybefore  = factor(migration_3ybefore,  levels = c("No", "Yes")),
    region              = factor(region,              levels = c("Stockholm", "Uppsala", "Linkoping", "Lund-Malmo", "Gothenburg", "Missing")),
    degurba_code        = factor(degurba_code,        levels = c("Most urbanised", "Mid urbanised", "Least urbanised", "Missing")),
    moved_year_before   = factor(moved_year_before,   levels = c("No", "Yes")),
    family_position     = factor(family_position,     levels = c("Single", "Single parent", "Married, cohabiting, or in a partnership", "Unknown", "Missing")),
    separation_widow_3y = factor(separation_widow_3y, levels = c("No", "Yes", "Missing")),
    education_area      = factor(education_area,      levels = c("General education", "Social sciences", "Science, technology, agriculture, health and social care", "Services", "Missing")),
    education_length    = factor(education_length,    levels = c("Primary education <=9yrs", "Secondary education <=3yrs", "Tertiary education </>3yrs", "Missing")),
    occupational_status = factor(occupational_status, levels = c("Senior Officials, managers and professionals", "Small business owners and farmers", "Supervisors, technicians and skilled manual workers", "Office employees and skilled workers in trade, services, and care", "Other manual worker", "No occupational status or unemployed", "Missing")),
    unemployed_3ybefore = factor(unemployed_3ybefore, levels = c("No", "Yes", "Missing")),
    income_disposable_q5 = factor(income_disposable_q5, levels = c("1", "2", "3", "4", "5", "Missing"))
  )

#-------------------------------------------------------------------------------
# 6. CLEAN DATASET — REMOVE INTERMEDIATE VARIABLES
#-------------------------------------------------------------------------------

intermediate_variables <- c(
  "baseline_civil_status", "separation_3y", "widow_3y",
  "baseline_family_position", "baseline_family_type", "baseline_family_overall",
  "baseline_region", "baseline_swedish_region", "baseline_degurba_code",
  "baseline_education_length", "baseline_education_level", "baseline_education_cat",
  "baseline_employmentstatus", "baseline_yseg", "baseline_yseg_cat",
  "baseline_ssyk3_value", "income_disposable_3ymean_q5",
  "income_disposable_family_3ymean", "income_disposable_family_3ymean_q5",
  "income_disposable_cu_3ymean", "income_disposable_cu_3ymean_q5"
)

target_population <- target_population %>%
  select(-any_of(intermediate_variables))

# Clean up environment
rm(list = setdiff(ls(), "target_population"))