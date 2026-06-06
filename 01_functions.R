# =============================================================================
# TASTE Generalizability Analysis — 01_functions.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Purpose:
#   Defines all reusable functions used across the analysis pipeline.
#   This script must be sourced before any other script in the pipeline.
#   Functions are grouped by domain: data cleaning, SMD calculation,
#   causal inference (g-formula, IPW), survival curves, and utilities.
#
# Called by: 00_master.R
# =============================================================================


# =============================================================================
# 1. DATA CLEANING FUNCTIONS
# =============================================================================

#' Combine paired medication variables (*_fore and *_und) into a single
#' indicator, as advised by clinical collaborators.
#'
#' @param fore  Numeric. Pre-procedural medication indicator (0/1/NA).
#' @param und   Numeric. Peri-procedural medication indicator (0/1/NA).
#' @return      Integer. 0 = not used, 1 = used, 9 = unknown.
combine.fore.und <- function(fore, und) {
  return(ifelse(
    fore == 0 & und == 0, 0,
    ifelse(fore == 1 | und == 1, 1,
           9)
  ))
}


#' Convert a numeric variable to a factor with standardized levels.
#' Assumes input coded as 1 = Yes, 2 = No, 9 and/or NA = Unknown.
#' If the variable has more than 2 unique values (i.e. includes unknowns),
#' returns a three-level factor (Yes / No / Unknown) with NAs recoded as
#' "Unknown". Otherwise returns a two-level factor (No / Yes).
#'
#' @param x  Numeric vector coded as 1/2/9/NA.
#' @return   Factor with levels Yes/No or Yes/No/Unknown.
convert.factor <- function(x) {
  if (length(table(x)) > 2) {
    new.x <- factor(x, labels = c("No", "Yes", "Unknown"))
    new.x[is.na(new.x)] <- "Unknown"
    new.x <- factor(new.x, levels = c("Yes", "No", "Unknown"))
  } else {
    new.x <- factor(x, labels = c("No", "Yes"))
  }
  return(new.x)
}


#' Load yearly SAS data files and combine into a single dataframe.
#' Used for loading longitudinal register data (e.g. LISA, civil status)
#' stored as one file per calendar year.
#'
#' @param prefix  Character. File name prefix (e.g. "taste_lev_lisa").
#' @param years   Integer vector. Years to load (e.g. 1990:2018).
#' @param path    Character. Directory path containing the files.
#' @return        Dataframe with all years combined and a 'year' column added.
load_yearly_data <- function(prefix, years, path) {
  file_paths <- paste0(path, "/", prefix, "_", years, ".sas7bdat")
  map2_dfr(file_paths, years, ~ {
    read_sas(.x) %>%
      mutate(year = .y) %>%
      rename_all(tolower)
  })
}


#' Format socioeconomic status (SES) variables from Swedish national registers
#' for a given study population. Processes civil status, birth country, LISA
#' (income, employment, family structure, region), migration, education, and
#' occupation data. All variables are derived using the 3 years prior to the
#' index date (PCI date).
#'
#' @param input_data   Named list of register dataframes (cr_civil,
#'                     cr_birthcountry, cr_lisa, cr_migration,
#'                     cr_lisa_education, cr_lisa_ssyk).
#' @param cr_inclusion Dataframe of the study population with columns:
#'                     lopnr, year_interdat.
#' @return             Named list of formatted dataframes, one per data source,
#'                     ready for left_join to the study population.
func_formatting <- function(input_data, cr_inclusion) {
  
  cr_data <- input_data
  
  # --- Civil status ---
  cr_civil_formatted <- cr_inclusion %>%
    select(lopnr, year_interdat) %>%
    left_join(cr_data$cr_civil, by = "lopnr") %>%
    mutate(civil_status = case_when(
      civil == "OG" ~ 1,  # Single
      civil == "G"  ~ 2,  # Married
      civil == "RP" ~ 2,  # Registered partner -> combine with married
      civil == "SP" ~ 3,  # Separated partner  -> combine with divorced
      civil == "S"  ~ 3,  # Divorced
      civil == "Ä"  ~ 4,  # Widow              -> combine with surviving partner
      civil == "EP" ~ 4   # Surviving partner
    )) %>%
    filter(year < year_interdat, year_interdat - year <= 3) %>%
    group_by(lopnr, year) %>%
    mutate(status_discrepancy = n_distinct(civil_status) > 1) %>%
    ungroup() %>%
    select(-status_discrepancy) %>%
    group_by(lopnr) %>%
    mutate(baseline_civil_status = civil_status[which.min(abs(year - year_interdat))]) %>%
    arrange(lopnr, year) %>%
    mutate(
      separation_3y = ifelse(lag(civil_status) == 2 & civil_status == 3, 1, NA),
      widow_3y      = ifelse(lag(civil_status) == 2 & civil_status == 4, 1, NA)
    ) %>%
    summarise(
      baseline_civil_status = first(baseline_civil_status),
      separation_3y = case_when(
        any(separation_3y == 1, na.rm = TRUE)    ~ 1,
        is.na(first(baseline_civil_status))       ~ NA_real_,
        TRUE                                      ~ 0
      ),
      widow_3y = case_when(
        any(widow_3y == 1, na.rm = TRUE)          ~ 1,
        is.na(first(baseline_civil_status))       ~ NA_real_,
        TRUE                                      ~ 0
      ),
      .groups = "drop"
    ) %>%
    mutate(separation_widow_3y = case_when(
      separation_3y == 1 | widow_3y == 1  ~ 1,
      is.na(baseline_civil_status)        ~ NA_real_,
      TRUE                                ~ 0
    )) %>%
    select(lopnr, baseline_civil_status, separation_3y, widow_3y, separation_widow_3y)
  
  # --- Birth country ---
  cr_birthcountry_formatted <- cr_inclusion %>%
    select(lopnr) %>%
    left_join(cr_data$cr_birthcountry, by = "lopnr") %>%
    mutate(birthcountry_cat = case_when(
      fodgreg5 == "Sverige"                                              ~ 1,
      fodgreg5 == "Norden utom Sverige"                                 ~ 2,
      fodgreg5 %in% c("EU27 utom Norden",
                      "Europa utom EU27 och Norden")                    ~ 3,
      fodgreg5 %in% c("Nordamerika", "Sydamerika")                      ~ 4,
      fodgreg5 %in% c("Afrika", "Asien", "Sovjetunionen", "Oceanien")   ~ 5,
      fodgreg5 == "Okänt"                                               ~ NA_real_,
      TRUE                                                              ~ NA_real_
    )) %>%
    select(lopnr, birthcountry_cat)
  
  # --- LISA (family, region, income, employment) ---
  cr_lisa_formatted <- cr_inclusion %>%
    select(lopnr, year_interdat) %>%
    left_join(cr_data$cr_lisa, by = "lopnr") %>%
    filter(year < year_interdat, year_interdat - year <= 3) %>%
    mutate(
      income_disposable        = coalesce(dispink04, dispink),
      income_disposable_family = coalesce(dispinkfam04, dispinkfam),
      income_disposable_cu     = coalesce(dispinkke04, (dispinkfam / konsviktf))
    ) %>%
    select(-starts_with("disp"), -konsviktf, -konsviktf04) %>%
    mutate(employment_status = as.numeric(coalesce(syssstat11, syssstatj,
                                                   syssstat, syssstatg))) %>%
    select(-starts_with("sysss")) %>%
    group_by(lopnr) %>%
    mutate(
      income_disposable_3ymean        = mean(income_disposable,        na.rm = TRUE),
      income_disposable_family_3ymean = mean(income_disposable_family, na.rm = TRUE),
      income_disposable_cu_3ymean     = mean(income_disposable_cu,     na.rm = TRUE),
      unemployed_3ybefore = ifelse(sum(alosdag, na.rm = TRUE) >= 1, 1, 0),
      family_position = case_when(
        grepl("^1", famstf) ~ 1,  # Married/cohabiting/partnership
        grepl("^2", famstf) ~ 2,  # Single w. children
        grepl("^3", famstf) ~ 3,  # Child to 1/2 parent(s)
        grepl("^4", famstf) ~ 4,  # Other single
        grepl("^0", famstf) ~ 5,  # Unknown
        TRUE                ~ NA_real_
      ),
      family_overall = case_when(
        family_position == 4 ~ 1,  # Single
        family_position == 3 ~ 1,
        family_position == 2 ~ 2,  # Single parent
        family_position == 1 ~ 3,  # Married/cohabiting
        family_position == 5 ~ 4   # Unknown
      ),
      family_type = case_when(
        family_position == 1 & famtypf %in% c(11, 21)          ~ 1,
        family_position == 1 & famtypf %in% c(12, 13, 22, 23)  ~ 2,
        family_position == 2 & famtypf %in% c(31, 32, 41, 42)  ~ 3,
        family_position == 3 & famtypf >= 12 & famtypf <= 42   ~ 4,
        family_position == 4 & famtypf == 50                    ~ 5,
        family_position == 5 & famtypf == 0                     ~ 6,
        TRUE                                                     ~ NA_real_
      ),
      region_number = substr(kommun, 1, 2),
      region = case_when(
        region_number == "01" ~ 1,  region_number == "03" ~ 2,
        region_number == "04" ~ 3,  region_number == "05" ~ 4,
        region_number == "06" ~ 5,  region_number == "07" ~ 6,
        region_number == "08" ~ 7,  region_number == "09" ~ 8,
        region_number == "10" ~ 9,  region_number == "12" ~ 10,
        region_number == "13" ~ 11, region_number == "14" ~ 12,
        region_number == "17" ~ 13, region_number == "18" ~ 14,
        region_number == "19" ~ 15, region_number == "20" ~ 16,
        region_number == "21" ~ 17, region_number == "22" ~ 18,
        region_number == "23" ~ 19, region_number == "24" ~ 20,
        region_number == "25" ~ 21, TRUE                  ~ NA_real_
      ),
      swedish_region = case_when(
        substr(kommun, 1, 2) %in% c("01", "09")                              ~ 1,
        substr(kommun, 1, 2) %in% c("03","04","17","18","19","20","21")       ~ 2,
        substr(kommun, 1, 2) %in% c("05","06","08")                           ~ 3,
        substr(kommun, 1, 2) %in% c("07","10","11","12") |
          kommun %in% c("1315","1380","1381")                                 ~ 4,
        substr(kommun, 1, 2) %in% c("14","15","16") |
          kommun %in% c("1382","1383","1384") |
          substr(kommun, 1, 2) %in% c("22","23","24","25")                    ~ 5,
        TRUE                                                                   ~ NA_real_
      ),
      baseline_family_position   = family_position[which.min(abs(year - year_interdat))],
      baseline_family_overall    = family_overall[which.min(abs(year - year_interdat))],
      baseline_family_type       = family_type[which.min(abs(year - year_interdat))],
      baseline_region            = region[which.min(abs(year - year_interdat))],
      baseline_swedish_region    = swedish_region[which.min(abs(year - year_interdat))],
      baseline_degurba_code      = degurba_code[which.min(abs(year - year_interdat))],
      baseline_employmentstatus  = employment_status[which.min(abs(year - year_interdat))],
      moves_year_before          = antflyttkommun[which.min(abs(year - year_interdat))],
      moved_year_before          = ifelse(moves_year_before >= 1, 1, moves_year_before)
    ) %>%
    slice(1) %>%
    ungroup() %>%
    select(lopnr, baseline_family_position, baseline_family_type,
           baseline_region, baseline_family_overall, baseline_swedish_region,
           baseline_degurba_code, moved_year_before, unemployed_3ybefore,
           income_disposable_3ymean, income_disposable_family_3ymean,
           income_disposable_cu_3ymean, baseline_employmentstatus) %>%
    mutate(
      income_disposable_3ymean_q5        = ntile(income_disposable_3ymean, 5),
      income_disposable_family_3ymean_q5 = ntile(income_disposable_family_3ymean, 5),
      income_disposable_cu_3ymean_q5     = ntile(income_disposable_cu_3ymean, 5)
    )
  
  # --- Migration ---
  cr_migration_formatted <- cr_inclusion %>%
    select(lopnr, year_interdat) %>%
    left_join(cr_data$cr_migration, by = "lopnr") %>%
    filter(!is.na(migration_date)) %>%
    mutate(migration_year = year(migration_date)) %>%
    filter(migration_year < year_interdat, year_interdat - migration_year <= 3) %>%
    filter(posttyp == "Inv") %>%
    group_by(lopnr) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(migration_3ybefore = 1) %>%
    select(lopnr, migration_3ybefore)
  
  # --- Education ---
  cr_lisa_education_formatted <- cr_inclusion %>%
    select(lopnr, year_interdat) %>%
    left_join(cr_data$cr_lisa_education, by = "lopnr") %>%
    filter(year < year_interdat, year_interdat - year <= 3) %>%
    mutate(
      education_length = case_when(
        sun2000niva_old_complete >= 1 & sun2000niva_old_complete <= 2 ~ 1,
        sun2000niva_old_complete >= 3 & sun2000niva_old_complete <= 4 ~ 2,
        sun2000niva_old_complete >= 5 & sun2000niva_old_complete <= 7 ~ 3,
        TRUE ~ NA_real_
      ),
      highest_education_level = case_when(
        grepl("^0", sun2000inr) ~ 0, grepl("^1", sun2000inr) ~ 1,
        grepl("^2", sun2000inr) ~ 2, grepl("^3", sun2000inr) ~ 3,
        grepl("^4", sun2000inr) ~ 4, grepl("^5", sun2000inr) ~ 5,
        grepl("^6", sun2000inr) ~ 6, grepl("^7", sun2000inr) ~ 7,
        grepl("^8", sun2000inr) ~ 8, TRUE ~ NA_real_
      ),
      highest_education_cat = case_when(
        highest_education_level == 0                       ~ 1,
        highest_education_level %in% c(1, 2, 3)           ~ 2,
        highest_education_level %in% c(4, 5, 6, 7)        ~ 3,
        highest_education_level == 8                       ~ 4,
        TRUE                                               ~ NA_real_
      )
    ) %>%
    group_by(lopnr) %>%
    mutate(
      baseline_education_length = education_length[which.min(abs(year - year_interdat))],
      baseline_education_level  = highest_education_level[which.min(abs(year - year_interdat))],
      baseline_education_cat    = highest_education_cat[which.min(abs(year - year_interdat))]
    ) %>%
    slice(1) %>%
    ungroup() %>%
    select(lopnr, baseline_education_length, baseline_education_level,
           baseline_education_cat)
  
  # --- Occupation ---
  cr_lisa_ssyk_formatted <- cr_inclusion %>%
    select(lopnr, year_interdat) %>%
    left_join(cr_data$cr_lisa_ssyk, by = "lopnr") %>%
    filter(year < year_interdat, year_interdat - year <= 3) %>%
    group_by(lopnr) %>%
    mutate(
      baseline_yseg  = yseg_complete[which.min(abs(year - year_interdat))],
      baseline_ssyk3 = ssyk3[which.min(abs(year - year_interdat))]
    ) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(
      baseline_yseg_cat = case_when(
        baseline_yseg %in% c("01", "02") ~ 1,
        baseline_yseg %in% c("04", "05") ~ 2,
        baseline_yseg %in% c("06", "08") ~ 3,
        baseline_yseg %in% c("03", "07") ~ 4,
        baseline_yseg == "09"            ~ 5,
        baseline_yseg == "10"            ~ 6,
        TRUE                             ~ NA_real_
      ),
      baseline_ssyk3_value = substr(baseline_ssyk3, 1, 1)
    ) %>%
    select(lopnr, baseline_yseg, baseline_yseg_cat, baseline_ssyk3_value)
  
  list(
    cr_civil_formatted         = cr_civil_formatted,
    cr_birthcountry_formatted  = cr_birthcountry_formatted,
    cr_lisa_formatted          = cr_lisa_formatted,
    cr_migration_formatted     = cr_migration_formatted,
    cr_lisa_education_formatted = cr_lisa_education_formatted,
    cr_lisa_ssyk_formatted     = cr_lisa_ssyk_formatted
  )
}


# =============================================================================
# 2. STANDARDIZED MEAN DIFFERENCE (SMD) FUNCTIONS
# =============================================================================

#' Calculate standardized mean difference (SMD) for a continuous variable
#' between two groups, using the pooled standard deviation.
#'
#' @param data       Dataframe.
#' @param var        Character. Name of the continuous variable.
#' @param group_var  Character. Name of the grouping variable.
#' @param group1     Value of group_var for the first group.
#' @param group2     Value of group_var for the second group.
#' @return           Numeric. Absolute SMD, or NA if a group is empty.
calculate_continuous_smd <- function(data, var, group_var, group1, group2) {
  group1_data <- data[data[[group_var]] == group1, var]
  group2_data <- data[data[[group_var]] == group2, var]
  
  group1_data <- group1_data[!is.na(group1_data)]
  group2_data <- group2_data[!is.na(group2_data)]
  
  if (length(group1_data) == 0 | length(group2_data) == 0) return(NA)
  
  mean1 <- mean(group1_data)
  mean2 <- mean(group2_data)
  var1  <- var(group1_data)
  var2  <- var(group2_data)
  n1    <- length(group1_data)
  n2    <- length(group2_data)
  
  pooled_sd <- sqrt(((n1 - 1) * var1 + (n2 - 1) * var2) / (n1 + n2 - 2))
  
  if (pooled_sd == 0) return(0)
  
  return(abs((mean1 - mean2) / pooled_sd))
}


#' Calculate overall SMD for a categorical variable between two groups,
#' using the pooled proportions method (analogous to Cohen's h).
#'
#' @param data       Dataframe.
#' @param var        Character. Name of the categorical variable.
#' @param group_var  Character. Name of the grouping variable.
#' @param group1     Value of group_var for the first group.
#' @param group2     Value of group_var for the second group.
#' @return           Numeric. Overall SMD, or NA if insufficient data.
calculate_categorical_overall_smd <- function(data, var, group_var, group1, group2) {
  tab <- table(data[[var]], data[[group_var]])
  
  if (ncol(tab) < 2 || nrow(tab) < 2) return(NA)
  
  prop1 <- tab[, group1] / sum(tab[, group1])
  prop2 <- tab[, group2] / sum(tab[, group2])
  
  pooled_props <- (prop1 + prop2) / 2
  pooled_props[pooled_props == 0] <- 1e-10
  
  return(sqrt(sum((prop1 - prop2)^2 / pooled_props)))
}


# =============================================================================
# 3. G-FORMULA / CAUSAL INFERENCE FUNCTIONS
# =============================================================================

#' Compute individual cumulative risks from a discrete-time survival model
#' using the g-formula (standardization). Optionally sets the treatment
#' assignment indicator Z to a fixed value for counterfactual prediction.
#'
#' @param long_data_input  Long-format dataframe (one row per person-week).
#' @param model            Fitted glm object (binomial family).
#' @param set_Z_value      Numeric or NULL. If not NULL, sets treat_indicator_ITT
#'                         to this value in the prediction dataset (for ITT
#'                         counterfactual estimation).
#' @return                 Dataframe with columns: rowid, cumrisk.
get_cumulative_risk <- function(long_data_input, model, set_Z_value = NULL) {
  pred_data <- long_data_input
  
  if (!is.null(set_Z_value)) {
    pred_data <- pred_data %>% mutate(treat_indicator_ITT = set_Z_value)
  }
  
  # Align factor levels in prediction data with those in the model
  model_data <- model$model
  factor_vars <- names(Filter(is.factor, model_data))
  for (v in factor_vars) {
    if (v %in% names(pred_data)) {
      pred_data[[v]] <- factor(as.character(pred_data[[v]]),
                               levels = levels(model_data[[v]]))
    }
  }
  
  pred_data %>%
    mutate(pred = predict(model, newdata = ., type = "response")) %>%
    group_by(rowid) %>%
    arrange(time) %>%
    mutate(
      surv    = cumprod(1 - pred),
      cumrisk = 1 - surv
    ) %>%
    filter(time == max(time)) %>%
    ungroup() %>%
    select(rowid, cumrisk)
}


# =============================================================================
# 4. SURVIVAL CURVE FUNCTIONS
# =============================================================================

#' Create long-format weekly survival data from person-level data.
#' Discretizes follow-up into weekly intervals (capped at 52 weeks = 1 year).
#'
#' @param data  Person-level dataframe with survival.time and
#'              death_within_1yr_num variables.
#' @return      Long-format dataframe with one row per person-week.
create_long_data_weekly <- function(data) {
  data <- data %>% mutate(rowid = row_number())
  
  data %>%
    filter(!is.na(survival.time) & survival.time > 0) %>%
    rowwise() %>%
    mutate(
      survival_week = pmin(ceiling(survival.time / 7), 52),
      time_points   = list(1:survival_week)
    ) %>%
    unnest(time_points) %>%
    rename(time_period = time_points) %>%
    ungroup() %>%
    mutate(
      time_years = time_period / 52,
      event = case_when(
        is.na(death_within_1yr_num)                              ~ NA_real_,
        death_within_1yr_num == 1 & time_period == survival_week ~ 1,
        TRUE                                                      ~ 0
      )
    ) %>%
    filter(!is.na(time_years), time_years >= 0, time_years <= 1)
}


#' Compute standardized survival curves using g-formula (outcome regression
#' standardization) for two treatment arms. Optionally sets Z for PP analysis.
#'
#' @param data     Long-format dataframe.
#' @param model_1  Fitted glm for treatment arm A=1 (or Z=1).
#' @param model_0  Fitted glm for treatment arm A=0 (or Z=0).
#' @param set_Z    Logical or NULL. If TRUE, sets treat_indicator_ITT for PP.
#' @return         List with elements: treated, control (dataframes with
#'                 time_years, mean_survival, se_survival, treatment).
standardization_analysis <- function(data, model_1, model_0, set_Z = NULL) {
  pred_data_1 <- data
  pred_data_0 <- data
  
  if (!is.null(set_Z)) {
    pred_data_1 <- pred_data_1 %>% mutate(treat_indicator_ITT = 1)
    pred_data_0 <- pred_data_0 %>% mutate(treat_indicator_ITT = 0)
  }
  
  hazards_1 <- pmax(0, pmin(0.999, predict(model_1, newdata = pred_data_1, type = "response")))
  hazards_0 <- pmax(0, pmin(0.999, predict(model_0, newdata = pred_data_0, type = "response")))
  
  compute_curve <- function(data_input, hazards, treatment_name) {
    data_input %>%
      mutate(predicted_hazard = hazards) %>%
      arrange(rowid, time_period) %>%
      group_by(rowid) %>%
      mutate(
        survival_prob = cumprod(1 - predicted_hazard),
        survival_prob = cummin(survival_prob)
      ) %>%
      ungroup() %>%
      group_by(time_years) %>%
      summarise(
        n_individuals = n(),
        mean_survival = mean(survival_prob, na.rm = TRUE),
        se_survival   = sd(survival_prob, na.rm = TRUE) /
          sqrt(sum(!is.na(survival_prob))),
        .groups = "drop"
      ) %>%
      mutate(
        treatment   = treatment_name,
        se_survival = ifelse(is.na(se_survival) | is.infinite(se_survival),
                             0.001, se_survival)
      )
  }
  
  add_baseline <- function(curve_data, treatment_name) {
    bind_rows(
      tibble(time_years = 0, n_individuals = 0, mean_survival = 1.0,
             se_survival = 0, treatment = treatment_name),
      curve_data
    )
  }
  
  curve_0 <- add_baseline(compute_curve(data, hazards_0, "Control"),    "Control")
  curve_1 <- add_baseline(compute_curve(data, hazards_1, "Intervention"), "Intervention")
  
  list(treated = curve_1, control = curve_0)
}


#' Convert survival curves to cumulative incidence curves.
#' Ensures monotone non-decreasing cumulative incidence via cummax().
#'
#' @param survival_curves  List with treated and control survival curve
#'                         dataframes (output of standardization_analysis).
#' @return                 List with treated and control cumulative incidence
#'                         dataframes.
convert_to_cumulative_incidence <- function(survival_curves) {
  convert_single <- function(curve_data) {
    curve_data %>%
      mutate(mean_cuminc = 1 - mean_survival) %>%
      arrange(time_years) %>%
      mutate(mean_cuminc = cummax(mean_cuminc)) %>%
      select(time_years, n_individuals, mean_cuminc, treatment)
  }
  
  list(
    treated = convert_single(survival_curves$treated),
    control = convert_single(survival_curves$control)
  )
}


#' Add bootstrap percentile confidence intervals to cumulative incidence curves.
#'
#' @param main_curves        List with treated and control cumulative incidence
#'                           dataframes (output of convert_to_cumulative_incidence).
#' @param bootstrap_results  List of bootstrap replicates (output of
#'                           bootstrap_survival_curves).
#' @return                   List with treated and control dataframes augmented
#'                           with ci_lower and ci_upper columns.
add_bootstrap_ci <- function(main_curves, bootstrap_results) {
  if (length(bootstrap_results) == 0) return(main_curves)
  
  n_boot  <- length(bootstrap_results)
  n_times <- nrow(main_curves$control)
  
  boot_control_matrix <- matrix(NA, nrow = n_times, ncol = n_boot)
  boot_treated_matrix <- matrix(NA, nrow = n_times, ncol = n_boot)
  
  for (i in seq_len(n_boot)) {
    if (!is.null(bootstrap_results[[i]])) {
      cv <- bootstrap_results[[i]]$control
      tv <- bootstrap_results[[i]]$treated
      if (length(cv) >= n_times) boot_control_matrix[, i] <- cv[1:n_times]
      if (length(tv) >= n_times) boot_treated_matrix[, i] <- tv[1:n_times]
    }
  }
  
  ci <- function(mat, prob) apply(mat, 1, function(x) quantile(x, prob, na.rm = TRUE))
  
  main_curves$control <- main_curves$control %>%
    mutate(ci_lower = pmax(0, pmin(1, ci(boot_control_matrix, 0.025))),
           ci_upper = pmax(0, pmin(1, ci(boot_control_matrix, 0.975))))
  
  main_curves$treated <- main_curves$treated %>%
    mutate(ci_lower = pmax(0, pmin(1, ci(boot_treated_matrix, 0.025))),
           ci_upper = pmax(0, pmin(1, ci(boot_treated_matrix, 0.975))))
  
  main_curves
}


#' Calculate numbers at risk at specified time points for each treatment arm.
#'
#' @param data           Long-format dataframe.
#' @param treatment_var  Character. Name of the treatment variable.
#' @param time_points    Numeric vector. Time points in months (default 0:12
#'                       by 2).
#' @return               Tibble with columns: Time, Control, Intervention.
calculate_numbers_at_risk <- function(data, treatment_var,
                                      time_points = seq(0, 12, by = 2)) {
  calc_at_risk <- function(treatment_val, time_pts) {
    sapply(time_pts, function(t_month) {
      t_year <- t_month / 12
      if (t_month == 0) {
        data %>%
          filter(!!sym(treatment_var) == treatment_val) %>%
          distinct(rowid) %>%
          nrow()
      } else {
        data %>%
          filter(!!sym(treatment_var) == treatment_val) %>%
          group_by(rowid) %>%
          summarise(max_time = max(time_years), .groups = "drop") %>%
          filter(max_time >= t_year) %>%
          nrow()
      }
    })
  }
  
  tibble(
    Time         = time_points,
    Control      = calc_at_risk("Control",      time_points),
    Intervention = calc_at_risk("Intervention", time_points)
  )
}


#' Calculate risk measures (risk difference, risk ratio, approximate hazard
#' ratio) at a specified time point from cumulative incidence curves.
#'
#' @param cuminc_curves  List with treated and control cumulative incidence
#'                       dataframes.
#' @param time_point     Numeric. Time point in years (default 1).
#' @return               Tibble with risk measures at the specified time point.
calculate_risk_measures <- function(cuminc_curves, time_point = 1) {
  get_at_time <- function(curve) {
    curve %>%
      filter(abs(time_years - time_point) == min(abs(time_years - time_point))) %>%
      slice(1)
  }
  
  ctrl <- get_at_time(cuminc_curves$control)
  trt  <- get_at_time(cuminc_curves$treated)
  
  tibble(
    Time_Years       = time_point,
    Control_Risk     = round(ctrl$mean_cuminc, 4),
    Treated_Risk     = round(trt$mean_cuminc,  4),
    Risk_Difference  = round(trt$mean_cuminc - ctrl$mean_cuminc, 4),
    Risk_Ratio       = round(trt$mean_cuminc / ctrl$mean_cuminc, 3),
    Hazard_Ratio     = round(-log(1 - trt$mean_cuminc) /
                               -log(1 - ctrl$mean_cuminc), 3)
  )
}


# =============================================================================
# 5. BOOTSTRAP FUNCTIONS
# =============================================================================

#' Run bootstrap replicates for survival curve estimation.
#' Samples unique individuals (by rowid) with replacement, refits outcome
#' models stratified by treatment arm, and computes cumulative incidence
#' curves for each replicate. Progress is reported to the console.
#'
#' @param data           Long-format dataframe.
#' @param formula_model  Formula for the outcome model.
#' @param filter_var     Character. Variable used to stratify by treatment arm.
#' @param filter_val_0   Value of filter_var for the control arm.
#' @param filter_val_1   Value of filter_var for the treatment arm.
#' @param use_Z          Logical. If TRUE, sets treat_indicator_ITT for PP.
#' @param B              Integer. Number of bootstrap replicates (default 1000).
#' @return               List of B bootstrap results, each containing:
#'                       control, treated (cumulative incidence vectors),
#'                       and time_years.
bootstrap_survival_curves <- function(data, formula_model,
                                      filter_var, filter_val_0, filter_val_1,
                                      use_Z = FALSE, B = 1000) {
  
  cat(sprintf("  Bootstrap with %d iterations...\n", B))
  
  bootstrap_iter  <- 0
  bootstrap_start <- Sys.time()
  
  bootstrap_results <- replicate(B, {
    
    bootstrap_iter <<- bootstrap_iter + 1
    
    if (bootstrap_iter > 1) {
      elapsed   <- as.numeric(difftime(Sys.time(), bootstrap_start, units = "secs"))
      avg_time  <- elapsed / (bootstrap_iter - 1)
      remaining <- avg_time * (B - bootstrap_iter + 1)
      
      if (bootstrap_iter %% 10 == 0 ||
          bootstrap_iter %in% c(1, 25, 50, 100, 250, 500)) {
        cat(sprintf("\r    [%3.0f%%] %d/%d | Elapsed: %s | Remaining: %s   ",
                    (bootstrap_iter / B) * 100, bootstrap_iter, B,
                    format_time(elapsed), format_time(remaining)))
        flush.console()
      }
    }
    
    unique_ids <- unique(data$rowid)
    boot_ids   <- sample(unique_ids, replace = TRUE)
    
    boot_data <- data %>%
      filter(rowid %in% boot_ids) %>%
      group_by(rowid) %>%
      mutate(boot_id = cur_group_id()) %>%
      ungroup() %>%
      mutate(rowid = boot_id) %>%
      select(-boot_id)
    
    tryCatch({
      model_0 <- glm(formula_model,
                     data   = boot_data %>% filter(!!sym(filter_var) == filter_val_0),
                     family = binomial())
      model_1 <- glm(formula_model,
                     data   = boot_data %>% filter(!!sym(filter_var) == filter_val_1),
                     family = binomial())
      
      set_Z_val   <- if (use_Z) TRUE else NULL
      boot_curves <- standardization_analysis(boot_data, model_1, model_0, set_Z = set_Z_val)
      boot_cuminc <- convert_to_cumulative_incidence(boot_curves)
      
      list(
        control    = boot_cuminc$control$mean_cuminc,
        treated    = boot_cuminc$treated$mean_cuminc,
        time_years = boot_cuminc$control$time_years
      )
    }, error = function(e) NULL)
    
  }, simplify = FALSE)
  
  bootstrap_results <- bootstrap_results[!sapply(bootstrap_results, is.null)]
  cat(sprintf("\n  Completed: %d successful bootstraps\n", length(bootstrap_results)))
  bootstrap_results
}


#' Bootstrap statistic function for the main IPW and G-formula analysis.
#' Called by boot::boot(). For each resample, refits all outcome and
#' propensity score models, computes normalized IPW weights, and returns
#' G-formula and IPW point estimates for all four estimands (Trial ITT,
#' Trial PP, Target ITT, Target PP).
#'
#' @param data     Dataframe passed by boot::boot().
#' @param indices  Integer vector of row indices for the bootstrap resample.
#' @return         Named numeric vector of 16 estimates (RD and RR for each
#'                 of 4 estimand x population combinations, for both methods).
#'
#' Note: requires covariates and spline_knots to be defined in the calling
#' environment (set in 06_bootstrap.R before calling boot()).
theta_fn <- function(data, indices) {
  
  data_boot <- data[indices, ]
  
  factor_cols <- names(Filter(is.factor, data))
  for (v in factor_cols) {
    data_boot[[v]] <- factor(as.character(data_boot[[v]]), levels = levels(data[[v]]))
  }
  
  data_boot$rowid <- seq_len(nrow(data_boot))
  
  data_boot <- data_boot %>%
    mutate(
      death_within_1yr_num = case_when(
        as.character(death_within_1yr) == "Yes" ~ 1,
        as.character(death_within_1yr) == "No"  ~ 0,
        TRUE                                    ~ NA_real_
      )
    )
  
  long_data <- data_boot %>%
    filter(!is.na(survival.time) & survival.time > 0) %>%
    rowwise() %>%
    mutate(
      survival_week = pmin(ceiling(survival.time / 7), 52),
      time_points   = list(1:survival_week)
    ) %>%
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
  
  model_PP_a1 <- glm(
    as.formula(paste("event ~ rcs(time, c(", paste(spline_knots, collapse = ", "),
                     ")) + treat_indicator_ITT +", paste(covariates, collapse = " + "))),
    data = long_data %>% filter(enrol == "Randomised", treat.received == "Intervention"),
    family = binomial()
  )
  model_PP_a0 <- glm(
    as.formula(paste("event ~ rcs(time, c(", paste(spline_knots, collapse = ", "),
                     ")) + treat_indicator_ITT +", paste(covariates, collapse = " + "))),
    data = long_data %>% filter(enrol == "Randomised", treat.received == "Control"),
    family = binomial()
  )
  model_ITT_z1 <- glm(
    as.formula(paste("event ~ rcs(time, c(", paste(spline_knots, collapse = ", "),
                     ")) +", paste(covariates, collapse = " + "))),
    data = long_data %>% filter(enrol == "Randomised", treat.assigned == "Intervention"),
    family = binomial()
  )
  model_ITT_z0 <- glm(
    as.formula(paste("event ~ rcs(time, c(", paste(spline_knots, collapse = ", "),
                     ")) +", paste(covariates, collapse = " + "))),
    data = long_data %>% filter(enrol == "Randomised", treat.assigned == "Control"),
    family = binomial()
  )
  
  pred_Y1_PP  <- get_cumulative_risk(long_data, model_PP_a1,  set_Z_value = 1)
  pred_Y0_PP  <- get_cumulative_risk(long_data, model_PP_a0,  set_Z_value = 0)
  pred_Y1_ITT <- get_cumulative_risk(long_data, model_ITT_z1, set_Z_value = NULL)
  pred_Y0_ITT <- get_cumulative_risk(long_data, model_ITT_z0, set_Z_value = NULL)
  
  data_boot <- data_boot %>%
    left_join(pred_Y1_PP  %>% rename(Y1_PP  = cumrisk), by = "rowid") %>%
    left_join(pred_Y0_PP  %>% rename(Y0_PP  = cumrisk), by = "rowid") %>%
    left_join(pred_Y1_ITT %>% rename(Y1_ITT = cumrisk), by = "rowid") %>%
    left_join(pred_Y0_ITT %>% rename(Y0_ITT = cumrisk), by = "rowid")
  
  model_pS <- glm(
    trial_indicator ~ .,
    data   = data_boot[, c("trial_indicator", covariates)],
    family = binomial()
  )
  model_eX <- glm(
    as.formula(paste("treat_indicator ~ treat_indicator_ITT +",
                     paste(covariates, collapse = " + "))),
    data   = data_boot %>% filter(trial_indicator == 1) %>%
      select(treat_indicator, treat_indicator_ITT, all_of(covariates)),
    family = binomial()
  )
  model_eX_ITT <- glm(
    treat_indicator_ITT ~ .,
    data   = data_boot %>% filter(trial_indicator == 1) %>%
      select(treat_indicator_ITT, all_of(covariates)),
    family = binomial()
  )
  
  data_boot <- data_boot %>%
    mutate(predicted_pS = predict(model_pS, type = "response"),
           predicted_eX = NA_real_, predicted_eX_ITT = NA_real_)
  
  trial_idx <- data_boot$trial_indicator == 1
  data_boot$predicted_eX[trial_idx]     <- predict(model_eX,     newdata = data_boot, type = "response")[trial_idx]
  data_boot$predicted_eX_ITT[trial_idx] <- predict(model_eX_ITT, newdata = data_boot, type = "response")[trial_idx]
  
  data_boot <- data_boot %>%
    mutate(
      w_PP = case_when(
        trial_indicator == 1 & treat_indicator == 1 & treat_indicator_ITT == 1 ~
          (1 / predicted_pS) * (1 / predicted_eX_ITT) * (1 / predicted_eX),
        trial_indicator == 1 & treat_indicator == 0 & treat_indicator_ITT == 0 ~
          (1 / predicted_pS) * (1 / (1 - predicted_eX_ITT)) * (1 / (1 - predicted_eX)),
        TRUE ~ NA_real_
      ),
      w_ITT = case_when(
        trial_indicator == 1 & treat_indicator_ITT == 1 ~
          (1 / predicted_pS) * (1 / predicted_eX_ITT),
        trial_indicator == 1 & treat_indicator_ITT == 0 ~
          (1 / predicted_pS) * (1 / (1 - predicted_eX_ITT)),
        TRUE ~ NA_real_
      )
    )
  
  norm <- function(w, cond) sum(w[cond], na.rm = TRUE) / sum(cond, na.rm = TRUE)
  
  n_PP_1  <- norm(data_boot$w_PP,  data_boot$trial_indicator == 1 & data_boot$treat_indicator == 1 & data_boot$treat_indicator_ITT == 1)
  n_PP_0  <- norm(data_boot$w_PP,  data_boot$trial_indicator == 1 & data_boot$treat_indicator == 0 & data_boot$treat_indicator_ITT == 0)
  n_ITT_1 <- norm(data_boot$w_ITT, data_boot$trial_indicator == 1 & data_boot$treat_indicator_ITT == 1)
  n_ITT_0 <- norm(data_boot$w_ITT, data_boot$trial_indicator == 1 & data_boot$treat_indicator_ITT == 0)
  
  data_boot <- data_boot %>%
    mutate(
      w_PP  = case_when(treat_indicator == 1 & treat_indicator_ITT == 1 ~ w_PP / n_PP_1,
                        treat_indicator == 0 & treat_indicator_ITT == 0 ~ w_PP / n_PP_0,
                        TRUE ~ NA_real_),
      w_ITT = case_when(treat_indicator_ITT == 1 ~ w_ITT / n_ITT_1,
                        treat_indicator_ITT == 0 ~ w_ITT / n_ITT_0,
                        TRUE ~ NA_real_)
    )
  
  trial_only <- data_boot %>% filter(trial_indicator == 1)
  
  gform_RD_PP_target  <- mean(data_boot$Y1_PP,  na.rm = TRUE) - mean(data_boot$Y0_PP,  na.rm = TRUE)
  gform_RR_PP_target  <- mean(data_boot$Y1_PP,  na.rm = TRUE) / mean(data_boot$Y0_PP,  na.rm = TRUE)
  gform_RD_ITT_target <- mean(data_boot$Y1_ITT, na.rm = TRUE) - mean(data_boot$Y0_ITT, na.rm = TRUE)
  gform_RR_ITT_target <- mean(data_boot$Y1_ITT, na.rm = TRUE) / mean(data_boot$Y0_ITT, na.rm = TRUE)
  gform_RD_ITT_trial  <- mean(trial_only$Y1_ITT, na.rm = TRUE) - mean(trial_only$Y0_ITT, na.rm = TRUE)
  gform_RR_ITT_trial  <- mean(trial_only$Y1_ITT, na.rm = TRUE) / mean(trial_only$Y0_ITT, na.rm = TRUE)
  gform_RD_PP_trial   <- mean(trial_only$Y1_PP,  na.rm = TRUE) - mean(trial_only$Y0_PP,  na.rm = TRUE)
  gform_RR_PP_trial   <- mean(trial_only$Y1_PP,  na.rm = TRUE) / mean(trial_only$Y0_PP,  na.rm = TRUE)
  
  wm <- function(y, w) weighted.mean(y, w = w, na.rm = TRUE)
  
  ipw_r1_PP_t  <- wm(data_boot$death_within_1yr_num[data_boot$trial_indicator == 1 & data_boot$treat_indicator == 1 & data_boot$treat_indicator_ITT == 1],
                     data_boot$w_PP[data_boot$trial_indicator == 1 & data_boot$treat_indicator == 1 & data_boot$treat_indicator_ITT == 1])
  ipw_r0_PP_t  <- wm(data_boot$death_within_1yr_num[data_boot$trial_indicator == 1 & data_boot$treat_indicator == 0 & data_boot$treat_indicator_ITT == 0],
                     data_boot$w_PP[data_boot$trial_indicator == 1 & data_boot$treat_indicator == 0 & data_boot$treat_indicator_ITT == 0])
  ipw_r1_ITT_t <- wm(data_boot$death_within_1yr_num[data_boot$trial_indicator == 1 & data_boot$treat_indicator_ITT == 1],
                     data_boot$w_ITT[data_boot$trial_indicator == 1 & data_boot$treat_indicator_ITT == 1])
  ipw_r0_ITT_t <- wm(data_boot$death_within_1yr_num[data_boot$trial_indicator == 1 & data_boot$treat_indicator_ITT == 0],
                     data_boot$w_ITT[data_boot$trial_indicator == 1 & data_boot$treat_indicator_ITT == 0])
  
  trial_only <- trial_only %>%
    mutate(
      w_A = case_when(
        treat_indicator == 1 & treat_indicator_ITT == 1 ~ (1 / predicted_eX_ITT) * (1 / predicted_eX),
        treat_indicator == 0 & treat_indicator_ITT == 0 ~ (1 / (1 - predicted_eX_ITT)) * (1 / (1 - predicted_eX)),
        TRUE ~ NA_real_),
      w_Z = case_when(
        treat_indicator_ITT == 1 ~ 1 / predicted_eX_ITT,
        treat_indicator_ITT == 0 ~ 1 / (1 - predicted_eX_ITT),
        TRUE ~ NA_real_)
    )
  
  nA1 <- norm(trial_only$w_A, trial_only$treat_indicator == 1 & trial_only$treat_indicator_ITT == 1)
  nA0 <- norm(trial_only$w_A, trial_only$treat_indicator == 0 & trial_only$treat_indicator_ITT == 0)
  nZ1 <- norm(trial_only$w_Z, trial_only$treat_indicator_ITT == 1)
  nZ0 <- norm(trial_only$w_Z, trial_only$treat_indicator_ITT == 0)
  
  trial_only <- trial_only %>%
    mutate(
      w_A_norm = case_when(treat_indicator == 1 & treat_indicator_ITT == 1 ~ w_A / nA1,
                           treat_indicator == 0 & treat_indicator_ITT == 0 ~ w_A / nA0,
                           TRUE ~ NA_real_),
      w_Z_norm = case_when(treat_indicator_ITT == 1 ~ w_Z / nZ1,
                           treat_indicator_ITT == 0 ~ w_Z / nZ0,
                           TRUE ~ NA_real_)
    )
  
  ipw_r1_PP_tr  <- wm(trial_only$death_within_1yr_num[trial_only$treat_indicator == 1 & trial_only$treat_indicator_ITT == 1],
                      trial_only$w_A_norm[trial_only$treat_indicator == 1 & trial_only$treat_indicator_ITT == 1])
  ipw_r0_PP_tr  <- wm(trial_only$death_within_1yr_num[trial_only$treat_indicator == 0 & trial_only$treat_indicator_ITT == 0],
                      trial_only$w_A_norm[trial_only$treat_indicator == 0 & trial_only$treat_indicator_ITT == 0])
  ipw_r1_ITT_tr <- wm(trial_only$death_within_1yr_num[trial_only$treat_indicator_ITT == 1],
                      trial_only$w_Z_norm[trial_only$treat_indicator_ITT == 1])
  ipw_r0_ITT_tr <- wm(trial_only$death_within_1yr_num[trial_only$treat_indicator_ITT == 0],
                      trial_only$w_Z_norm[trial_only$treat_indicator_ITT == 0])
  
  return(c(
    gform_RD_PP_target  = gform_RD_PP_target,
    gform_RR_PP_target  = gform_RR_PP_target,
    gform_RD_ITT_target = gform_RD_ITT_target,
    gform_RR_ITT_target = gform_RR_ITT_target,
    gform_RD_PP_trial   = gform_RD_PP_trial,
    gform_RR_PP_trial   = gform_RR_PP_trial,
    gform_RD_ITT_trial  = gform_RD_ITT_trial,
    gform_RR_ITT_trial  = gform_RR_ITT_trial,
    ipw_RD_PP_target    = ipw_r1_PP_t  - ipw_r0_PP_t,
    ipw_RR_PP_target    = ipw_r1_PP_t  / ipw_r0_PP_t,
    ipw_RD_ITT_target   = ipw_r1_ITT_t - ipw_r0_ITT_t,
    ipw_RR_ITT_target   = ipw_r1_ITT_t / ipw_r0_ITT_t,
    ipw_RD_PP_trial     = ipw_r1_PP_tr  - ipw_r0_PP_tr,
    ipw_RR_PP_trial     = ipw_r1_PP_tr  / ipw_r0_PP_tr,
    ipw_RD_ITT_trial    = ipw_r1_ITT_tr - ipw_r0_ITT_tr,
    ipw_RR_ITT_trial    = ipw_r1_ITT_tr / ipw_r0_ITT_tr
  ))
}


# =============================================================================
# 6. UTILITY FUNCTIONS
# =============================================================================

#' Format a duration in seconds into a human-readable string (Xh Xm Xs).
#' Used for progress reporting in bootstrap loops.
#'
#' @param seconds  Numeric. Duration in seconds.
#' @return         Character. Formatted time string.
format_time <- function(seconds) {
  hours   <- floor(seconds / 3600)
  minutes <- floor((seconds %% 3600) / 60)
  secs    <- round(seconds %% 60)
  if (hours > 0) {
    sprintf("%dh %dm %ds", hours, minutes, secs)
  } else if (minutes > 0) {
    sprintf("%dm %ds", minutes, secs)
  } else {
    sprintf("%ds", secs)
  }
}