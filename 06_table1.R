# =============================================================================
# TASTE Generalizability Analysis — 06_table1.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Project:
#   Extending inferences from a randomized trial to its nested population:
#   a methodological illustration of coronary thrombus aspiration
#
# Purpose:
#   Produces Table 1 (baseline characteristics) for trial and non-trial
#   participants, stratified by treatment arm (PP and ITT), with standardized
#   mean differences (SMDs). Also produces a separate medication table and
#   a full SMD check using tableone.
#
#   Outputs:
#     Table1_PP.docx             — baseline characteristics, PP stratification
#     Table1_ITT.docx            — baseline characteristics, ITT stratification
#     Medications_Table1_PP.docx — medication use, PP stratification
#     Medications_Table1_ITT.docx— medication use, ITT stratification
#     Medications_Table1_PP.csv  — same as above in CSV
#     Medications_Table1_ITT.csv — same as above in CSV
#
# Input:
#   target_population   — prepared dataset from 05_cr_preparation.R
#
# Dependencies:
#   01_functions.R (calculate_continuous_smd, calculate_categorical_overall_smd)
#
# Note:
#   Lab complication is correctly 0% for non-trial participants by design
#   (eligibility criterion 8 excludes those with lab complications).
#   Medication proportions are computed manually due to a known issue with
#   dummy variable derivation in CreateTableOne for these variables.
#
# Called by: 00_master.R
# =============================================================================

setwd("W:/C6_Berglund/abosi/TASTE Generalizability/outputs/")

target_population <- target_population %>%
  mutate(
    treat.received = factor(treat.received, levels = c("Control", "Intervention")),
    treat.assigned = factor(treat.assigned, levels = c("Control", "Intervention"))
  )

# =============================================================================
# VARIABLE LISTS AND LABELS
# =============================================================================

listvar <- c(
  "age", "sex", "diabetes", "BMI.cat", "smoking.status", "hyperlipidemia",
  "hypertension", "previous.MI", "previous.CABG", "previous.PCI",
  "angiography.finding", "killip", "lab.complication", "thrombolysis",
  "warfarine", "aspirine", "clopidogrel", "prasugrel", "heparine",
  "bivalirudin", "low.heparine", "glycoprotein.inhibitors",
  "birthcountry_cat", "migration_3ybefore", "region", "degurba_code",
  "moved_year_before", "family_position", "separation_widow_3y",
  "education_area", "education_length", "occupational_status",
  "unemployed_3ybefore", "income_disposable_q5", "income_disposable_3ymean"
)

continuous <- c("age", "income_disposable_3ymean")
catvar     <- setdiff(listvar, continuous)

target_population <- target_population %>%
  mutate(across(all_of(catvar),      as.factor),
         across(all_of(continuous),  as.numeric))

labels <- c(
  "n", "Age (median [IQR])", "Female", "Diabetes",
  "Yes", "No", "Missing",
  "BMI category", "Normal", "Obesity", "Overweight", "Missing", "Underweight",
  "Smoking status", "Never", "Former", "Current", "Missing",
  "Hyperlipidemia", "Yes", "No", "Missing",
  "Hypertension", "Yes", "No", "Missing",
  "Previous MI", "Previous CABG", "Previous PCI",
  "Angiography finding", "1 vessel", "2 vessels", "3 vessels", "Left main",
  "Killip class", "Killip I", "Killip II", "Killip III", "Killip IV", "Missing",
  "Lab complication", "Thrombolysis", "Warfarin", "Aspirin", "Clopidogrel",
  "Prasugrel", "Heparin", "Bivalirudin", "Low-molecular-weight heparin", "GP inhibitors",
  "Country of birth", "Sweden", "Other Nordic countries", "Europe excluding Nordics",
  "North and South America", "Other",
  "Immigration in the 3 years prior",
  "Region of residence", "Stockholm", "Uppsala", "Linkoping", "Lund-Malmo",
  "Gothenburg", "Missing",
  "Degree of urbanisation", "Most urbanised", "Mid urbanised", "Least urbanised", "Missing",
  "Moved municipality in last year",
  "Family position", "Single", "Single parent",
  "Married, cohabiting, or in a partnership", "Missing",
  "Divorce, separation, or loss of partner in last 3 years",
  "Education area", "General education", "Social sciences",
  "Science, technology, agriculture, health and social care", "Services", "Missing",
  "Education length", "Primary education <=9yrs", "Secondary education <=3yrs",
  "Tertiary education </>3yrs", "Missing",
  "Occupational status", "Senior Officials, managers and professionals",
  "Small business owners and farmers",
  "Supervisors, technicians and skilled manual workers",
  "Office employees and skilled workers in trade, services, and care",
  "Other manual worker", "No occupational status or unemployed", "Missing",
  "At least one day of unemployment last 3 years",
  "Individual disposable income per hundred Kroner by quintile",
  "1", "2", "3", "4", "5", "Missing",
  "Individual disposable income per hundred Kroner (median [IQR])"
)

trial_participants <- subset(target_population, enrol == "Randomised")
non_trial          <- subset(target_population, enrol == "Not randomised")

# =============================================================================
# HELPER: BUILD TABLE AND REMOVE ANGIOGRAPHY MISSING ROW
# =============================================================================

remove_angio_missing <- function(df) {
  for (i in 30:40) {
    if (i <= nrow(df) && grepl("angiography.finding:Missing",
                               rownames(df)[i], ignore.case = TRUE)) {
      return(df[-i, , drop = FALSE])
    }
  }
  return(df)
}

# =============================================================================
# SMD CALCULATIONS
# =============================================================================

compute_smds <- function(data, group_var, group1, group2) {
  sapply(listvar, function(var) {
    if (var %in% continuous) {
      calculate_continuous_smd(data, var, group_var, group1, group2)
    } else {
      calculate_categorical_overall_smd(data, var, group_var, group1, group2)
    }
  })
}

smds_pp    <- round(compute_smds(trial_participants, "treat.received", "Control", "Intervention"), 3)
smds_itt   <- round(compute_smds(trial_participants, "treat.assigned", "Control", "Intervention"), 3)
smds_trial <- round(compute_smds(target_population,  "enrol", "Randomised", "Not randomised"), 3)

# =============================================================================
# TABLE 1 — PER PROTOCOL
# =============================================================================

table1_non_trial   <- CreateTableOne(vars = listvar, data = non_trial, factorVars = catvar)
table1_print_nt    <- print(table1_non_trial, printToggle = FALSE, noSpaces = TRUE,
                            nonnormal = continuous, catDigits = 1, digits = 1)

table1_trial_pp    <- CreateTableOne(vars = listvar, strata = "treat.received",
                                     data = trial_participants, factorVars = catvar)
table1_print_pp    <- print(table1_trial_pp, printToggle = FALSE, noSpaces = TRUE,
                            smd = TRUE, nonnormal = continuous, catDigits = 1, digits = 1)

smd_rows <- which(!is.na(table1_print_pp[, "SMD"]) &
                    table1_print_pp[, "SMD"] != "" &
                    !grepl("^\\s*$", table1_print_pp[, "SMD"]))

nt_df  <- remove_angio_missing(as.data.frame(as.matrix(table1_print_nt[, 1]),  stringsAsFactors = FALSE))
pp_df  <- remove_angio_missing(as.data.frame(as.matrix(table1_print_pp[, c(1,2)]), stringsAsFactors = FALSE))

pp_df[1, 1] <- as.character(sum(trial_participants$treat.received == "Control"))
pp_df[1, 2] <- as.character(sum(trial_participants$treat.received == "Intervention"))

n_rows <- nrow(nt_df)

smd_pp_pos    <- rep(NA, n_rows)
smd_trial_pos <- rep(NA, n_rows)
n_smds        <- min(length(smds_pp), length(smd_rows))
if (n_smds > 0) {
  smd_pp_pos[smd_rows[1:n_smds]]    <- smds_pp[1:n_smds]
  smd_trial_pos[smd_rows[1:n_smds]] <- smds_trial[1:n_smds]
}

pp_table <- cbind(
  Variable = labels[1:n_rows],
  `Trial Participants, Received No Thrombus Aspiration`  = pp_df[1:n_rows, 1],
  `Trial Participants, Received Thrombus Aspiration`     = pp_df[1:n_rows, 2],
  `SMD (Trial Participants)`                             = smd_pp_pos,
  `Non-Trial Participants`                               = nt_df[1:n_rows, 1],
  `SMD (Trial vs Non-Trial Participants)`                = smd_trial_pos
)

ft_pp <- flextable(as.data.frame(pp_table, stringsAsFactors = FALSE)) %>%
  autofit() %>% set_table_properties(width = .95, layout = "autofit")

doc_pp <- read_docx() %>% body_add_flextable(value = ft_pp)
print(doc_pp, target = "Table1_PP.docx")
cat("Table1_PP.docx saved.\n")

# =============================================================================
# TABLE 1 — INTENTION TO TREAT
# =============================================================================

table1_trial_itt <- CreateTableOne(vars = listvar, strata = "treat.assigned",
                                   data = trial_participants, factorVars = catvar)
table1_print_itt <- print(table1_trial_itt, printToggle = FALSE, noSpaces = TRUE,
                          smd = TRUE, nonnormal = continuous, catDigits = 1, digits = 1)

itt_df <- remove_angio_missing(as.data.frame(as.matrix(table1_print_itt[, c(1,2)]), stringsAsFactors = FALSE))

itt_df[1, 1] <- as.character(sum(trial_participants$treat.assigned == "Control"))
itt_df[1, 2] <- as.character(sum(trial_participants$treat.assigned == "Intervention"))

smd_itt_pos <- rep(NA, n_rows)
if (n_smds > 0) smd_itt_pos[smd_rows[1:n_smds]] <- smds_itt[1:n_smds]

itt_table <- cbind(
  Variable = labels[1:n_rows],
  `Trial Participants, Assigned to No Thrombus Aspiration`  = itt_df[1:n_rows, 1],
  `Trial Participants, Assigned to Thrombus Aspiration`     = itt_df[1:n_rows, 2],
  `SMD (Trial Participants)`                                = smd_itt_pos,
  `Non-Trial Participants`                                  = nt_df[1:n_rows, 1],
  `SMD (Trial vs Non-Trial Participants)`                   = smd_trial_pos
)

ft_itt <- flextable(as.data.frame(itt_table, stringsAsFactors = FALSE)) %>%
  autofit() %>% set_table_properties(width = .95, layout = "autofit")

doc_itt <- read_docx() %>% body_add_flextable(value = ft_itt)
print(doc_itt, target = "Table1_ITT.docx")
cat("Table1_ITT.docx saved.\n")

# =============================================================================
# MEDICATION TABLE
# Note: computed manually due to known issue with dummy variable proportions
# in CreateTableOne for these variables.
# =============================================================================

med_vars   <- c("thrombolysis", "warfarine", "aspirine", "clopidogrel",
                "prasugrel", "heparine", "bivalirudin", "low.heparine",
                "glycoprotein.inhibitors")
med_labels <- c("Thrombolysis", "Warfarin", "Aspirin", "Clopidogrel",
                "Prasugrel", "Heparin", "Bivalirudin",
                "Low-molecular-weight heparin", "GP inhibitors")

compute_med_table <- function(arm_var, arm_ctrl, arm_int) {
  do.call(rbind, lapply(seq_along(med_vars), function(i) {
    med  <- med_vars[i]
    ctrl <- trial_participants[trial_participants[[arm_var]] == arm_ctrl, ]
    intr <- trial_participants[trial_participants[[arm_var]] == arm_int,  ]
    
    fmt <- function(d) {
      n   <- sum(d[[med]] == "Yes", na.rm = TRUE)
      pct <- round(n / nrow(d) * 100, 1)
      paste0(n, " (", pct, ")")
    }
    nt_n   <- sum(non_trial[[med]] == "Yes", na.rm = TRUE)
    nt_pct <- round(nt_n / nrow(non_trial) * 100, 1)
    
    data.frame(Medication = med_labels[i],
               Control      = fmt(ctrl),
               Intervention = fmt(intr),
               NonTrial     = paste0(nt_n, " (", nt_pct, ")"),
               stringsAsFactors = FALSE)
  }))
}

# PP
med_pp <- compute_med_table("treat.received", "Control", "Intervention")
names(med_pp) <- c("Medication",
                   "Trial Participants, Received No Thrombus Aspiration",
                   "Trial Participants, Received Thrombus Aspiration",
                   "Non-Trial Participants")
write.csv(med_pp, "Medications_Table1_PP.csv", row.names = FALSE)
doc_med_pp <- read_docx() %>%
  body_add_flextable(flextable(med_pp) %>% autofit() %>%
                       set_table_properties(width = .95, layout = "autofit"))
print(doc_med_pp, target = "Medications_Table1_PP.docx")
cat("Medications_Table1_PP.docx saved.\n")

# ITT
med_itt <- compute_med_table("treat.assigned", "Control", "Intervention")
names(med_itt) <- c("Medication",
                    "Trial Participants, Assigned to No Thrombus Aspiration",
                    "Trial Participants, Assigned to Thrombus Aspiration",
                    "Non-Trial Participants")
write.csv(med_itt, "Medications_Table1_ITT.csv", row.names = FALSE)
doc_med_itt <- read_docx() %>%
  body_add_flextable(flextable(med_itt) %>% autofit() %>%
                       set_table_properties(width = .95, layout = "autofit"))
print(doc_med_itt, target = "Medications_Table1_ITT.docx")
cat("Medications_Table1_ITT.docx saved.\n")

# =============================================================================
# SMD CHECK (tableone)
# =============================================================================

target_population <- target_population %>%
  mutate(trial_group = ifelse(trial_indicator == 1, "Trial", "Non-Trial"))

tab_ITT_trial <- CreateTableOne(vars = listvar, strata = "treat.assigned",
                                data = target_population %>% filter(trial_indicator == 1),
                                factorVars = catvar)
tab_PP_trial  <- CreateTableOne(vars = listvar, strata = "treat.received",
                                data = target_population %>% filter(trial_indicator == 1),
                                factorVars = catvar)
tab_participation <- CreateTableOne(vars = listvar, strata = "trial_group",
                                    data = target_population, factorVars = catvar)

cat("\n=== ITT: SMD between assigned arms ===\n")
print(round(ExtractSmd(tab_ITT_trial), 2))

cat("\n=== PP: SMD between received arms ===\n")
print(round(ExtractSmd(tab_PP_trial), 2))

cat("\n=== SMD between trial vs non-trial participants ===\n")
print(round(ExtractSmd(tab_participation), 2))

cat("\n=== Table 1 complete ===\n")