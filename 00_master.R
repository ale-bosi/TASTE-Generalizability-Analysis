# =============================================================================
# TASTE Generalizability Analysis — 00_master.R
# =============================================================================
#
# Author: Alessandro Bosi
#
# Project:
#   Extending inferences from a randomized trial to its nested population:
#   a methodological illustration of coronary thrombus aspiration
#
# Purpose:
#   Master script for the full analysis pipeline. Sources all sub-scripts
#   in order, from functions and raw data loading to results and figures.
#
# Note:
#   Raw data paths point to internal KI servers and are not publicly available.
#   The analysis uses Swedish national health register data (SWEDEHEART, SCREAM,
#   LISA) which are subject to data sharing restrictions.
# =============================================================================

# PACKAGES ---------------------------------------------------------------------
library(dplyr)
library(haven)
library(here)
library(purrr)
library(chron)
library(tidyr)
library(tidyverse)
library(survival)
library(table1)
library(labelled)
library(lubridate)
library(tableone)
library(flextable)
library(officer)
library(forcats)
library(boot)
library(asbio)
library(patchwork)
library(splines)
library(gridExtra)
library(grid)
library(png)
library(rms)
library(smd)

# SET PATHS --------------------------------------------------------------------
setwd("W:/C6_Berglund/abosi/TASTE Generalizability/scripts")

# FUNCTIONS --------------------------------------------------------------------
source("01_functions.R")

# DATA LOADING -----------------------------------------------------------------
taste.data  <- read_sas("W:/C6_Berglund/data/rawdata/taste-trial/scaarplus.sas7bdat")
taste_lopnr <- read_sas("W:/C6_Berglund/data/rawdata/SCB TASTE/taste_lev_pid.sas7bdat")

# DATA CLEANING ----------------------------------------------------------------
source("02_cr_trial.R")
source("03_cr_eligibility.R")
source("04_cr_lisa.R")
source("05_cr_preparation.R")

# DESCRIPTIVE ------------------------------------------------------------------
source("06_table1.R")

# ANALYSIS ---------------------------------------------------------------------
source("07_analysis.R")
source("08_bootstrap.R")

# FIGURES ----------------------------------------------------------------------
source("09_survival_curves.R")