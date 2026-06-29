# ============================================================================
# 01. Cohort construction
#
# Defines the two study populations used throughout the analysis. Run FIRST:
# scripts 02-08 read the cohorts created here.
#
# Overall flow:
#   1. Load the first-instance treatment dataset.
#   2. Keep women initiating one of the five second-line drug classes (DPP4i,
#      GLP-1RA, SGLT2i, SU, TZD), aged 18-<45, from 2004 onward.
#   3. Exclude specific drug substances (non-gliclazide SUs, rosiglitazone/
#      troglitazone, and the older/semaglutide GLP-1RA forms handled separately).
#   4. Apply eligibility exclusions: insulin co-treatment, first-line use,
#      end-stage kidney disease, simultaneous multiple starts, a recent prior
#      therapy, and missing or out-of-range baseline HbA1c (53-110 mmol/mol).
#   5. Save the final main cohort.
#   6. Repeat steps 1-5 for a separate semaglutide cohort (subcutaneous + oral).
#   * Counts are printed after each step for the inclusion/exclusion flow diagram.
#
# Produces:
#   - Main analysis cohort (second-line initiations in women aged <45)
#   - Separate semaglutide cohort
#   - Inclusion/exclusion counts for the study flow diagram
# ============================================================================

# Initial set-up ###########################################

# load libraries
library(tidyverse)
library(aurum)

# set up aurum
cprd = CPRDData$new(cprdEnv = "diabetes-jun2024", cprdConf = "~/.aurum.yaml")
analysis = cprd$analysis("mm")

# set up dataset
t2d_1stinstance <- t2d_1stinstance %>%
  analysis$cached("20260205_t2d_1stinstance")

## functions ----
is.integer64 <- function(x){
  class(x)=="integer64"
}

# Flow diagram: inclusion/exclusions ----
analysis = cprd$analysis("pedro_mm")
## Datasets

#:-- Overall dataset

# women starting any drug of the five drug classes
analysis_females45y <- t2d_1stinstance %>%
  # access whether we have data on them
  mutate(t2dmduration = datediff(dstartdate, dm_diag_date_all)/365.25) %>%
  filter(!is.na(t2dmduration)) %>%
  # mininum criteria
  filter(drug_class %in% c("DPP4", "GLP1", "SGLT2", "SU", "TZD")) %>%
  filter(gender == 2) %>%
  filter(dstartdate_age >= 18 & dstartdate_age < 45) %>%
  filter(dstartdate >= as.Date("2004-01-01"))

## drug initiations
count(analysis_females45y) %>% print()
## number of individuals
analysis_females45y %>%
  distinct(patid) %>%
  count() %>% print()

# drug subtypes exclusions
## initial numbers
analysis_females45y %>%
  group_by(drug_class) %>%
  summarise(n = n()) %>%
  print()


analysis_females45y <- analysis_females45y %>%
  ## Exclusions based on type of drugsubstance: 
  ### SU - non-gliclazide
  filter(!drug_substance %in% c("Tolbutamide", "Glibenclamide", "Glimepiride", "Chlorpropamide", 
                                "Glipizide", "Gliquidone", "Tolazamide", "Glymidine")) %>%
  ### TZD - rosiglitazone
  filter(!drug_substance %in% c("Rosiglitazone", "Troglitazone")) %>%
  ### GLP1-RA - lixisenatide, exenatide slow-release, Low-dose semaglutide, Oral semaglutide, Semaglutide, dose unclear, High-dose semaglutide
  filter(!drug_substance %in% c("Lixisenatide", "Exenatide prolonged-release", "Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear", "High-dose semaglutide"))

## numbers after drug subtype exclusions
analysis_females45y %>%
  group_by(drug_class) %>%
  summarise(n = n()) %>%  
  print()

## drug initiations
count(analysis_females45y) %>% print()
## number of individuals
analysis_females45y %>%
  distinct(patid) %>%
  count() %>% print()


# primary entry criteria
analysis_females45y %>% group_by(INS) %>% summarise(n=n()) %>% print()
analysis_females45y %>% group_by(drugline_all) %>% summarise(n=n()) %>% print()
analysis_females45y %>% group_by(preckdstage) %>% summarise(n=n()) %>% print()

analysis_females45y <- analysis_females45y %>%
  ## Exclusions
  ### Currently treated with insulin
  ### Initiating as first-line therapy
  ### End-stage kidney disease
  filter(is.na(INS) | INS != 1) %>%
  filter(drugline_all != 1) %>%
  filter(is.na(preckdstage) | !(preckdstage %in% c("stage_5")))

## drug initiations
count(analysis_females45y) %>% print()
## number of individuals
analysis_females45y %>%
  distinct(patid) %>%
  count() %>% print()


# valid baseline HbA1c data & BMI
analysis_females45y %>% group_by(multi_drug_start_class) %>% summarise(n=n()) %>% print()
analysis_females45y %>% mutate(timeprevcombo_class_cat = ifelse(timeprevcombo_class < 61, "less_than_61", "61_or_more")) %>%
  group_by(timeprevcombo_class_cat) %>% summarise(n=n()) %>% print()
analysis_females45y %>% group_by(is.na(prehba1c)) %>% summarise(n=n()) %>% print()
analysis_females45y %>% filter(!is.na(prehba1c)) %>% mutate(prehba1c_cat = case_when(
  prehba1c < 53 ~ "less_than_53",
  prehba1c >= 53 & prehba1c <= 110 ~ "between_53_and_110",
  prehba1c > 110 ~ "greater_than_110"
)) %>%
  group_by(prehba1c_cat) %>% summarise(n=n()) %>% print()


analysis_females45y <- analysis_females45y %>%
  ## Exclusions
  ### Multiple treatments on same day
  ### Start within 61 days since last therapy
  ### missing HbA1c
  ### baseline HbA1c<53
  ### baseline HbA1c>120
  filter(multi_drug_start_class == 0) %>%
  filter(timeprevcombo_class >= 61) %>%
  filter(!is.na(prehba1c)) %>%
  filter(prehba1c >= 53) %>%
  filter(prehba1c <= 110)


# Final cohort
analysis_females45y <- analysis_females45y %>%
  analysis$cached("analysis_female45y", indexes=c("patid", "dstartdate", "drug_substance"))



#:-- Semaglutide dataset ----


# women starting any drug of the five drug classes
analysis_females45y_semaglutide <- t2d_1stinstance %>%
  # access whether we have data on them
  mutate(t2dmduration = datediff(dstartdate, dm_diag_date_all)/365.25) %>%
  filter(!is.na(t2dmduration)) %>%
  # mininum criteria
  filter(drug_class %in% c("GLP1")) %>%
  ### GLP1-RA - Low-dose semaglutide, Oral semaglutide, Semaglutide, dose unclear, High-dose semaglutide
  filter(drug_substance %in% c("Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear", "High-dose semaglutide")) %>%

  filter(gender == 2) %>%
  filter(dstartdate_age >= 18 & dstartdate_age < 45) %>%
  filter(dstartdate >= as.Date("2004-01-01"))

## drug initiations
count(analysis_females45y_semaglutide) %>% print()
## number of individuals
analysis_females45y_semaglutide %>%
  distinct(patid) %>%
  count() %>% print()

# drug subtypes exclusions
## initial numbers
analysis_females45y_semaglutide %>%
  group_by(drug_class) %>%
  summarise(n = n()) %>%
  print()


analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  ## Exclusions based on type of drugsubstance: 
  ### GLP1-RA - Low-dose semaglutide, Oral semaglutide, Semaglutide, dose unclear, High-dose semaglutide
  filter(drug_substance %in% c("Low-dose semaglutide", "Oral semaglutide"))

## numbers after drug subtype exclusions
analysis_females45y_semaglutide %>%
  group_by(drug_class) %>%
  summarise(n = n()) %>%  
  print()

## drug initiations
count(analysis_females45y_semaglutide) %>% print()
## number of individuals
analysis_females45y_semaglutide %>%
  distinct(patid) %>%
  count() %>% print()


# primary entry criteria
analysis_females45y_semaglutide %>% group_by(INS) %>% summarise(n=n()) %>% print()
analysis_females45y_semaglutide %>% group_by(drugline_all) %>% summarise(n=n()) %>% print()
analysis_females45y_semaglutide %>% group_by(preckdstage) %>% summarise(n=n()) %>% print()

analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  ## Exclusions
  ### Currently treated with insulin
  ### Initiating as first-line therapy
  ### End-stage kidney disease
  filter(is.na(INS) | INS != 1) %>%
  filter(drugline_all != 1) %>%
  filter(is.na(preckdstage) | !(preckdstage %in% c("stage_5")))

## drug initiations
count(analysis_females45y_semaglutide) %>% print()
## number of individuals
analysis_females45y_semaglutide %>%
  distinct(patid) %>%
  count() %>% print()


# valid baseline HbA1c data & BMI
analysis_females45y_semaglutide %>% group_by(multi_drug_start_class) %>% summarise(n=n()) %>% print()
analysis_females45y_semaglutide %>% mutate(timeprevcombo_class_cat = ifelse(timeprevcombo_class < 61, "less_than_61", "61_or_more")) %>%
  group_by(timeprevcombo_class_cat) %>% summarise(n=n()) %>% print()
analysis_females45y_semaglutide %>% group_by(is.na(prehba1c)) %>% summarise(n=n()) %>% print()
analysis_females45y_semaglutide %>% filter(!is.na(prehba1c)) %>% mutate(prehba1c_cat = case_when(
  prehba1c < 53 ~ "less_than_53",
  prehba1c >= 53 & prehba1c <= 110 ~ "between_53_and_110",
  prehba1c > 110 ~ "greater_than_110"
)) %>%
  group_by(prehba1c_cat) %>% summarise(n=n()) %>% print()

analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  ## Exclusions
  ### Multiple treatments on same day
  ### Start within 61 days since last therapy
  ### missing HbA1c
  ### baseline HbA1c<53
  ### baseline HbA1c>120
  filter(multi_drug_start_class == 0) %>%
  filter(timeprevcombo_class >= 61) %>%
  filter(!is.na(prehba1c)) %>%
  filter(prehba1c >= 53) %>%
  filter(prehba1c <= 110)


# Final cohort
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  analysis$cached("analysis_female45y_semaglutide", indexes=c("patid", "dstartdate", "drug_substance"))

