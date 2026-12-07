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

# sequential flow counts (written to Outputs/01.flow_counts.csv at the end)
flow <- list()
flow_add <- function(data, cohort, step) {
  n <- data %>% summarise(initiations = n(), women = n_distinct(patid)) %>% collect()
  flow[[length(flow) + 1]] <<- tibble(cohort = cohort, step = step,
                                      initiations = as.numeric(n$initiations),
                                      women = as.numeric(n$women),
                                      pct_of_final = NA_real_)
}

# Flow diagram: inclusion/exclusions ----
analysis = cprd$analysis("pedro_mm")
## Datasets

#:-- Overall dataset

# women starting any drug of the five drug classes
flow_add(t2d_1stinstance, "Main", "All first-instance initiations")

analysis_females45y <- t2d_1stinstance %>%
  # access whether we have data on them
  mutate(t2dmduration = datediff(dstartdate, dm_diag_date_all)/365.25)
analysis_females45y <- analysis_females45y %>%
  filter(!is.na(t2dmduration))
flow_add(analysis_females45y, "Main", "Excl. missing diagnosis date")
analysis_females45y <- analysis_females45y %>%
  # mininum criteria
  filter(drug_class %in% c("DPP4", "GLP1", "SGLT2", "SU", "TZD"))
flow_add(analysis_females45y, "Main", "Five drug classes")
analysis_females45y <- analysis_females45y %>%
  filter(gender == 2)
flow_add(analysis_females45y, "Main", "Women")
analysis_females45y <- analysis_females45y %>%
  filter(dstartdate_age >= 18 & dstartdate_age < 45)
flow_add(analysis_females45y, "Main", "Age 18 to <45")
analysis_females45y <- analysis_females45y %>%
  filter(dstartdate >= as.Date("2004-01-01"))
flow_add(analysis_females45y, "Main", "Start from 2004")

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
                                "Glipizide", "Gliquidone", "Tolazamide", "Glymidine"))
flow_add(analysis_females45y, "Main", "Excl. non-gliclazide SU")
analysis_females45y <- analysis_females45y %>%
  ### TZD - rosiglitazone
  filter(!drug_substance %in% c("Rosiglitazone", "Troglitazone"))
flow_add(analysis_females45y, "Main", "Excl. rosiglitazone/troglitazone")
analysis_females45y <- analysis_females45y %>%
  ### GLP1-RA - lixisenatide, exenatide slow-release, Low-dose semaglutide, Oral semaglutide, Semaglutide, dose unclear, High-dose semaglutide
  filter(!drug_substance %in% c("Lixisenatide", "Exenatide prolonged-release", "Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear", "High-dose semaglutide"))
flow_add(analysis_females45y, "Main", "Excl. lixisenatide, exenatide prolonged-release, semaglutide")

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
  filter(is.na(INS) | INS != 1)
flow_add(analysis_females45y, "Main", "Excl. insulin co-treatment")
analysis_females45y <- analysis_females45y %>%
  filter(drugline_all != 1)
flow_add(analysis_females45y, "Main", "Excl. first-line therapy")
analysis_females45y <- analysis_females45y %>%
  filter(is.na(preckdstage) | !(preckdstage %in% c("stage_5")))
flow_add(analysis_females45y, "Main", "Excl. end-stage kidney disease")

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
  ### baseline HbA1c>110
  filter(multi_drug_start_class == 0)
flow_add(analysis_females45y, "Main", "Excl. multiple starts same day")
analysis_females45y <- analysis_females45y %>%
  filter(timeprevcombo_class >= 61)
flow_add(analysis_females45y, "Main", "Excl. start <61 days since last therapy")
analysis_females45y <- analysis_females45y %>%
  filter(!is.na(prehba1c))
flow_add(analysis_females45y, "Main", "Excl. missing baseline HbA1c")
analysis_females45y <- analysis_females45y %>%
  filter(prehba1c >= 53)
flow_add(analysis_females45y, "Main", "Excl. baseline HbA1c <53")
analysis_females45y <- analysis_females45y %>%
  filter(prehba1c <= 110)
flow_add(analysis_females45y, "Main", "Excl. baseline HbA1c >110")


# Final cohort
analysis_females45y <- analysis_females45y %>%
  analysis$cached("analysis_female45y", indexes=c("patid", "dstartdate", "drug_substance"))

## final counts
flow_add(analysis_females45y, "Main", "Final cohort")
count(analysis_females45y) %>% print()
analysis_females45y %>% distinct(patid) %>% count() %>% print()
# age at diagnosis >=40 (not a filter)
age40 <- analysis_females45y %>%
  filter(dstartdate_age - t2dmduration >= 40) %>%
  summarise(initiations = n(), women = n_distinct(patid)) %>%
  collect()
flow[[length(flow) + 1]] <- tibble(cohort = "Main", step = "Age at diagnosis >=40 (not a filter)",
                                   initiations = as.numeric(age40$initiations),
                                   women = as.numeric(age40$women),
                                   pct_of_final = 100 * as.numeric(age40$initiations) / flow[[length(flow)]]$initiations)



#:-- Semaglutide dataset ----


# women starting any drug of the five drug classes
flow_add(t2d_1stinstance, "Semaglutide", "All first-instance initiations")
analysis_females45y_semaglutide <- t2d_1stinstance %>%
  # access whether we have data on them
  mutate(t2dmduration = datediff(dstartdate, dm_diag_date_all)/365.25)
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(!is.na(t2dmduration))
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. missing diagnosis date")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  # mininum criteria
  filter(drug_class %in% c("GLP1"))
flow_add(analysis_females45y_semaglutide, "Semaglutide", "GLP-1RA")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  ### GLP1-RA - Low-dose semaglutide, Oral semaglutide, Semaglutide, dose unclear, High-dose semaglutide
  filter(drug_substance %in% c("Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear", "High-dose semaglutide"))
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Semaglutide (any dose/form)")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(gender == 2)
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Women")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(dstartdate_age >= 18 & dstartdate_age < 45)
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Age 18 to <45")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(dstartdate >= as.Date("2004-01-01"))
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Start from 2004")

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
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. semaglutide dose unclear/high-dose")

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
  filter(is.na(INS) | INS != 1)
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. insulin co-treatment")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(drugline_all != 1)
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. first-line therapy")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(is.na(preckdstage) | !(preckdstage %in% c("stage_5")))
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. end-stage kidney disease")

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
  ### baseline HbA1c>110
  filter(multi_drug_start_class == 0)
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. multiple starts same day")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(timeprevcombo_class >= 61)
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. start <61 days since last therapy")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(!is.na(prehba1c))
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. missing baseline HbA1c")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(prehba1c >= 53)
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. baseline HbA1c <53")
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  filter(prehba1c <= 110)
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Excl. baseline HbA1c >110")


# Final cohort
analysis_females45y_semaglutide <- analysis_females45y_semaglutide %>%
  analysis$cached("analysis_female45y_semaglutide", indexes=c("patid", "dstartdate", "drug_substance"))

## final counts
flow_add(analysis_females45y_semaglutide, "Semaglutide", "Final cohort")
count(analysis_females45y_semaglutide) %>% print()
analysis_females45y_semaglutide %>% distinct(patid) %>% count() %>% print()
# age at diagnosis >=40 (not a filter)
age40 <- analysis_females45y_semaglutide %>%
  filter(dstartdate_age - t2dmduration >= 40) %>%
  summarise(initiations = n(), women = n_distinct(patid)) %>%
  collect()
flow[[length(flow) + 1]] <- tibble(cohort = "Semaglutide", step = "Age at diagnosis >=40 (not a filter)",
                                   initiations = as.numeric(age40$initiations),
                                   women = as.numeric(age40$women),
                                   pct_of_final = 100 * as.numeric(age40$initiations) / flow[[length(flow)]]$initiations)

# Flow counts csv
bind_rows(flow) %>% write.csv("Outputs/01.flow_counts.csv", row.names = FALSE)
