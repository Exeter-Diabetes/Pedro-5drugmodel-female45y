
# Initial set-up ###########################################

# load libraries
library(tidyverse)
library(aurum)

# set up aurum
cprd = CPRDData$new(cprdEnv = "diabetes-jun2024", cprdConf = "~/.aurum.yaml")
analysis = cprd$analysis("mm")

# set up dataset
t2d_1stinstance <- t2d_1stinstance %>%
  analysis$cached("20260129_t2d_1stinstance")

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
count(analysis_females45y)
## number of individuals
analysis_females45y %>%
  distinct(patid) %>%
  count()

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
  ### GLP1-RA - lixisenatide, exenatide slow-release
  filter(!drug_substance %in% c("Lixisenatide", "Exenatide prolonged-release"))

## numbers after drug subtype exclusions
analysis_females45y %>%
  group_by(drug_class) %>%
  summarise(n = n()) %>%  
  print()

## drug initiations
count(analysis_females45y)
## number of individuals
analysis_females45y %>%
  distinct(patid) %>%
  count()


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
count(analysis_females45y)
## number of individuals
analysis_females45y %>%
  distinct(patid) %>%
  count()


# valid baseline HbA1c data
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
  filter(is.na(multi_drug_start_class) | multi_drug_start_class == 0) %>%
  filter(timeprevcombo_class >= 61) %>%
  filter(!is.na(prehba1c)) %>%
  filter(prehba1c >= 53) %>%
  filter(prehba1c <= 110)


# Final cohort
analysis_females45y <- analysis_females45y %>%
  analysis$cached("analysis_female45y", indexes=c("patid", "dstartdate", "drug_substance"))



# #####################################################

# #:-- All initiations post Jan 2019
# analysis_female45y <- t2d_1stinstance %>%
#   ## Exclusions based on type of drugsubstance: 
#   ### SU - non-gliclazide
#   ### TZD - rosiglitazone
#   ### GLP1-RA - lixisenatide, exenatide slow-release
#   ### MFN
#   filter(
#     drug_class != "MFN" & drug_class != "INS" &
#       drug_class != "Glinide" & drug_class != "Acarbose"
#   ) %>%
#   filter(
#     drug_substance != "Glimepiride" & drug_substance != "Lixisenatide" &
#       drug_substance != "Glipizide" & drug_substance != "Ertugliflozin" &
#       drug_substance != "Glibenclamide" & drug_substance != "Tolbutamide"
#   ) %>%
#   ## Exclusions
#   ### Currently treated with insulin
#   ### Initiating as first-line therapy
#   ### End-stage kidney disease
#   ### Age <18 or >80
#   # filter(is.na(INS) | INS != 1) %>% # removed this for sensitivity analysis
#   filter(drugline_all != 1) %>%
#   filter(!(preckdstage %in% c("stage 5"))) %>%
#   filter(dstartdate_age > 18 & dstartdate_age < 80) %>%
#   ## Exclusions
#   ### Multiple treatments on same day
#   ### Start within 61 days since last therapy
#   ### missing HbA1c
#   ### baseline HbA1c<53
#   ### baseline HbA1c>120
#   filter(multi_drug_start_class == 0) %>%
#   filter(timeprevcombo_class >= 61) %>%
#   filter(!is.na(prehba1c)) %>%
#   filter(prehba1c >= 53) %>%
#   filter(prehba1c <= 110) %>%
#   ## Exclusions
#   ### missing baseline (duration of diabetes)
#   mutate(t2dmduration = datediff(dstartdate, dm_diag_date_all)/365.25) %>%
#   filter(!is.na(t2dmduration)) %>%
#   # ## Exclusions
#   # ### Missing outcome HbA1c
#   mutate(posthba1cfinal = ifelse(is.na(posthba1c12m), posthba1c6m, posthba1c12m)) %>%  # generating posthba1c
#   # generating HbA1c month
#   mutate(hba1cmonth_12 = datediff(posthba1c12mdate, dstartdate) / 30) %>%
#   mutate(hba1cmonth_6 = datediff(posthba1c6mdate, dstartdate) / 30) %>%
#   mutate(hba1cmonth = ifelse(is.na(hba1cmonth_12), hba1cmonth_6, hba1cmonth_12)) %>%
#   filter(!is.na(posthba1cfinal)) %>%
#   analysis$cached("analysis_female45y", indexes=c("patid", "dstartdate", "drug_substance"))




