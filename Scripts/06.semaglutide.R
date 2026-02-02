
# Load libraries
library(tidyverse)
library(tableone)
library(viridis)
library(patchwork)
library(aurum)
library(rms)


## Functions
is.integer64 <- function(x){
  class(x)=="integer64"
}


source("Closedtest_functions/closedtest_continuous_function.R")
source("Scripts/02.impute_missingness.R")
source("Scripts/03.model_predictions.R")


## Load model
load("fivedrugmodel_5knot_share_20230823.Rdata")


## Set up aurum
cprd = CPRDData$new(cprdEnv = "diabetes-jun2024", cprdConf = "~/.aurum.yaml")
analysis = cprd$analysis("pedro_mm")

## Set up dataset
raw_female45y <- raw_female45y %>%
  analysis$cached("analysis_female45y") %>%
  select(
    patid, dstartdate, 
    gender, dstartdate_age,
    t2dmduration, ethnicity_5cat,
    drug_substance, drug_class,
    imd_decile, smoking_cat,
    prebmi, prehba1c, preegfr, pretotalcholesterol, prehdl, prealt,
    drugline_all, MFN, SGLT2, GLP1, DPP4, TZD, SU, hba1cmonth,
    posthba1cfinal, INS,
    preweight, postweight12m, postweight6m,
    presbp, postsbp12m, postsbp6m,
    stopdrug_3m_3mFU, postdrug_first_dka
  ) %>%
  collect() %>%
  mutate(patid=as.character(patid)) %>%
  mutate_if(is.integer64, as.integer)

## Pre-processing dataset
female45y_edited <- raw_female45y %>%
  mutate(
    pated = paste(patid, dstartdate, drug_class, sep = "."),
    sex = factor(gender, levels = c(1, 2), labels = c("Male", "Female")),
    agetx = dstartdate_age,
    ethnicity = ifelse(is.na(ethnicity_5cat), 5, ethnicity_5cat),
    ethnicity = factor(ethnicity, levels = c(0:5), labels = c("White", "South Asian", "Black", "Other", "Mixed", "Missing")),
    smoke = ifelse(is.na(smoking_cat), "Not recorded", smoking_cat),
    smoke = factor(smoke, levels = c("Non-smoker", "Active smoker", "Ex-smoker", "Not recorded")),
    imd5 = ifelse(is.na(imd_decile), 5, imd_decile),
    imd5 = factor(ceiling(imd5/2), levels = c(1, 2, 3, 4, 5), labels = c("1 (least)", "2", "3", "4", "5 (most)")),
    ncurrtx = MFN + SGLT2 + GLP1 + DPP4 + TZD + SU,
    ncurrtx = ifelse(ncurrtx > 4, 4, ncurrtx),
    ncurrtx = factor(ncurrtx, levels = c(1:4), labels = c("1", "2", "3", "4+")),
    drugline = ifelse(drugline_all > 5, 5, drugline_all),
    drugline = factor(drugline, levels = c(2:5), labels = c("2", "3", "4", "5+")),
    drugclass = drug_class
  ) %>%
  group_by(pated) %>%
  mutate(row = 1:n()) %>%
  ungroup() %>%
  filter(row == 1) %>%
  select(-row) %>%
  select(all_of(c(
    "pated", "agetx", "sex", "t2dmduration", "ethnicity",
    "drug_substance", "drugclass",
    "imd5", "smoke",
    "prebmi", "prehba1c", "preegfr", "pretotalcholesterol", "prehdl", "prealt",
    "drugline", "ncurrtx", "hba1cmonth", "INS",
    "posthba1cfinal"
  ))) %>%
  as.data.frame() %>%
  filter(INS != 1) %>%
  filter(sex == "Female") %>%
  filter(agetx <= 45)
#   filter(!(drug_substance %in% c("Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear")))

analysis <- female45y_edited

## Missing data imputation
analysis_mice_imputation <- imputation_methods(data = analysis,
                                               method = "mice", 
                                               mice.m = 5, 
                                               mice.maxit = 2,
                                               mice.ignore.vars = c("pated", "drug_substance", "drugclass", "hba1cmonth", "posthba1cfinal"))

## Predictions from datasets
analysis_prediction_mice <- predict_5drugmodel(analysis_mice_imputation,
                                               model = m1.5.final,
                                               drug_var = "drugclass",
                                               drugs = c("DPP4", "GLP1", "SGLT2", "SU", "TZD"))

## Merge impute columns into main dataset
analysis <- analysis %>%
  select(-c("prebmi", "preegfr", "pretotalcholesterol", "prehdl", "prealt")) %>%
  cbind(
    analysis_prediction_mice %>%
      select(contains("mice_impute")) %>%
      rename_with(~ str_replace(., "_mice_impute", "")),
    analysis_prediction_mice %>%
      select(contains("pred.mice")) %>%
      rename_with(~ str_replace(., "pred\\.mice\\.", "pred."))
  )

female45y <- analysis

## Create BMI categories and add observed response
female45y_bmi <- female45y %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30 ~ "BMI: <30 kg/m²",
      prebmi < 35 ~ "BMI: 30-<35 kg/m²",
      prebmi < 40 ~ "BMI: 35-<40 kg/m²",
      TRUE ~ "BMI: ≥40 kg/m²"
    ),
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: ≥40 kg/m²", "Missing")),
    observed_response = posthba1cfinal - prehba1c
  )

## Compare observed response between GLP1 subgroups
female45y_bmi_glp1 <- female45y_bmi %>%
  filter(drugclass == "GLP1") %>%
  mutate(
    glp1_subgroup = case_when(
      drug_substance == "Low-dose semaglutide" ~ "Low-dose semaglutide",
      drug_substance == "Oral semaglutide" ~ "Oral semaglutide",
      drug_substance == "Semaglutide, dose unclear" ~ NA_character_,
      TRUE ~ "Other GLP1"
    )
  ) %>%
  drop_na(glp1_subgroup)

# Summarise observed response by GLP1 subgroup
glp1_obs_response_summary <- female45y_bmi_glp1 %>%
  group_by(glp1_subgroup) %>%
  summarise(
    n = n(),
    mean_pre = mean(prehba1c, na.rm = TRUE),
    sd_pre = sd(prehba1c, na.rm = TRUE),
    mean_response = mean(observed_response, na.rm = TRUE),
    sd_response = sd(observed_response, na.rm = TRUE),
    .groups = "drop"
  )

# Print summary table
print(glp1_obs_response_summary %>% t())

# Model difference in observed response: low-dose semaglutide vs other GLP1s
female45y_bmi_glp1_labeled <- female45y_bmi %>%
  filter(drugclass == "GLP1") %>%
  mutate(
    glp1_subgroup = case_when(
      drug_substance == "Low-dose semaglutide" ~ "Low-dose semaglutide",
      TRUE ~ "Other GLP1"
    )
  )

# Linear model: observed_response ~ glp1_subgroup
lm_glp1_diff <- lm(observed_response ~ glp1_subgroup, data = female45y_bmi_glp1_labeled)
summary(lm_glp1_diff)

# Extract coefficient and confidence interval
coef_diff <- coef(summary(lm_glp1_diff))["glp1_subgroupOther GLP1", "Estimate"]
se_diff <- coef(summary(lm_glp1_diff))["glp1_subgroupOther GLP1", "Std. Error"]
ci_low <- coef_diff - 1.96 * se_diff
ci_high <- coef_diff + 1.96 * se_diff

cat("Difference in observed response (Other GLP1 vs Low-dose semaglutide):\n")
cat(sprintf("Coefficient: %.2f\n95%% CI: [%.2f, %.2f]\n", coef_diff, ci_low, ci_high))
# Coefficient: 8.79
# 95% CI: [6.98, 10.61]