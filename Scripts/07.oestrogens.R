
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
    posthba1cfinal, INS
  ) %>%
  collect() %>%
  mutate(patid=as.character(patid)) %>%
  mutate_if(is.integer64, as.integer)

additional_outcomes <- additional_outcomes %>%
  analysis$cached("analysis_female45y") %>%
  select(
    patid, dstartdate, drug_class,
    predrug_latest_oestrogens, preweight, postweight12m, postweight6m
  ) %>%
  collect() %>%
  mutate(patid=as.character(patid)) %>%
  mutate_if(is.integer64, as.integer) %>%
  mutate(
    pated = paste(patid, dstartdate, drug_class, sep = ".")
  )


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
  filter(agetx <= 45) %>%
  filter(!(drug_substance %in% c("Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear")))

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

## join oestrogens data and find 1yr difference
additional_outcomes <- additional_outcomes %>%
    mutate(
        pated = paste(patid, dstartdate, drug_class, sep = "."),
        predrug_oestrogens_time = difftime(predrug_latest_oestrogens, dstartdate, units = "days"),
        predrug_oestrogen = ifelse(predrug_oestrogens_time >= -365 & predrug_oestrogens_time <= 0, 1, 0),
        predrug_oestrogen = ifelse(is.na(predrug_oestrogen), 0, predrug_oestrogen),
        weight_response = ifelse(is.na(postweight12m), postweight6m, postweight12m) - preweight
    )

female45y <- female45y %>%
    left_join(
        additional_outcomes %>%
            select(pated, predrug_oestrogen, weight_response),
        by = "pated"
    ) %>%
    rename(oestrogen = predrug_oestrogen) %>%
    mutate(oestrogen = factor(oestrogen, levels = c(0, 1), labels = c("No", "Yes"))) %>%
    mutate(
        observed_response = posthba1cfinal - prehba1c
    )


# Model effect size of having taken oestrogen on treatment response
# Overall effect
lm_oestrogen_effect <- lm(observed_response ~ oestrogen + prehba1c, data = female45y)
summary(lm_oestrogen_effect)
coef_oestrogen <- coef(summary(lm_oestrogen_effect))["oestrogenYes", "Estimate"]
se_oestrogen <- coef(summary(lm_oestrogen_effect))["oestrogenYes", "Std. Error"]
ci_low <- coef_oestrogen - 1.96 * se_oestrogen
ci_high <- coef_oestrogen + 1.96 * se_oestrogen
cat("\nEffect size of having taken oestrogen on treatment response (overall):\n")
cat(sprintf("Coefficient: %.2f\n95%% CI: [%.2f, %.2f]\n", coef_oestrogen, ci_low, ci_high))
# Coefficient: 0.82
# 95% CI: [-0.30, 1.94]

# Effect by drug class
drug_classes <- unique(female45y$drugclass)
cat("\nEffect size of oestrogen by drug class:\n")
for (dc in drug_classes) {
    subdata <- female45y %>% filter(drugclass == dc)
    lm_dc <- lm(observed_response ~ oestrogen + prehba1c, data = subdata)
    coef_dc <- coef(summary(lm_dc))["oestrogenYes", "Estimate"]
    se_dc <- coef(summary(lm_dc))["oestrogenYes", "Std. Error"]
    ci_low_dc <- coef_dc - 1.96 * se_dc
    ci_high_dc <- coef_dc + 1.96 * se_dc
    cat(sprintf("%s: Coefficient: %.2f, 95%% CI: [%.2f, %.2f]\n", dc, coef_dc, ci_low_dc, ci_high_dc))
}
# DPP4: Coefficient: 0.38, 95% CI: [-1.81, 2.56]
# GLP1: Coefficient: 3.38, 95% CI: [-1.11, 7.87]
# SGLT2: Coefficient: 1.37, 95% CI: [-1.08, 3.82]
# SU: Coefficient: -0.88, 95% CI: [-2.83, 1.07]
# TZD: Coefficient: 2.21, 95% CI: [-0.39, 4.81]


# Effect of oestrogen on weight response (overall and by drug class)
# Assumes variable 'weight_response' exists (e.g., postweight12m - preweight or similar)


# Overall effect
lm_oestrogen_weight <- lm(weight_response ~ oestrogen + preweight, data = female45y)
summary(lm_oestrogen_weight)
coef_oestrogen_wt <- coef(summary(lm_oestrogen_weight))["oestrogenYes", "Estimate"]
se_oestrogen_wt <- coef(summary(lm_oestrogen_weight))["oestrogenYes", "Std. Error"]
ci_low_wt <- coef_oestrogen_wt - 1.96 * se_oestrogen_wt
ci_high_wt <- coef_oestrogen_wt + 1.96 * se_oestrogen_wt
cat("\nEffect size of having taken oestrogen on weight response (overall):\n")
cat(sprintf("Coefficient: %.2f\n95%% CI: [%.2f, %.2f]\n", coef_oestrogen_wt, ci_low_wt, ci_high_wt))
# Coefficient: 0.84
# 95% CI: [0.35, 1.33]


# Effect by drug class
cat("\nEffect size of oestrogen on weight response by drug class:\n")
for (dc in unique(female45y$drugclass)) {
    subdata <- female45y %>% filter(drugclass == dc)
    lm_dc_wt <- lm(weight_response ~ oestrogen + preweight, data = subdata)
    coef_dc_wt <- coef(summary(lm_dc_wt))["oestrogenYes", "Estimate"]
    se_dc_wt <- coef(summary(lm_dc_wt))["oestrogenYes", "Std. Error"]
    ci_low_dc_wt <- coef_dc_wt - 1.96 * se_dc_wt
    ci_high_dc_wt <- coef_dc_wt + 1.96 * se_dc_wt
    cat(sprintf("%s: Coefficient: %.2f, 95%% CI: [%.2f, %.2f]\n", dc, coef_dc_wt, ci_low_dc_wt, ci_high_dc_wt))

}
# DPP4: Coefficient: 0.89, 95% CI: [-0.00, 1.78]
# GLP1: Coefficient: -0.01, 95% CI: [-1.72, 1.70]
# SGLT2: Coefficient: 0.45, 95% CI: [-0.71, 1.62]
# SU: Coefficient: -0.07, 95% CI: [-0.82, 0.69]
# TZD: Coefficient: -0.09, 95% CI: [-1.17, 0.99]
