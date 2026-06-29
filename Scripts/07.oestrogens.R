# ============================================================================
# 07. Oestrogen exposure and treatment response
#
# Explores whether recent pre-treatment oestrogen exposure is associated with
# treatment response.
#
# Requires: fivedrugmodel_5knot_share_20230823.Rdata (pre-fitted model)
#
# Overall flow:
#   1. Load the main cohort, impute predictors, and derive recent pre-treatment
#      oestrogen exposure and the 1-year weight change.
#   2. Fit baseline-adjusted linear models for HbA1c response and weight
#      response, overall.
#   3. Repeat the models within each drug class.
#   4. Print the effect estimates with 95% confidence intervals.
#
# Produces:
#   - Effect of oestrogen exposure on HbA1c response (overall and by drug class)
#   - Effect of oestrogen exposure on weight response (overall and by drug class)
# ============================================================================

# load libraries
library(tidyverse)
library(aurum)
library(rms)
library(mice)
# remotes::install_github("PM-Cardoso/cateval")
library(cateval)
library(viridis)
library(patchwork)
library(tableone)


# set up aurum
cprd = CPRDData$new(cprdEnv = "diabetes-jun2024", cprdConf = "~/.aurum.yaml")
analysis = cprd$analysis("pedro_mm")
output_path <- "Outputs"

## functions ----
is.integer64 <- function(x){
  class(x)=="integer64"
}

# load model
load("fivedrugmodel_5knot_share_20230823.Rdata")


# set up dataset
analysis_female45y_raw <- analysis_female45y_raw %>%
  analysis$cached("analysis_female45y") %>%
  # select variables needed (to shorten the load time)
  select(
    patid, dstartdate, drug_substance, drug_class,
    gender, dstartdate_age,
    t2dmduration, ethnicity_5cat,
    imd_decile, smoking_cat,
    prebmi, prehba1c, preegfr, pretotalcholesterol, prehdl, prealt,
    drugline_all, MFN, SGLT2, GLP1, DPP4, TZD, SU, INS,
    posthba1c12m, posthba1c12mdate, posthba1c6m, posthba1c6mdate,
    preweight, postweight12m, postweight6m,
    predrug_latest_oestrogens
  ) %>%
  collect() %>%
  mutate(patid=as.character(patid)) %>%
  mutate_if(is.integer64, as.integer) %>%
  group_by(patid, dstartdate, drug_class) %>%
  mutate(row = 1:n()) %>%
  ungroup() %>%
  filter(row == 1) %>%
  select(-row)

# final numbers for the secondary dataset
nrow(analysis_female45y_raw)
length(unique(analysis_female45y_raw$patid))


# Pre-processing dataset ########################################

analysis_edited <- analysis_female45y_raw %>%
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
    drugclass = drug_class,

    posthba1cfinal = ifelse(is.na(posthba1c12m), posthba1c6m, posthba1c12m), # generating posthba1c
# generating HbA1c month
    hba1cmonth_12 = difftime(posthba1c12mdate, dstartdate) / 30,
    hba1cmonth_6 = difftime(posthba1c6mdate, dstartdate) / 30,
    hba1cmonth = ifelse(is.na(hba1cmonth_12), hba1cmonth_6, hba1cmonth_12)
  ) %>%
  # cohort restriction for the oestrogen analysis
  filter(INS != 1) %>%
  filter(sex == "Female") %>%
  filter(agetx <= 45) %>%
  filter(!(drug_substance %in% c("Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear"))) %>%
  select(all_of(c(
    "pated", "agetx", "sex", "t2dmduration", "ethnicity",
    "drug_substance", "drugclass",
    "imd5", "smoke",
    "prebmi", "prehba1c", "preegfr", "pretotalcholesterol", "prehdl", "prealt",
    "drugline", "ncurrtx", "hba1cmonth",
    "posthba1cfinal"
  )
  )) %>%
  as.data.frame()

# Oestrogen exposure and weight response (1-year change)
analysis_additional_outcomes <- analysis_female45y_raw %>%
  mutate(
    pated = paste(patid, dstartdate, drug_class, sep = "."),
    predrug_oestrogens_time = difftime(predrug_latest_oestrogens, dstartdate, units = "days"),
    predrug_oestrogen = ifelse(predrug_oestrogens_time >= -365 & predrug_oestrogens_time <= 0, 1, 0),
    predrug_oestrogen = ifelse(is.na(predrug_oestrogen), 0, predrug_oestrogen),
    weight_response = ifelse(is.na(postweight12m), postweight6m, postweight12m) - preweight
  ) %>%
  select(pated, preweight, predrug_oestrogen, weight_response)


# Imputation of missing data #########################################


vars_to_exclude <- c("pated", "drug_substance", "drugclass", "hba1cmonth", "posthba1cfinal")


# Filter to only those that actually exist in your dataset
vars_to_exclude <- vars_to_exclude[vars_to_exclude %in% names(analysis_edited)]

# Create dataset for imputation (excluding specified variables)
vars_to_impute <- setdiff(names(analysis_edited), vars_to_exclude)
data_for_imputation <- analysis_edited[, vars_to_impute]

# Identify which values are missing in the dataset to be imputed
missing_indicator <- is.na(data_for_imputation)

# Perform multiple imputation (m=20 imputed datasets)
mice_m = 20; mice_maxit = 20
imputed_data <- mice(data_for_imputation, m = mice_m, method = 'pmm', maxit = mice_maxit, seed = 500, printFlag = TRUE)

# Extract all imputed datasets and calculate mean of imputed values
# Start with a copy of the imputed data
analysis_dataset_complete <- data_for_imputation

# For each variable with missing data, replace with mean of imputed values
for (var in names(data_for_imputation)) {
  if (any(missing_indicator[, var])) {
    # Extract imputed values for this variable across all m imputations
    imputed_values <- sapply(1:mice_m, function(i) {
      complete(imputed_data, action = i)[[var]]
    })
    # Calculate row-wise mean of imputed values
    mean_imputed <- rowMeans(imputed_values)
    # Replace missing values in original data with mean imputed values
    analysis_dataset_complete[missing_indicator[, var], var] <- mean_imputed[missing_indicator[, var]]
  }
}

# Add back the excluded variables
for (var in vars_to_exclude) {
  analysis_dataset_complete[[var]] <- analysis_edited[[var]]
}

analysis_imputed <- analysis_dataset_complete

# predictions from the model
analysis_imputed <- analysis_imputed %>%
  mutate(
    pred.SGLT2 = predict(m1.5.final, newdata = analysis_imputed %>% mutate(drugclass = "SGLT2")),
    pred.GLP1 = predict(m1.5.final, newdata = analysis_imputed %>% mutate(drugclass = "GLP1")),
    pred.DPP4 = predict(m1.5.final, newdata = analysis_imputed %>% mutate(drugclass = "DPP4")),
    pred.SU = predict(m1.5.final, newdata = analysis_imputed %>% mutate(drugclass = "SU")),
    pred.TZD = predict(m1.5.final, newdata = analysis_imputed %>% mutate(drugclass = "TZD"))
  )


# Oestrogen analysis dataset #########################################

# Join oestrogen exposure / weight response and derive observed HbA1c response
female45y <- analysis_imputed %>%
  left_join(
    analysis_additional_outcomes %>%
      select(pated, predrug_oestrogen, preweight, weight_response),
    by = "pated"
  ) %>%
  rename(oestrogen = predrug_oestrogen) %>%
  mutate(
    oestrogen = factor(oestrogen, levels = c(0, 1), labels = c("No", "Yes")),
    observed_response = posthba1cfinal - prehba1c
  )


# Effect of oestrogen on HbA1c response #########################################

# Overall effect
lm_oestrogen_effect <- lm(observed_response ~ oestrogen + prehba1c, data = female45y)
summary(lm_oestrogen_effect)
coef_oestrogen <- coef(summary(lm_oestrogen_effect))["oestrogenYes", "Estimate"]
se_oestrogen <- coef(summary(lm_oestrogen_effect))["oestrogenYes", "Std. Error"]
ci_low <- coef_oestrogen - 1.96 * se_oestrogen
ci_high <- coef_oestrogen + 1.96 * se_oestrogen
cat("\nEffect size of having taken oestrogen on treatment response (overall):\n")
cat(sprintf("Coefficient: %.2f\n95%% CI: [%.2f, %.2f]\n", coef_oestrogen, ci_low, ci_high))
# Coefficient: -0.01
# 95% CI: [-1.13, 1.11]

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
# DPP4: Coefficient: 0.13, 95% CI: [-1.96, 2.22]
# GLP1: Coefficient: 2.75, 95% CI: [-1.65, 7.14]
# SGLT2: Coefficient: 0.16, 95% CI: [-1.99, 2.31]
# SU: Coefficient: -2.07, 95% CI: [-3.93, -0.20]
# TZD: Coefficient: 2.26, 95% CI: [-1.83, 6.35]


# Effect of oestrogen on weight response #########################################

# Overall effect
lm_oestrogen_weight <- lm(weight_response ~ oestrogen + preweight, data = female45y)
summary(lm_oestrogen_weight)
coef_oestrogen_wt <- coef(summary(lm_oestrogen_weight))["oestrogenYes", "Estimate"]
se_oestrogen_wt <- coef(summary(lm_oestrogen_weight))["oestrogenYes", "Std. Error"]
ci_low_wt <- coef_oestrogen_wt - 1.96 * se_oestrogen_wt
ci_high_wt <- coef_oestrogen_wt + 1.96 * se_oestrogen_wt
cat("\nEffect size of having taken oestrogen on weight response (overall):\n")
cat(sprintf("Coefficient: %.2f\n95%% CI: [%.2f, %.2f]\n", coef_oestrogen_wt, ci_low_wt, ci_high_wt))
# Coefficient: 0.12
# 95% CI: [-0.37, 0.61]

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
# DPP4: Coefficient: 0.43, 95% CI: [-0.40, 1.26]
# GLP1: Coefficient: -0.53, 95% CI: [-2.18, 1.12]
# SGLT2: Coefficient: -0.44, 95% CI: [-1.54, 0.66]
# SU: Coefficient: -0.45, 95% CI: [-1.20, 0.30]
# TZD: Coefficient: 0.36, 95% CI: [-1.31, 2.03]
