# BMI Subgroup Analysis Script (05.bmi_subgroup_analysis.R)

# Load libraries
library(tidyverse)
library(tableone)
library(viridis)
library(patchwork)


# Load and preprocess data as in 04.calibration.R
library(aurum)
library(rms)
source("Closedtest_functions/closedtest_continuous_function.R")
source("Scripts/02.impute_missingness.R")
source("Scripts/03.model_predictions.R")

# set up aurum
cprd = CPRDData$new(cprdEnv = "diabetes-jun2024", cprdConf = "~/.aurum.yaml")
analysis = cprd$analysis("pedro_mm")

# set up dataset
analysis_female45y_raw <- analysis_female45y_raw %>%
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

# Pre-processing dataset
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
  filter(sex == "Female") %>%
  filter(!(drug_substance %in% c("Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear")))

analysis <- analysis_edited

# Missing data imputation
analysis_mice_imputation <- imputation_methods(data = analysis,
                                               method = "mice", 
                                               mice.m = 5, 
                                               mice.maxit = 2,
                                               mice.ignore.vars = c("pated", "drug_substance", "drugclass", "hba1cmonth", "posthba1cfinal"))

# Predictions from datasets
analysis_prediction_mice <- predict_5drugmodel(analysis_mice_imputation,
                                               model = m1.5.final,
                                               drug_var = "drugclass",
                                               drugs = c("DPP4", "GLP1", "SGLT2", "SU", "TZD"))

# merge impute columns into main dataset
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

analysis_female45y <- analysis %>%
  filter(agetx <= 45) %>%
  filter(INS != 1)

# Create BMI categories and add observed response
analysis_female45y_bmi <- analysis_female45y %>%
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

# Table of characteristics by BMI category
clinical_vars <- c(
  "drugclass", # drug taken at the top
  "agetx", "t2dmduration", "ethnicity", "imd5", "smoke", "prehba1c", "prebmi", "preegfr", "pretotalcholesterol", "prehdl", "prealt", "drugline", "ncurrtx", "hba1cmonth", "posthba1cfinal", "observed_response"
)

bmi_table <- CreateTableOne(
  vars = clinical_vars,
  strata = "bmi_category",
  data = analysis_female45y_bmi,
  factorVars = c("drugclass", "ethnicity", "imd5", "smoke", "drugline", "ncurrtx"),
  includeNA = TRUE,
  test = FALSE
)

bmi_table_df <- print(
  bmi_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE,
  includeOverall = FALSE
)

write.csv(bmi_table_df, "Outputs/characteristics_females45y_by_bmi.csv", row.names = TRUE)

# Predicted vs observed side-by-side (per BMI facet) ----
# (Assumes pred.* columns exist in analysis_female45y_bmi)

drug_names <- c(
  "SGLT2" = "SGLT2i",
  "GLP1"= "GLP-1RA",
  "SU" = "SU",
  "DPP4" = "DPP4i",
  "TZD" = "TZD"
)

drug_colours_github <- c(
  "SGLT2" = "#E69F00",
  "GLP1"= "#56B4E9",
  "SU" = "#CC79A7",
  "DPP4" = "#0072B2",
  "TZD" = "#D55E00"
)

# Prepare data for side-by-side plot
bmi_drug_response <- analysis_female45y_bmi %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  pivot_longer(
    cols = starts_with("pred."),
    names_to = "drug",
    values_to = "pred_hba1c"
  ) %>%
  mutate(
    drug = str_replace(drug, "pred\\.", ""),
    drug = factor(drug, levels = c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    predicted_response = pred_hba1c - prehba1c
  ) %>%
  group_by(bmi_category, drug) %>%
  summarise(
    mean_predicted_response = mean(predicted_response, na.rm = TRUE),
    .groups = "drop"
  )

bmi_drug_observed <- analysis_female45y_bmi %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  group_by(bmi_category, drugclass) %>%
  summarise(
    mean_observed_response = mean(observed_response, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rename(drug = drugclass)

bmi_drug_pred_obs <- bind_rows(
  bmi_drug_response %>%
    transmute(bmi_category, drug, response = mean_predicted_response, type = "Predicted"),
  bmi_drug_observed %>%
    transmute(bmi_category, drug, response = mean_observed_response, type = "Observed")
)

plot_bmi_side_by_side <- bmi_drug_pred_obs %>%
  ggplot(aes(x = drug, y = response, fill = type)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black", size = 0.1) +
  facet_wrap(~bmi_category, ncol = 4) +
  scale_fill_manual(
    values = c(Predicted = "#a6cee3", Observed = "#1f78b4"),
    name = NULL
  ) +
  scale_y_continuous(limits = c(-15, 0), breaks = seq(-15, 0, 5)) +
  labs(
    x = NULL,
    y = "HbA1c response (mmol/mol)",
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom"
  )

pdf("Outputs/05.bmi_drug_pred_vs_obs_side_by_side.pdf", width = 8, height = 4)
plot_bmi_side_by_side
dev.off()
