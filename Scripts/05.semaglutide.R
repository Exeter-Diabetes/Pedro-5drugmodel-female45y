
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
    drugline_all, MFN, SGLT2, GLP1, DPP4, TZD, SU, 
    posthba1c12m, posthba1c12mdate, posthba1c6m, posthba1c6mdate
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
mice_m = 3; mice_maxit = 3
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

#############################################################


# set up dataset
analysis_female45y_semaglutide_raw <- analysis_female45y_semaglutide_raw %>%
  analysis$cached("analysis_female45y_semaglutide") %>%
  # select variables needed (to shorten the load time)
  select(
    patid, dstartdate, drug_substance, drug_class,
    gender, dstartdate_age,
    t2dmduration, ethnicity_5cat,
    imd_decile, smoking_cat,
    prebmi, prehba1c, preegfr, pretotalcholesterol, prehdl, prealt,
    drugline_all, MFN, SGLT2, GLP1, DPP4, TZD, SU, 
    posthba1c12m, posthba1c12mdate, posthba1c6m, posthba1c6mdate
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
nrow(analysis_female45y_semaglutide_raw)
length(unique(analysis_female45y_semaglutide_raw$patid))


# Pre-processing dataset ########################################

analysis_semaglutide_edited <- analysis_female45y_semaglutide_raw %>%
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


# Imputation of missing data for semaglutide #########################################

# Combine the imputed traditional dataset with the new semaglutide dataset
analysis_combined <- bind_rows(
  analysis_imputed,
  analysis_semaglutide_edited
)

# Perform imputation on combined dataset
vars_to_exclude_combined <- c("pated", "drug_substance", "drugclass", "hba1cmonth", "posthba1cfinal")
vars_to_exclude_combined <- vars_to_exclude_combined[vars_to_exclude_combined %in% names(analysis_combined)]

# Create dataset for imputation (excluding specified variables)
vars_to_impute_combined <- setdiff(names(analysis_combined), vars_to_exclude_combined)
data_for_imputation_combined <- analysis_combined[, vars_to_impute_combined]

# Identify which values are missing in the dataset to be imputed
missing_indicator_combined <- is.na(data_for_imputation_combined)

# Perform multiple imputation (m=3 imputed datasets)
mice_m_combined = 3; mice_maxit_combined = 3
imputed_data_combined <- mice(data_for_imputation_combined, m = mice_m_combined, method = 'pmm', 
                              maxit = mice_maxit_combined, seed = 500, printFlag = TRUE)

# Extract all imputed datasets and calculate mean of imputed values
analysis_dataset_complete_combined <- data_for_imputation_combined

# For each variable with missing data, replace with mean of imputed values
for (var in names(data_for_imputation_combined)) {
  if (any(missing_indicator_combined[, var])) {
    # Extract imputed values for this variable across all m imputations
    imputed_values_combined <- sapply(1:mice_m_combined, function(i) {
      complete(imputed_data_combined, action = i)[[var]]
    })
    # Calculate row-wise mean of imputed values
    mean_imputed_combined <- rowMeans(imputed_values_combined)
    # Replace missing values in original data with mean imputed values
    analysis_dataset_complete_combined[missing_indicator_combined[, var], var] <- mean_imputed_combined[missing_indicator_combined[, var]]
  }
}

# Add back the excluded variables
for (var in vars_to_exclude_combined) {
  analysis_dataset_complete_combined[[var]] <- analysis_combined[[var]]
}

analysis_combined_imputed <- analysis_dataset_complete_combined

# Extract only the semaglutide observations from the combined imputed dataset
analysis_semaglutide_imputed <- analysis_combined_imputed %>%
  filter(drug_substance %in% c("Oral semaglutide", "Low-dose semaglutide")) %>%
  mutate(patid = sub("\\..*$", "", pated)) %>%
  filter(!(patid == "6678375721618" & drug_substance == "Low-dose semaglutide" & prealt == 16)) %>%
  select(-patid)


# Table of characteristics for semaglutide type #########################################

analysis_semaglutide_characteristics <- analysis_semaglutide_edited %>%
  filter(!is.na(posthba1cfinal)) %>%
  mutate(patid = sub("\\..*$", "", pated)) %>%
  filter(!(patid == "6678375721618" & drug_substance == "Low-dose semaglutide" & prealt == 16)) %>%
  select(-patid) %>%
  mutate(
    semaglutide_type = ifelse(str_detect(tolower(drug_substance), "oral semaglutide"), "Oral Semaglutide", "S.c. Semaglutide"),
    semaglutide_type = factor(semaglutide_type, levels = c("S.c. Semaglutide", "Oral Semaglutide")),
    observed_response = posthba1cfinal - prehba1c,
    # Missing data indicators for key variables
    missing_agetx = as.numeric(is.na(agetx)),
    missing_t2dmduration = as.numeric(is.na(t2dmduration)),
    missing_prehba1c = as.numeric(is.na(prehba1c)),
    missing_preegfr = as.numeric(is.na(preegfr)),
    missing_pretotalcholesterol = as.numeric(is.na(pretotalcholesterol)),
    missing_prehdl = as.numeric(is.na(prehdl)),
    missing_prealt = as.numeric(is.na(prealt))
  )

## Clinical variables for characteristics table
clinical_vars_semaglutide <- c(
  "agetx", "missing_agetx", "t2dmduration", "missing_t2dmduration", "ethnicity", "imd5", "smoke", 
  "prebmi", "prehba1c", "missing_prehba1c", "preegfr", "missing_preegfr", "pretotalcholesterol", "missing_pretotalcholesterol", 
  "prehdl", "missing_prehdl", "prealt", "missing_prealt", "drugline", "ncurrtx", "hba1cmonth", "posthba1cfinal", "observed_response"
)

semaglutide_type_table <- CreateTableOne(
  vars = clinical_vars_semaglutide,
  strata = "semaglutide_type",
  data = analysis_semaglutide_characteristics,
  factorVars = c("ethnicity", "imd5", "smoke", "drugline", "ncurrtx", "missing_agetx", "missing_t2dmduration", "missing_prehba1c", "missing_preegfr", "missing_pretotalcholesterol", "missing_prehdl", "missing_prealt"),
  includeNA = TRUE,
  test = FALSE
)

## Export table
semaglutide_type_table_df <- print(
  semaglutide_type_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Add overall column manually
semaglutide_type_overall_table <- CreateTableOne(
  vars = clinical_vars_semaglutide,
  data = analysis_semaglutide_characteristics,
  factorVars = c("ethnicity", "imd5", "smoke", "drugline", "ncurrtx", "missing_agetx", "missing_t2dmduration", "missing_prehba1c", "missing_preegfr", "missing_pretotalcholesterol", "missing_prehdl", "missing_prealt"),
  includeNA = TRUE,
  test = FALSE
)

semaglutide_type_overall_table_df <- print(
  semaglutide_type_overall_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Combine tables
semaglutide_type_table_combined <- cbind(semaglutide_type_table_df, Overall = semaglutide_type_overall_table_df)

write.csv(semaglutide_type_table_combined, "Outputs/05.characteristics_semaglutide_by_type.csv", row.names = TRUE)


# Analysis of HbA1c #########################################

analysis_semaglutide <- analysis_semaglutide_imputed %>%
  filter(!is.na(posthba1cfinal))

# predictions from the model
analysis_semaglutide <- analysis_semaglutide %>%
  mutate(
    pred.SGLT2 = predict(m1.5.final, newdata = analysis_semaglutide %>% mutate(drugclass = "SGLT2")),
    pred.GLP1 = predict(m1.5.final, newdata = analysis_semaglutide %>% mutate(drugclass = "GLP1")),
    pred.DPP4 = predict(m1.5.final, newdata = analysis_semaglutide %>% mutate(drugclass = "DPP4")),
    pred.SU = predict(m1.5.final, newdata = analysis_semaglutide %>% mutate(drugclass = "SU")),
    pred.TZD = predict(m1.5.final, newdata = analysis_semaglutide %>% mutate(drugclass = "TZD"))
  )

# number of patients
nrow(analysis_semaglutide)
length(unique(analysis_semaglutide %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid) %>% unlist()))

nrow(analysis_semaglutide %>% filter(drug_substance == "Low-dose semaglutide"))
length(unique(analysis_semaglutide %>% filter(drug_substance == "Low-dose semaglutide") %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid) %>% unlist()))

nrow(analysis_semaglutide %>% filter(drug_substance == "Oral semaglutide"))
length(unique(analysis_semaglutide %>% filter(drug_substance == "Oral semaglutide") %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid) %>% unlist()))


analysis_glp1 <- analysis_imputed %>%
  filter(!is.na(posthba1cfinal)) %>%
  filter(drugclass == "GLP1")

# predictions from the model
analysis_glp1 <- analysis_glp1 %>%
  mutate(
    pred.SGLT2 = predict(m1.5.final, newdata = analysis_glp1 %>% mutate(drugclass = "SGLT2")),
    pred.GLP1 = predict(m1.5.final, newdata = analysis_glp1 %>% mutate(drugclass = "GLP1")),
    pred.DPP4 = predict(m1.5.final, newdata = analysis_glp1 %>% mutate(drugclass = "DPP4")),
    pred.SU = predict(m1.5.final, newdata = analysis_glp1 %>% mutate(drugclass = "SU")),
    pred.TZD = predict(m1.5.final, newdata = analysis_glp1 %>% mutate(drugclass = "TZD"))
  )

# number of patients
nrow(analysis_glp1)
length(unique(analysis_glp1 %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid) %>% unlist()))


## prediction adjustment for low-dose semaglutide
lm("posthba1cfinal - pred.GLP1 ~ 1", data = analysis_semaglutide %>% 
  filter(drug_substance == "Low-dose semaglutide")) %>% summary()
## coeficient confidence interval
lm("posthba1cfinal - pred.GLP1 ~ 1", data = analysis_semaglutide %>% 
     filter(drug_substance == "Low-dose semaglutide")) %>% confint()

# Compare drug type subtype response #########################################

## Linear model (pre HbA1c adjusted) for semaglutide
model_semaglutide <- lm(posthba1cfinal ~ drug_substance + prehba1c, data = analysis_semaglutide)

# Predictions table
avg_prehba1c <- mean(analysis_semaglutide$prehba1c, na.rm = TRUE)

pred_data_semaglutide <- expand_grid(
  drug_substance = unique(analysis_semaglutide$drug_substance),
  prehba1c = avg_prehba1c
)

pred_fit_semaglutide <- predict(model_semaglutide, newdata = pred_data_semaglutide, se.fit = TRUE)

pred_table_semaglutide <- pred_data_semaglutide %>%
  mutate(
    pred_hba1c = pred_fit_semaglutide$fit,
    se = pred_fit_semaglutide$se.fit,
    ci_lower = pred_hba1c - 1.96 * se,
    ci_upper = pred_hba1c + 1.96 * se
  ) %>%
  select(-se)

print(pred_table_semaglutide)
#   drug_substance       prehba1c drugline ncurrtx pred_hba1c ci_lower ci_upper
#   <chr>                   <dbl> <fct>    <fct>        <dbl>    <dbl>    <dbl>
# 1 Low-dose semaglutide     73.3 2        1             55.1     53.7     56.4
# 2 Oral semaglutide         73.3 2        1             64.4     62.0     66.8

####
#### Low-dose semaglutide
####  Oral semaglutide different
####

## Linear model (per HbA1c adjusted) for all GLP-1RA
analysis_glp1_semaglutide <- analysis_glp1 %>%
  filter(drugclass == "GLP1") %>%
  mutate(drug_class_new = "Other GLP-1RA") %>%
  rbind(
    analysis_semaglutide %>%
      mutate(drug_class_new = ifelse(str_detect(tolower(drug_substance), "oral semaglutide"), "Oral Semaglutide", "S.c. Semaglutide"))
  ) %>%
  mutate(drug_class_new = factor(drug_class_new, levels = c("Other GLP-1RA", "S.c. Semaglutide", "Oral Semaglutide")))

analysis_glp1_semaglutide %>%
  group_by(drug_class_new) %>%
  summarise(
    n = n(),
    mean_prehba1c = mean(prehba1c, na.rm = TRUE),
    sd_prehba1c = sd(prehba1c, na.rm = TRUE),
    # mean_posthba1cfinal = mean(posthba1cfinal, na.rm = TRUE),
    response = mean(posthba1cfinal - prehba1c, na.rm = TRUE),
    sd_response = sd(posthba1cfinal - prehba1c, na.rm = TRUE),
   .groups = "drop"
  ) %>%
  print()


model_glp1 <- lm(posthba1cfinal ~ drug_class_new + prehba1c, data = analysis_glp1_semaglutide)

# Predictions table for drugline == 2, ncurrtx = 1
avg_prehba1c_glp1 <- mean(analysis_glp1_semaglutide$prehba1c, na.rm = TRUE)

pred_data_glp1 <- expand_grid(
  drug_class_new = unique(analysis_glp1_semaglutide$drug_class_new),
  prehba1c = avg_prehba1c_glp1,
  drugline = factor("2", levels = c("2", "3", "4", "5+")),
  ncurrtx = factor("1", levels = c("1", "2", "3", "4+"))
)

pred_fit_glp1 <- predict(model_glp1, newdata = pred_data_glp1, se.fit = TRUE)

pred_table_glp1 <- pred_data_glp1 %>%
  mutate(
    pred_hba1c = pred_fit_glp1$fit,
    se = pred_fit_glp1$se.fit,
    ci_lower = pred_hba1c - 1.96 * se,
    ci_upper = pred_hba1c + 1.96 * se
  ) %>%
  select(-se)

print(pred_table_glp1)
#   drug_class_new   prehba1c drugline ncurrtx pred_hba1c ci_lower ci_upper
#   <fct>               <dbl> <fct>    <fct>        <dbl>    <dbl>    <dbl>
# 1 Other GLP-1RA        75.2 2        1             65.9     65.1     66.8
# 2 S.c. Semaglutide     75.2 2        1             56.2     54.7     57.7
# 3 Oral Semaglutide     75.2 2        1             65.5     62.8     68.2



##################################

# Observed outcomes #########################################

## Observed outcomes by drug type
obs_table_glp1 <- analysis_glp1_semaglutide %>%
  mutate(drug_class_new_2 = factor(drug_class_new, levels = c("Other GLP-1RA", "S.c. Semaglutide", "Oral Semaglutide"), labels = c("Other GLP-1RA", "S.c. Semaglutide", "Other GLP-1RA"))) %>%
  group_by(drug_class_new_2) %>%
  summarise(
    n = n(),
    obs_hba1c = mean(posthba1cfinal, na.rm = TRUE),
    se = sd(posthba1cfinal, na.rm = TRUE) / sqrt(sum(!is.na(posthba1cfinal))),
    ci_lower = obs_hba1c - 1.96 * se,
    ci_upper = obs_hba1c + 1.96 * se,
    .groups = "drop"
  ) %>%
  select(-se)

print(obs_table_glp1)
#   drug_class_new_2     n obs_hba1c ci_lower ci_upper
#   <fct>            <int>     <dbl>    <dbl>    <dbl>
# 1 Other GLP-1RA     1515      66.2     65.3     67.1
# 2 S.c. Semaglutide   414      55.1     53.5     56.6

## Observed outcomes by drug_class_new and BMI category
# Get BMI categories from pre-imputation dataset

obs_table_glp1_bmi <- analysis_glp1_semaglutide %>%
  left_join(analysis_edited %>%
  select(pated, prebmi) %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30 ~ "BMI: <30 kg/m²",
      prebmi < 35 ~ "BMI: 30-<35 kg/m²",
      prebmi < 40 ~ "BMI: 35-<40 kg/m²",
      TRUE ~ "BMI: >=40 kg/m²"
    ),
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing"))
  ) %>%
  select(pated, bmi_category), by = "pated") %>%
  group_by(bmi_category, drug_class_new) %>%
  summarise(
    n = n(),
    obs_hba1c = mean(posthba1cfinal, na.rm = TRUE),
    se = sd(posthba1cfinal, na.rm = TRUE) / sqrt(sum(!is.na(posthba1cfinal))),
    ci_lower = obs_hba1c - 1.96 * se,
    ci_upper = obs_hba1c + 1.96 * se,
    .groups = "drop"
  ) %>%
  select(-se)

print(obs_table_glp1_bmi)

# Plot of observed outcomes by BMI category and drug_class_new
# Define colors for GLP-1 drugs
glp1_colours <- c(
  "Other GLP-1RA" = "#56B4E9",
  "S.c. Semaglutide" = "#66C2A5",
  "Oral Semaglutide" = "#FC8D62"
)

# Create BMI categories from pre-imputation dataset
bmi_categories_glp1 <- analysis_edited %>%
  select(pated, prebmi) %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30 ~ "BMI: <30 kg/m²",
      prebmi < 35 ~ "BMI: 30-<35 kg/m²",
      prebmi < 40 ~ "BMI: 35-<40 kg/m²",
      TRUE ~ "BMI: >=40 kg/m²"
    ),
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing", "Overall"))
  ) %>%
  select(pated, bmi_category)

# Calculate HbA1c response and combine BMI-stratified and overall
obs_plot_data_glp1_bmi <- analysis_glp1_semaglutide %>%
  left_join(bmi_categories_glp1, by = "pated") %>%
  mutate(observed_response = posthba1cfinal - prehba1c)

# Get BMI-stratified response
bmi_response_glp1 <- obs_plot_data_glp1_bmi %>%
  filter(bmi_category != "Overall") %>%
  group_by(bmi_category, drug_class_new) %>%
  summarise(
    n = n(),
    response = mean(observed_response, na.rm = TRUE),
    se = sd(observed_response, na.rm = TRUE) / sqrt(sum(!is.na(observed_response))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  rename(drug = drug_class_new)

# Get overall response
overall_response_glp1 <- obs_plot_data_glp1_bmi %>%
  group_by(drug_class_new) %>%
  summarise(
    n = n(),
    response = mean(observed_response, na.rm = TRUE),
    se = sd(observed_response, na.rm = TRUE) / sqrt(sum(!is.na(observed_response))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  rename(drug = drug_class_new) %>%
  mutate(bmi_category = factor("Overall", levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing", "Overall")))

# Combine BMI and overall
plot_data_glp1_combined <- bind_rows(bmi_response_glp1, overall_response_glp1)

# Get total n and create facet labels
bmi_totals_glp1_combined <- plot_data_glp1_combined %>%
  group_by(bmi_category) %>%
  summarise(total_n = sum(n), .groups = "drop")

obs_plot_glp1_bmi_final <- plot_data_glp1_combined %>%
  left_join(bmi_totals_glp1_combined, by = "bmi_category")

# Create facet labels for plot
obs_plot_glp1_bmi_plot <- obs_plot_glp1_bmi_final %>%
  mutate(
    facet_label = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
    facet_label = factor(facet_label, levels = unique(facet_label[order(match(bmi_category, c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing", "Overall")))]))
  )

# Plot side-by-side
plot_glp1_bmi_side_by_side <- obs_plot_glp1_bmi_plot %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.8, color = "black") +
  scale_fill_manual(values = glp1_colours, name = NULL) +
  # scale_y_continuous(limits = c(-15, 0), breaks = seq(-15, 0, 5)) +
  facet_wrap(~facet_label, nrow = 1) +
  labs(
    x = NULL,
    y = "HbA1c response (mmol/mol)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom",
    strip.text = element_text(size = 10)
  )

ggsave(
  paste0(output_path, "/05.glp1_semaglutide_obs_by_bmi.pdf"),
  plot_glp1_bmi_side_by_side,
  width = 14,
  height = 4
)

# Plot for overall only
plot_glp1_overall <- obs_plot_glp1_bmi_plot %>%
  filter(bmi_category == "Overall") %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.8, color = "black") +
  scale_fill_manual(values = glp1_colours, name = NULL) +
  # facet_wrap(~facet_label, nrow = 1) +
  labs(
    x = NULL,
    y = "HbA1c response (mmol/mol)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    legend.position = "bottom",
  )

ggsave(
  paste0(output_path, "/05.glp1_semaglutide_obs_overall.pdf"),
  plot_glp1_overall,
  width = 6,
  height = 3
)

# Export table to Excel
writexl::write_xlsx(obs_plot_glp1_bmi_final, "Outputs/05.glp1_semaglutide_obs_by_bmi.xlsx")



##################################

# Secondary outcomes #########################################

# Pull only additional outcomes and join back to the semaglutide cohort
analysis_outcomes_only <- analysis_female45y_raw %>%
  analysis$cached("analysis_female45y_semaglutide") %>%
  select(
    patid, dstartdate, drug_class, drug_substance,
    preweight, postweight12m, postweight6m,
    presbp, postsbp12m, postsbp6m,
    stopdrug_3m_3mFU, postdrug_first_dka, postdrug_first_hypoglycaemia
  ) %>%
  filter(drug_substance == "Low-dose semaglutide" | drug_substance == "Oral semaglutide") %>%
  collect() %>%
  mutate(patid = as.character(patid)) %>%
  mutate_if(is.integer64, as.integer) %>%
  group_by(patid, dstartdate, drug_class) %>%
  mutate(row = 1:n()) %>%
  ungroup() %>%
  filter(row == 1) %>%
  select(-row) %>%
  mutate(pated = paste(patid, dstartdate, drug_class, sep = ".")) %>%
  mutate(
    postweightfinal = ifelse(!is.na(postweight12m), postweight12m, postweight6m),
    postsbpfinal = ifelse(!is.na(postsbp12m), postsbp12m, postsbp6m),
    dka_within_1y = ifelse(!is.na(postdrug_first_dka) & as.numeric(difftime(postdrug_first_dka, dstartdate, units = "days")) <= 365, 1, 0),
    hypoglycaemia_within_1y = ifelse(!is.na(postdrug_first_hypoglycaemia) & as.numeric(difftime(postdrug_first_hypoglycaemia, dstartdate, units = "days")) <= 365, 1, 0)
  ) %>%
  select(pated, preweight, postweightfinal, presbp, postsbpfinal, stopdrug_3m_3mFU, dka_within_1y, hypoglycaemia_within_1y)

analysis_semaglutide_secondary <- analysis_semaglutide_edited %>%
  mutate(
    semaglutide_route = ifelse(
      str_detect(tolower(drug_substance), "oral semaglutide"),
      "Oral Semaglutide",
      "S.c. Semaglutide"
    ),
    semaglutide_route = factor(semaglutide_route, levels = c("S.c. Semaglutide", "Oral Semaglutide"))
  ) %>%
  left_join(analysis_outcomes_only, by = "pated") %>%
  mutate(patid = sub("\\..*$", "", pated)) %>%
  filter(!(patid == "6678375721618" & drug_substance == "Low-dose semaglutide" & prealt == 16)) %>%
  select(-patid) %>%
  mutate(
    weight_response = (postweightfinal - preweight) / preweight * 100,
    sbp_response = postsbpfinal - presbp,
    hba1c_response = posthba1cfinal - prehba1c,
    missing_weight_response = as.numeric(is.na(weight_response)),
    missing_sbp_response = as.numeric(is.na(sbp_response)),
    missing_hba1c_response = as.numeric(is.na(hba1c_response)),
    missing_preweight = as.numeric(is.na(preweight)),
    missing_postweight = as.numeric(is.na(postweightfinal)),
    missing_presbp = as.numeric(is.na(presbp)),
    missing_postsbp = as.numeric(is.na(postsbpfinal)),
    missing_discontinuation = as.numeric(is.na(stopdrug_3m_3mFU)),
    missing_prehba1c = as.numeric(is.na(prehba1c)),
    missing_posthba1c = as.numeric(is.na(posthba1cfinal))
  )


secondary_vars_semaglutide <- c(
  "prehba1c", "missing_prehba1c", "posthba1cfinal", "missing_posthba1c", "hba1c_response", "missing_hba1c_response",
  "preweight", "missing_preweight", "postweightfinal", "missing_postweight", "weight_response", "missing_weight_response",
  "presbp", "missing_presbp", "postsbpfinal", "missing_postsbp", "sbp_response", "missing_sbp_response",
  "stopdrug_3m_3mFU", "missing_discontinuation",
  "dka_within_1y", "hypoglycaemia_within_1y"
)

secondary_table_semaglutide <- CreateTableOne(
  vars = secondary_vars_semaglutide,
  strata = "semaglutide_route",
  data = analysis_semaglutide_secondary,
  factorVars = c(
    "missing_prehba1c", "missing_posthba1c", "missing_hba1c_response", "missing_preweight", "missing_postweight", "missing_weight_response", "missing_presbp", "missing_postsbp", "missing_sbp_response",
    "stopdrug_3m_3mFU", "missing_discontinuation", "dka_within_1y", "hypoglycaemia_within_1y"
  ),
  includeNA = TRUE,
  test = FALSE
)

secondary_table_semaglutide_df <- print(
  secondary_table_semaglutide,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Add overall column manually
secondary_table_semaglutide_overall <- CreateTableOne(
  vars = secondary_vars_semaglutide,
  data = analysis_semaglutide_secondary,
  factorVars = c(
    "missing_prehba1c", "missing_posthba1c", "missing_hba1c_response", "missing_preweight", "missing_postweight", "missing_weight_response", "missing_presbp", "missing_postsbp", "missing_sbp_response",
    "stopdrug_3m_3mFU", "missing_discontinuation", "dka_within_1y", "hypoglycaemia_within_1y"
  ),
  includeNA = TRUE,
  test = FALSE
)

secondary_table_semaglutide_overall_df <- print(
  secondary_table_semaglutide_overall,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Combine tables
secondary_table_semaglutide_combined <- cbind(secondary_table_semaglutide_df, Overall = secondary_table_semaglutide_overall_df)

write.csv(secondary_table_semaglutide_combined, "Outputs/05.semaglutide_secondary_outcomes.csv", row.names = TRUE)



# Secondary outcomes by BMI category (pre-imputation BMI) #########################################

semaglutide_bmi_categories <- analysis_semaglutide_edited %>%
  select(pated, prebmi) %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30 ~ "BMI: <30 kg/m^2",
      prebmi < 35 ~ "BMI: 30-<35 kg/m^2",
      prebmi < 40 ~ "BMI: 35-<40 kg/m^2",
      TRUE ~ "BMI: >=40 kg/m^2"
    ),
    bmi_category = factor(
      bmi_category,
      levels = c("BMI: <30 kg/m^2", "BMI: 30-<35 kg/m^2", "BMI: 35-<40 kg/m^2", "BMI: >=40 kg/m^2", "Missing")
    )
  )

analysis_semaglutide_secondary_bmi <- analysis_semaglutide_secondary %>%
  left_join(semaglutide_bmi_categories, by = "pated")

# S.c. Semaglutide by BMI
secondary_table_sc_bmi <- CreateTableOne(
  vars = secondary_vars_semaglutide,
  strata = "bmi_category",
  data = analysis_semaglutide_secondary_bmi %>% filter(semaglutide_route == "S.c. Semaglutide"),
  factorVars = c(
    "missing_prehba1c", "missing_posthba1c", "missing_hba1c_response", "missing_preweight", "missing_postweight", "missing_weight_response", "missing_presbp", "missing_postsbp", "missing_sbp_response",
    "stopdrug_3m_3mFU", "missing_discontinuation", "dka_within_1y", "hypoglycaemia_within_1y"
  ),
  includeNA = TRUE,
  test = FALSE
)

secondary_table_sc_bmi_df <- print(
  secondary_table_sc_bmi,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# S.c. Semaglutide overall (all BMI categories)
secondary_table_sc_overall <- CreateTableOne(
  vars = secondary_vars_semaglutide,
  data = analysis_semaglutide_secondary_bmi %>% filter(semaglutide_route == "S.c. Semaglutide"),
  factorVars = c(
    "missing_prehba1c", "missing_posthba1c", "missing_hba1c_response", "missing_preweight", "missing_postweight", "missing_weight_response", "missing_presbp", "missing_postsbp", "missing_sbp_response",
    "stopdrug_3m_3mFU", "missing_discontinuation", "dka_within_1y", "hypoglycaemia_within_1y"
  ),
  includeNA = TRUE,
  test = FALSE
)

secondary_table_sc_overall_df <- print(
  secondary_table_sc_overall,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Combine S.c. Semaglutide table with overall
secondary_table_sc_combined <- cbind(secondary_table_sc_bmi_df, Overall = secondary_table_sc_overall_df)

write.csv(secondary_table_sc_combined, "Outputs/05.sc_semaglutide_secondary_outcomes_by_bmi.csv", row.names = TRUE)

# Oral Semaglutide by BMI
secondary_table_oral_bmi <- CreateTableOne(
  vars = secondary_vars_semaglutide,
  strata = "bmi_category",
  data = analysis_semaglutide_secondary_bmi %>% filter(semaglutide_route == "Oral Semaglutide"),
  factorVars = c(
    "missing_prehba1c", "missing_posthba1c", "missing_hba1c_response", "missing_preweight", "missing_postweight", "missing_weight_response", "missing_presbp", "missing_postsbp", "missing_sbp_response",
    "stopdrug_3m_3mFU", "missing_discontinuation", "dka_within_1y", "hypoglycaemia_within_1y"
  ),
  includeNA = TRUE,
  test = FALSE
)

secondary_table_oral_bmi_df <- print(
  secondary_table_oral_bmi,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Oral Semaglutide overall (all BMI categories)
secondary_table_oral_overall <- CreateTableOne(
  vars = secondary_vars_semaglutide,
  data = analysis_semaglutide_secondary_bmi %>% filter(semaglutide_route == "Oral Semaglutide"),
  factorVars = c(
    "missing_prehba1c", "missing_posthba1c", "missing_hba1c_response", "missing_preweight", "missing_postweight", "missing_weight_response", "missing_presbp", "missing_postsbp", "missing_sbp_response",
    "stopdrug_3m_3mFU", "missing_discontinuation", "dka_within_1y", "hypoglycaemia_within_1y"
  ),
  includeNA = TRUE,
  test = FALSE
)

secondary_table_oral_overall_df <- print(
  secondary_table_oral_overall,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Combine Oral Semaglutide table with overall
secondary_table_oral_combined <- cbind(secondary_table_oral_bmi_df, Overall = secondary_table_oral_overall_df)

write.csv(secondary_table_oral_combined, "Outputs/05.oral_semaglutide_secondary_outcomes_by_bmi.csv", row.names = TRUE)
