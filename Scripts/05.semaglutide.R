# ============================================================================
# 05. Semaglutide sub-analysis
#
# Semaglutide was not part of the original five-drug model, so it is analysed
# separately here: subcutaneous vs oral semaglutide (with older GLP-1RAs for
# context).
#
# Requires: fivedrugmodel_5knot_share_20230823.Rdata (pre-fitted model)
#
# Overall flow:
#   1. Load the main and semaglutide cohorts and combine them for the
#      missing-data imputation.
#   2. Restrict to subcutaneous and oral semaglutide initiations.
#   3. Build a baseline characteristics table by semaglutide type.
#   4. Compare semaglutide type (vs each other and vs older GLP-1RA) on
#      baseline-adjusted HbA1c response, then estimate the secondary outcomes
#      (target HbA1c, weight, SBP, discontinuation, DKA).
#   5. Plot the secondary outcomes.
#
# Produces:
#   - Baseline characteristics by semaglutide type
#   - HbA1c response comparison (subcutaneous vs oral vs older GLP-1RA)
#   - Table and figure of secondary outcomes by semaglutide type
# ============================================================================

# load libraries
library(tidyverse)
library(aurum)
library(rms)
library(mice)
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
cat("Initiations in main cohort:", nrow(analysis_female45y_raw), "
")
cat("Women in main cohort:", length(unique(analysis_female45y_raw$patid)), "
")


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
    posthba1c12m, posthba1c12mdate, posthba1c6m, posthba1c6mdate,
    postweight12m, postweight6m, preweight,
    presbp, postsbp12m, postsbp6m,
    stopdrug_3m_3mFU, postdrug_first_dka, postdrug_first_hypoglycaemia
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
cat("Initiations in semaglutide cohort:", nrow(analysis_female45y_semaglutide_raw), "
")
cat("Women in semaglutide cohort:", length(unique(analysis_female45y_semaglutide_raw$patid)), "
")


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


analysis_additional_outcomes <- analysis_female45y_semaglutide_raw %>%
  mutate(
    pated = paste(patid, dstartdate, drug_class, sep = "."),
    postweightfinal = ifelse(!is.na(postweight12m), postweight12m, postweight6m),
    postsbpfinal = ifelse(!is.na(postsbp12m), postsbp12m, postsbp6m),
    dka_within_1y = ifelse(!is.na(postdrug_first_dka) & as.numeric(difftime(postdrug_first_dka, dstartdate, units = "days")) <= 365, 1, 0),
    hypoglycaemia_within_1y = ifelse(!is.na(postdrug_first_hypoglycaemia) & as.numeric(difftime(postdrug_first_hypoglycaemia, dstartdate, units = "days")) <= 365, 1, 0)
  ) %>%
  select(pated, drug_substance, preweight, postweightfinal, presbp, postsbpfinal, stopdrug_3m_3mFU, dka_within_1y, hypoglycaemia_within_1y)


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

# Perform multiple imputation (m=20 imputed datasets)
mice_m_combined = 20; mice_maxit_combined = 20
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
  filter(patid != "6678375721618") %>% # remove this woman
  select(-patid)

cat("Semaglutide initiations removed with the woman excluded above:",
    sum(analysis_combined_imputed$drug_substance %in% c("Oral semaglutide", "Low-dose semaglutide")) - nrow(analysis_semaglutide_imputed), "
")
cat("Semaglutide initiations sharing patient and drug substance with another initiation:",
    sum(duplicated(analysis_semaglutide_edited %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid, drug_substance)) |
        duplicated(analysis_semaglutide_edited %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid, drug_substance), fromLast = TRUE)), "
")


# Table of characteristics for semaglutide type #########################################

analysis_semaglutide_characteristics <- analysis_semaglutide_edited %>%
  mutate(patid = sub("\\..*$", "", pated)) %>%
  filter(patid != "6678375721618") %>% # remove this woman
  select(-patid) %>%
  mutate(
    semaglutide_type = ifelse(str_detect(tolower(drug_substance), "oral semaglutide"), "Oral Semaglutide", "S.c. Semaglutide"),
    semaglutide_type = factor(semaglutide_type, levels = c("S.c. Semaglutide", "Oral Semaglutide")),
    
    observed_response = posthba1cfinal - prehba1c,
    prehba1c_pct = (prehba1c / 10.929) + 2.15,
    posthba1cfinal_pct = (posthba1cfinal / 10.929) + 2.15,
    observed_response_pct = observed_response / 10.929,

    # Missing indicators (same structure as drugclass table)
    missing_agetx = as.numeric(is.na(agetx)),
    missing_t2dmduration = as.numeric(is.na(t2dmduration)),
    missing_prehba1c = as.numeric(is.na(prehba1c)),
    missing_prebmi = as.numeric(is.na(prebmi)),
    missing_preegfr = as.numeric(is.na(preegfr)),
    missing_pretotalcholesterol = as.numeric(is.na(pretotalcholesterol)),
    missing_prehdl = as.numeric(is.na(prehdl)),
    missing_prealt = as.numeric(is.na(prealt)),
    missing_posthba1cfinal = as.numeric(is.na(posthba1cfinal))

  )

## Clinical variables for characteristics table
clinical_vars_semaglutide <- c(
  "agetx", "missing_agetx",
  "t2dmduration", "missing_t2dmduration",
  "ethnicity", "imd5", "smoke",
  "drugline", "ncurrtx",

  "prebmi", "missing_prebmi",

  "prehba1c", "prehba1c_pct", "missing_prehba1c",

  "preegfr", "missing_preegfr",
  "pretotalcholesterol", "missing_pretotalcholesterol",
  "prehdl", "missing_prehdl",
  "prealt", "missing_prealt",

  "posthba1cfinal", "posthba1cfinal_pct", "missing_posthba1cfinal",
  "observed_response", "observed_response_pct",
  "hba1cmonth"

)

semaglutide_type_table <- CreateTableOne(
  vars = clinical_vars_semaglutide,
  strata = "semaglutide_type",
  data = analysis_semaglutide_characteristics,
  factorVars = c(
    "ethnicity", "imd5", "smoke", "drugline", "ncurrtx",
    "missing_agetx", "missing_t2dmduration", "missing_prehba1c",
    "missing_prebmi", "missing_preegfr", "missing_pretotalcholesterol",
    "missing_prehdl", "missing_prealt", "missing_posthba1cfinal"
  ),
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
  factorVars = c(
    "ethnicity", "imd5", "smoke", "drugline", "ncurrtx",
    "missing_agetx", "missing_t2dmduration", "missing_prehba1c",
    "missing_prebmi", "missing_preegfr", "missing_pretotalcholesterol",
    "missing_prehdl", "missing_prealt", "missing_posthba1cfinal"
  ),
  includeNA = TRUE,
  test = FALSE
)

# Combine tables
semaglutide_type_table_combined <- cbind(semaglutide_type_table_df)


write.csv(semaglutide_type_table_combined, "Outputs/05.characteristics_semaglutide_by_type.csv", row.names = TRUE)

# Use the same semaglutide initiations as the model comparison below (analysis_semaglutide_imputed)
analysis_semaglutide_characteristics <- analysis_semaglutide_characteristics %>%
  filter(pated %in% analysis_semaglutide_imputed$pated)
analysis_additional_outcomes <- analysis_additional_outcomes %>%
  filter(pated %in% analysis_semaglutide_imputed$pated)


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
n_women <- function(d) length(unique(sub("\\..*$", "", d$pated)))
cat("Semaglutide initiations with outcome HbA1c:", nrow(analysis_semaglutide), "
")
cat("Semaglutide women with outcome HbA1c:", n_women(analysis_semaglutide), "
")

cat("S.c. semaglutide initiations with outcome HbA1c:", nrow(analysis_semaglutide %>% filter(drug_substance == "Low-dose semaglutide")), "
")
cat("S.c. semaglutide women with outcome HbA1c:", n_women(analysis_semaglutide %>% filter(drug_substance == "Low-dose semaglutide")), "
")

cat("Oral semaglutide initiations with outcome HbA1c:", nrow(analysis_semaglutide %>% filter(drug_substance == "Oral semaglutide")), "
")
cat("Oral semaglutide women with outcome HbA1c:", n_women(analysis_semaglutide %>% filter(drug_substance == "Oral semaglutide")), "
")

# semaglutide cohort counts (initiations and women)
sema_type <- function(d) ifelse(str_detect(tolower(d$drug_substance), "oral semaglutide"), "Oral Semaglutide", "S.c. Semaglutide")
sema_counts <- function(d, subset_name) {
  bind_rows(
    tibble(subset = subset_name, type = "All", initiations = nrow(d), women = n_women(d)),
    tibble(subset = subset_name, type = c("S.c. Semaglutide", "Oral Semaglutide")) %>%
      rowwise() %>%
      mutate(initiations = sum(sema_type(d) == type), women = n_women(d[sema_type(d) == type, ])) %>%
      ungroup()
  )
}
bind_rows(
  sema_counts(analysis_semaglutide_edited, "Semaglutide cohort"),
  sema_counts(analysis_semaglutide_imputed, "Analysed (after row filter)"),
  sema_counts(analysis_semaglutide, "With outcome HbA1c")
) %>% write.csv("Outputs/05.cohort_counts.csv", row.names = FALSE)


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
cat("Older GLP-1RA initiations with outcome HbA1c:", nrow(analysis_glp1), "
")
cat("Older GLP-1RA women with outcome HbA1c:", n_women(analysis_glp1), "
")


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
#   drug_substance       prehba1c pred_hba1c ci_lower ci_upper
#   <chr>                   <dbl>      <dbl>    <dbl>    <dbl>
# 1 Low-dose semaglutide     73.4       55.1     53.7     56.4
# 2 Oral semaglutide         73.4       64.7     62.3     67.1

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


## Model comparing all GLP-1RA (pre HbA1c adjusted)
model_glp1 <- lm(posthba1cfinal ~ drug_class_new + prehba1c, data = analysis_glp1_semaglutide)

cat("S.c. semaglutide vs other GLP-1RA (mmol/mol):
")
print(coef(model_glp1)[2]); print(confint(model_glp1)[2, ])

## Same model, Oral Semaglutide vs Other GLP-1RA (oral is already a level in model_glp1)
cat("Oral semaglutide vs other GLP-1RA (mmol/mol):
")
print(coef(model_glp1)["drug_class_newOral Semaglutide"]); print(confint(model_glp1)["drug_class_newOral Semaglutide", ])

n_glp1_model <- table(model.frame(model_glp1)$drug_class_new)
tibble(
  comparison = c("S.c. Semaglutide vs Other GLP-1RA", "Oral Semaglutide vs Other GLP-1RA"),
  estimate = coef(model_glp1)[c("drug_class_newS.c. Semaglutide", "drug_class_newOral Semaglutide")],
  ci_low = confint(model_glp1)[c("drug_class_newS.c. Semaglutide", "drug_class_newOral Semaglutide"), 1],
  ci_high = confint(model_glp1)[c("drug_class_newS.c. Semaglutide", "drug_class_newOral Semaglutide"), 2],
  n_group = as.numeric(n_glp1_model[c("S.c. Semaglutide", "Oral Semaglutide")]),
  n_reference = as.numeric(n_glp1_model["Other GLP-1RA"])
) %>% write.csv("Outputs/05.semaglutide_vs_glp1.csv", row.names = FALSE)

##################################

# Observed outcomes #########################################

## HbA1c change by drug type (linear regression adjusted by baseline)
analysis_edited_hba1c <- analysis_semaglutide_characteristics %>%
  filter(!is.na(prehba1c) & !is.na(posthba1cfinal))

lm_hba1c_change <- lm(posthba1cfinal ~ prehba1c + semaglutide_type, data = analysis_edited_hba1c)

ref_prehba1c <- mean(model.frame(lm_hba1c_change)$prehba1c, na.rm = TRUE)
prediction_grid_hba1c <- data.frame(
  prehba1c = ref_prehba1c,
  semaglutide_type = factor(c("S.c. Semaglutide", "Oral Semaglutide"), levels = c("S.c. Semaglutide", "Oral Semaglutide"))
)

hba1c_change_pred <- predict(lm_hba1c_change, newdata = prediction_grid_hba1c, interval = "confidence")

hba1c_change_results <- prediction_grid_hba1c %>%
  mutate(
    response = hba1c_change_pred[, "fit"] - ref_prehba1c,
    ci_low = hba1c_change_pred[, "lwr"] - ref_prehba1c,
    ci_high = hba1c_change_pred[, "upr"] - ref_prehba1c
  ) %>%
  select(semaglutide_type, response, ci_low, ci_high)


hba1c_change_percent_results <- hba1c_change_results %>%
  mutate(
    response = response / 10.929,
    ci_low   = ci_low / 10.929,
    ci_high  = ci_high / 10.929
  ) %>%
  select(semaglutide_type, response, ci_low, ci_high)



## Target HbA1c < 7% by drug type (logistic regression adjusted by baseline)
analysis_edited_target <- analysis_semaglutide_characteristics %>%
  filter(!is.na(prehba1c) & !is.na(posthba1cfinal)) %>%
  mutate(target_hba1c = ifelse(posthba1cfinal < 53, 1, 0))

glm_target_hba1c <- glm(target_hba1c ~ prehba1c + semaglutide_type, data = analysis_edited_target, family = binomial)

ref_prehba1c_target <- mean(model.frame(glm_target_hba1c)$prehba1c, na.rm = TRUE)
prediction_grid_target <- data.frame(
  prehba1c = ref_prehba1c_target,
  semaglutide_type = factor(c("S.c. Semaglutide", "Oral Semaglutide"), levels = c("S.c. Semaglutide", "Oral Semaglutide"))
)

target_hba1c_pred <- predict(glm_target_hba1c, newdata = prediction_grid_target, type = "link", se.fit = TRUE)

target_hba1c_results <- prediction_grid_target %>%
  mutate(
    response = plogis(target_hba1c_pred$fit),
    ci_low = plogis(target_hba1c_pred$fit - 1.96 * target_hba1c_pred$se.fit),
    ci_high = plogis(target_hba1c_pred$fit + 1.96 * target_hba1c_pred$se.fit)
  ) %>%
  select(semaglutide_type, response, ci_low, ci_high)




## Weight change by drug class (lm model adjusted by baseline)
analysis_edited_weight <- analysis_additional_outcomes %>%
  select(-drug_substance) %>%
  left_join(analysis_semaglutide_characteristics, by = "pated") %>%
  filter(!is.na(preweight) & !is.na(postweightfinal))

lm_weight_change <- lm(postweightfinal ~ preweight + semaglutide_type, data = analysis_edited_weight)

ref_preweight <- mean(model.frame(lm_weight_change)$preweight, na.rm = TRUE)
prediction_grid_weight <- data.frame(
  preweight = ref_preweight,
  semaglutide_type = factor(c("S.c. Semaglutide", "Oral Semaglutide"), levels = c("S.c. Semaglutide", "Oral Semaglutide"))
)

weight_change_pred <- predict(lm_weight_change, newdata = prediction_grid_weight, interval = "confidence")

weight_change_results <- prediction_grid_weight %>%
  mutate(
    response = weight_change_pred[, "fit"] - ref_preweight,
    ci_low = weight_change_pred[, "lwr"] - ref_preweight,
    ci_high = weight_change_pred[, "upr"] - ref_preweight
  ) %>%
  select(semaglutide_type, response, ci_low, ci_high)


## SBP change by drug class (lm model adjusted by baseline)
analysis_edited_sbp <- analysis_additional_outcomes %>%
  select(-drug_substance) %>%
  left_join(analysis_semaglutide_characteristics, by = "pated") %>%
  filter(!is.na(presbp) & !is.na(postsbpfinal))

lm_sbp_change <- lm(postsbpfinal ~ presbp + semaglutide_type, data = analysis_edited_sbp)

ref_presbp <- mean(model.frame(lm_sbp_change)$presbp, na.rm = TRUE)
prediction_grid_sbp <- data.frame(
  presbp = ref_presbp,
  semaglutide_type = factor(c("S.c. Semaglutide", "Oral Semaglutide"), levels = c("S.c. Semaglutide", "Oral Semaglutide"))
)

sbp_change_pred <- predict(lm_sbp_change, newdata = prediction_grid_sbp, interval = "confidence")

sbp_change_results <- prediction_grid_sbp %>%
  mutate(
    response = sbp_change_pred[, "fit"] - ref_presbp,
    ci_low = sbp_change_pred[, "lwr"] - ref_presbp,
    ci_high = sbp_change_pred[, "upr"] - ref_presbp
  ) %>%
  select(semaglutide_type, response, ci_low, ci_high)


## Discontinuation by drug class (logistic regression unadjusted)
analysis_edited_discontinuation <- analysis_additional_outcomes %>%
  mutate(
    semaglutide_type = ifelse(str_detect(tolower(drug_substance), "oral semaglutide"), "Oral Semaglutide", "S.c. Semaglutide"),
    semaglutide_type = factor(semaglutide_type, levels = c("S.c. Semaglutide", "Oral Semaglutide"))
  ) %>%
  filter(!is.na(stopdrug_3m_3mFU))

discontinuation_results <- analysis_edited_discontinuation %>%
  group_by(semaglutide_type) %>%
  summarise(
    n = n(),
    events = sum(stopdrug_3m_3mFU, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    response = events / n,
    ci_low = binom.test(events, n)$conf.int[1],
    ci_high = binom.test(events, n)$conf.int[2]
  ) %>%
  ungroup() %>%
  select(semaglutide_type, response, ci_low, ci_high)


## DKA by drug class (logistic regression unadjusted)
analysis_edited_dka <- analysis_additional_outcomes %>%
  mutate(
    semaglutide_type = ifelse(str_detect(tolower(drug_substance), "oral semaglutide"), "Oral Semaglutide", "S.c. Semaglutide"),
    semaglutide_type = factor(semaglutide_type, levels = c("S.c. Semaglutide", "Oral Semaglutide"))
  ) %>%
  filter(!is.na(dka_within_1y))

dka_results <- analysis_edited_dka %>%
  group_by(semaglutide_type) %>%
  summarise(
    n = n(),
    events = sum(dka_within_1y, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    response = events / n,
    ci_low = binom.test(events, n)$conf.int[1],
    ci_high = binom.test(events, n)$conf.int[2]
  ) %>%
  ungroup() %>%
  select(semaglutide_type, response, ci_low, ci_high)


## Table of values

### Per-outcome N by drug class (matching rows used in each analysis)
n_hba1c <- model.frame(lm_hba1c_change) %>%
  count(semaglutide_type, name = "n") %>%
  mutate(events = NA_real_)

n_hba1c_percent <- n_hba1c

n_target_hba1c <- analysis_edited_target %>%
  group_by(semaglutide_type) %>%
  summarise(
    n = n(),
    events = sum(target_hba1c, na.rm = TRUE),
    .groups = "drop"
  )

n_weight <- model.frame(lm_weight_change) %>%
  count(semaglutide_type, name = "n") %>%
  mutate(events = NA_real_)

n_sbp <- model.frame(lm_sbp_change) %>%
  count(semaglutide_type, name = "n") %>%
  mutate(events = NA_real_)

n_discontinuation <- analysis_edited_discontinuation %>%
  group_by(semaglutide_type) %>%
  summarise(
    n = n(),
    events = sum(stopdrug_3m_3mFU, na.rm = TRUE),
    .groups = "drop"
  )

n_dka <- analysis_edited_dka %>%
  group_by(semaglutide_type) %>%
  summarise(
    n = n(),
    events = sum(dka_within_1y, na.rm = TRUE),
    .groups = "drop"
  )


build_outcome_section <- function(outcome_name, results_df, n_df) {
  results_df %>%
    left_join(n_df, by = "semaglutide_type") %>%
    mutate(
      event_n = events,
      mean_value = response
    ) %>%
    select(semaglutide_type, n, event_n, mean_value, ci_low, ci_high) %>%

    pivot_longer(
      cols = c(n, event_n, mean_value, ci_low, ci_high),
      names_to = "statistic",
      values_to = "value"
    ) %>%
    group_by(statistic) %>%
    filter(!(statistic == "event_n" & all(is.na(value)))) %>%
    ungroup() %>%
    mutate(
      statistic = factor(statistic, levels = c("n", "event_n", "mean_value", "ci_low", "ci_high"),
                         labels = c("N", "Events", "Mean", "CI low", "CI high")),
      outcome = outcome_name
    ) %>%
    select(outcome, statistic, semaglutide_type, value) %>%
    pivot_wider(names_from = semaglutide_type, values_from = value)
}

outcomes_table <- bind_rows(
  build_outcome_section("HbA1c change", hba1c_change_results, n_hba1c),
  build_outcome_section("HbA1c change (%)", hba1c_change_percent_results, n_hba1c_percent),
  build_outcome_section("Target HbA1c <53 mmol/mol", target_hba1c_results, n_target_hba1c),
  build_outcome_section("Weight change", weight_change_results, n_weight),
  build_outcome_section("SBP change", sbp_change_results, n_sbp),
  build_outcome_section("Discontinuation", discontinuation_results, n_discontinuation),
  build_outcome_section("DKA", dka_results, n_dka)
)

### Save table
write.csv(outcomes_table, "Outputs/05.outcomes_by_semaglutide_type.csv", row.names = FALSE)


## Plot of outcomes by semaglutide type

semaglutide_order <- c("S.c. Semaglutide", "Oral Semaglutide")

semaglutide_colours <- c(
  "S.c. Semaglutide" = "#66C2A5",
  "Oral Semaglutide" = "#FC8D62"
)

# Render axis labels with "HbA1c" shown as HbA with a subscript "1c"
make_axis_label <- function(text) {
  if (grepl("HbA1c", text, fixed = TRUE)) {
    before <- sub("HbA1c.*", "", text)
    after <- sub(".*HbA1c", "", text)
    bquote(.(before) * "HbA"["1c"] * .(after))
  } else {
    text
  }
}

plot_outcome <- function(df, title, y_label, as_percent = FALSE, fixed_percent_range = FALSE, sec_percent = FALSE) {
  plot_df <- df %>%
    mutate(
      semaglutide_type = factor(semaglutide_type, levels = semaglutide_order),
      response_plot = if (as_percent) response * 100 else response,
      ci_low_plot = if (as_percent) ci_low * 100 else ci_low,
      ci_high_plot = if (as_percent) ci_high * 100 else ci_high
    )

  y_axis_label <- make_axis_label(paste0(title, " (", y_label, ")"))

  y_scale <- if (fixed_percent_range) {
    scale_y_continuous(limits = c(0, 100))
  } else if (sec_percent) {
    # add a second axis in % alongside the mmol/mol axis (change: mmol/mol / 10.929)
    scale_y_continuous(
      sec.axis = sec_axis(~ . / 10.929, name = make_axis_label("HbA1c response (%)"))
    )
  } else {
    NULL
  }

  ggplot(plot_df, aes(x = semaglutide_type, y = response_plot, fill = semaglutide_type)) +
    geom_col(width = 0.7, color = "black", size = 0.1) +
    geom_errorbar(aes(ymin = ci_low_plot, ymax = ci_high_plot), width = 0.3, linewidth = 0.7) +
    scale_fill_manual(values = semaglutide_colours, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    y_scale +
    labs(
      x = NULL,
      y = y_axis_label
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none",
      legend.title = element_blank()
    )
}

plot_hba1c <- plot_outcome(
  hba1c_change_results,
  title = "HbA1c response",
  y_label = "mmol/mol",
  sec_percent = TRUE
)

plot_target <- plot_outcome(
  target_hba1c_results,
  title = "Target HbA1c <53 mmol/mol",
  y_label = "%",
  as_percent = TRUE,
  fixed_percent_range = TRUE
)

plot_weight <- plot_outcome(
  weight_change_results,
  title = "Weight response",
  y_label = "kg"
)

plot_sbp <- plot_outcome(
  sbp_change_results,
  title = "Systolic blood pressure response",
  y_label = "mmHg"
)

plot_discontinuation <- plot_outcome(
  discontinuation_results,
  title = "Discontinuation within 3 months",
  y_label = "%",
  as_percent = TRUE,
  fixed_percent_range = TRUE
)

plot_dka <- plot_outcome(
  dka_results %>%
    mutate(
        ci_low = ifelse (response == 0, 0, ci_low),
        ci_high = ifelse (response == 0, 0, ci_high)
    ),
  title = "DKA within 1 year",
  y_label = "%",
  as_percent = TRUE,
  fixed_percent_range = TRUE
)

combined_outcomes_plot <- (
  plot_hba1c + plot_target
) / (
  plot_weight + plot_sbp
) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "none",
    # nudge tags left, away from the axis titles (decrease x to move further left)
    plot.tag = element_text(size = 20, face = "bold", hjust = 0, vjust = 1),
    plot.tag.position = c(-0.10, 1.05)
  )

ggsave(
  paste0(output_path, "/05.semaglutide_secondary_outcomes.pdf"),
  combined_outcomes_plot &
    theme(
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 11),
      panel.spacing = unit(1, "lines"),
      plot.margin = margin(16.5, 16.5, 16.5, 16.5, unit = "pt")
    ),
  width = 8,
  height = 8
)


ggsave(
  paste0(output_path, "/05.sfigure_7.pdf"),
  combined_outcomes_plot &
    theme(
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 11),
      panel.spacing = unit(1, "lines"),
      plot.margin = margin(16.5, 16.5, 16.5, 16.5, unit = "pt")
    ),
  width = 8,
  height = 8
)






