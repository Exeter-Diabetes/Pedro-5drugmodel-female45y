
# Initial set-up ###########################################

# load libraries
library(tidyverse)
library(aurum)
library(rms)
# remotes::install_github("PM-Cardoso/cateval")
library(cateval)
library(viridis)
library(patchwork)
library(tableone)


# set up aurum
cprd = CPRDData$new(cprdEnv = "diabetes-jun2024", cprdConf = "~/.aurum.yaml")
analysis = cprd$analysis("pedro_mm")

## functions ----
is.integer64 <- function(x){
  class(x)=="integer64"
}


source("Closedtest_functions/closedtest_continuous_function.R")
source("Scripts/02.impute_missingness.R")
source("Scripts/03.model_predictions.R")


# load model
load("fivedrugmodel_5knot_share_20230823.Rdata")


# set up dataset
analysis_female45y_raw <- analysis_female45y_raw %>%
  analysis$cached("analysis_female45y") %>%
  # select variables needed (to shorten the load time)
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
  )
  )) %>%
  as.data.frame() %>%
  # filter(INS != 1) %>%
  filter(sex == "Female") %>%
  # filter(agetx <= 45) %>%
  filter(!(drug_substance %in% c("Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear")))


analysis <- analysis_edited

# Missing data imputation ######################################

### By mice
analysis_mice_imputation <- imputation_methods(data = analysis,
                                                         method = "mice", 
                                                         mice.m = 5, 
                                                         mice.maxit = 2,
                                                         mice.ignore.vars = c("pated", "drug_substance", "drugclass", "hba1cmonth", "posthba1cfinal"))




# Predictions from datasets #########################################

### Imputation by mice
analysis_prediction_mice <- predict_5drugmodel(analysis_mice_imputation,
                                                         model = m1.5.final,
                                                         drug_var = "drugclass",
                                                         drugs = c("DPP4", "GLP1", "SGLT2", "SU", "TZD"))


### merge impute columns into main dataset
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

analysis_female45y_ins <- analysis %>%
  filter(agetx <= 45)

# Table of characteristics ----

table_dataset <- analysis_edited %>%
  filter(agetx <= 45) %>%
  filter(INS != 1) %>%
  rbind(
    analysis_edited %>%
      filter(agetx <= 45) %>%
      filter(INS != 1) %>%
      mutate(drugclass = "Overall")
  ) %>%
  separate(
    col = pated,
    into = c("patid", "dstartdate", "drugclass1"),
    sep = "\\.",      # split at periods
    extra = "merge",  # in case there are more than 3 parts, merge the rest into last column
    remove = TRUE
  ) %>%
  mutate(
    yrdrugstart = as.numeric(format(as.Date(dstartdate), "%Y")),
    resphba1c = posthba1cfinal - prehba1c
  ) %>%
  select(all_of(c(
    "drugclass", "agetx", "t2dmduration", "ethnicity", "imd5", "smoke", "prehba1c",
    "drugline", "ncurrtx", "prebmi",
    "preegfr", "pretotalcholesterol", "prehdl", "prealt", "yrdrugstart",
    "hba1cmonth", "posthba1cfinal", "resphba1c"
  ))) %>%
  rename(
    `Drug Taken` = drugclass,
    `Age, years` = agetx,
    `Duration of diabetes, years` = t2dmduration,
    `Ethnicity` = ethnicity,
    `Index of multiple deprivation quintile` = imd5,
    `Smoking status` = smoke,
    `HbA1c (mmol/mol)` = prehba1c,
    `Number of previous antihyperglycaemic drug classes` = drugline,
    `Number of current antihyperglycaemic drug classes including the index drug initiation` = ncurrtx,
    `Time of HbA1c outcome measure since drug initiation (months)` = hba1cmonth,
    `HbA1c outcome (mmol/mol)` = posthba1cfinal,
    `BMI (kg/m2)` = prebmi,
    `eGFR (mL/min/1.73m2)` = preegfr,
    `Total cholesterol (mmol/L)` = pretotalcholesterol,
    `HDL cholesterol (mmol/L)` = prehdl,
    `Alanine aminotransferase (IU/L)` = prealt,
    `Year of drug start` = yrdrugstart,
    `Response HbA1c (mmol/mol)` = resphba1c
  ) %>%
  mutate(
    `Drug Taken` = factor(`Drug Taken`, levels = c("Overall", "SGLT2", "GLP1", "DPP4", "SU", "TZD"), labels = c("Overall", "SGLT2i", "GLP-1RA", "DPP4i", "SU", "TZD")),
    "BMI missing" = is.na(`BMI (kg/m2)`),
    "eGFR missing" = is.na(`eGFR (mL/min/1.73m2)`),
    "Total cholesterol missing" = is.na(`Total cholesterol (mmol/L)`),
    "HDL missing" = is.na(`HDL cholesterol (mmol/L)`),
    "Alanine aminotransferase missing" = is.na(`Alanine aminotransferase (IU/L)`)
  )

# Specify variables you want to summarize
# All variables to summarize
vars <- c(
  "Age, years",
  "Duration of diabetes, years",
  "Ethnicity",
  "Index of multiple deprivation quintile",
  "Smoking status",
  "BMI (kg/m2)",
  "BMI missing",
  "HbA1c (mmol/mol)",
  "eGFR (mL/min/1.73m2)",
  "eGFR missing",
  "Total cholesterol (mmol/L)",
  "Total cholesterol missing",
  "HDL cholesterol (mmol/L)",
  "HDL missing",
  "Alanine aminotransferase (IU/L)",
  "Alanine aminotransferase missing",
  "Number of previous antihyperglycaemic drug classes",
  "Number of current antihyperglycaemic drug classes including the index drug initiation",
  "Year of drug start",
  "Time of HbA1c outcome measure since drug initiation (months)",
  "HbA1c outcome (mmol/mol)",
  "Response HbA1c (mmol/mol)"
)

# Categorical variables
catVars <- c(
  "Drug Taken",
  "Ethnicity",
  "Index of multiple deprivation quintile",
  "Smoking status",
  "Number of previous antihyperglycaemic drug classes",
  "Number of current antihyperglycaemic drug classes including the index drug initiation",
  "BMI missing",
  "eGFR missing",
  "Total cholesterol missing",
  "HDL missing",
  "Alanine aminotransferase missing"
)


# Create the Table 1 overall and by drugclass
table1 <- CreateTableOne(
  vars = vars,
  strata = "Drug Taken",
  data = table_dataset,
  factorVars = catVars,
  includeNA = TRUE,
  test = FALSE
)

# Convert TableOne for exporting
table1_df <- print(
  table1,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE,
  includeOverall = TRUE
)

# Create table csv
write.csv(table1_df, "Outputs/characteristics_females45y.csv")



# Calibration of predicted response
closed_loop_outcome <- closedtest_continuous_function(
  cohort = "Injectable semaglutide cohort",
  dataset = analysis_female45y,
  original_model = m1.5.final,
  outcome_name = "posthba1cfinal",
  p_value = 0.05
)
## Intercept solely adjustment: -0.09 (-0.33, 0.14)


# Find optimal drug ----

rank1_optimal <- analysis_female45y %>%
  cateval::get_best_drugs(
    rank = 1,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("rank1"))

tolerance3_optimal <- analysis_female45y %>%
  cateval::get_best_drugs(
    tolerance = 3,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("within"))




# Overall calibration #########################################

## Rank 1 ----

overall_benefit_calibration_rank1_summary <- cateval::compute_overall_benefit_performance(
  data = analysis_female45y %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

overall_benefit_calibration_rank1 <- cateval::compute_overall_benefit(
  data = analysis_female45y %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  cal_groups = 10,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)


## Tolerance 3 mmol/mol ----


overall_benefit_calibration_tolerance_summary <- cateval::compute_overall_benefit_performance(
  data = analysis_female45y %>% mutate(hba1c_group = ntile(prehba1c, 10)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  conc_tolerance = 3,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

overall_benefit_calibration_tolerance3 <- cateval::compute_overall_benefit(
  data = analysis_female45y %>% mutate(hba1c_group = ntile(prehba1c, 10)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  conc_tolerance = 3,
  cal_groups = 10,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)




# Unified validation ########################################

unified_analysis_adj <- cateval::unified_validation(
  data = analysis_female45y, 
  drug_var = "drugclass",
  drugs = c("SGLT2", "GLP1", "TZD", "SU", "DPP4"),
  prediction_vars = paste0("pred.", c("SGLT2", "GLP1", "TZD", "SU", "DPP4")),
  outcome_var = "posthba1cfinal",
  cal_groups = c(3, 5, 10),
  adjustment_var = c("t2dmduration", "prebmi", "prehba1c", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline")
)


# Plots ----


### Tolerance 3 optimal therapies ----
groups <- list(
  "1-drug combination" = 1,
  "2-drug combinations" = 2,
  "3-drug combinations" = 3,
  "4/5-drug combinations" = 4:5
)
drug_names <- c(
  "SGLT2" = "SGLT2i",
  "GLP1"= "GLP-1RA",
  "SU" = "SU",
  "DPP4" = "DPP4i",
  "TZD" = "TZD",
  "Inje" = "Injectable Semaglutide"
)

plot_tol3_optimal <- tolerance3_optimal %>%
  select(pred.within_3_of_best_drug_name) %>%
  mutate(
    pred.within_3_of_best_drug_name = str_replace_all(pred.within_3_of_best_drug_name, drug_names)
  ) %>%
  unlist() %>%
  cateval::optimal_drug_comparison_plot(groups = groups)

pdf("Outputs/04.drug_combinations.pdf", width = 14, height = 6)
plot_tol3_optimal &
  theme(
    plot.title = element_text(size = 18),
    plot.subtitle = element_text(size = 14),
    axis.text.x = element_text(size = 10)
  )
dev.off()


### Rank 1 optimal therapy ----

# colours for drugs
drug_colours_viridis <- viridis::viridis(5)
drug_colours_viridis <- c(drug_colours_viridis, "grey")
names(drug_colours_viridis) <- c("DPP4", "GLP1", "SGLT2", "SU", "TZD", "Inje")

drug_colours_github <- c(
  "SGLT2" = "#E69F00",
  "GLP1"= "#56B4E9",
  "SU" = "#CC79A7",
  "DPP4" = "#0072B2",
  "TZD" = "#D55E00",
  "Inje" = "grey"
)

plot_best_drug_github <- patchwork::wrap_plots(
  
  # A: standard
  rank1_optimal %>%
    count(pred.rank1_drug_name) %>%
    mutate(
      pred.rank1_drug_name = factor(pred.rank1_drug_name, levels = c("DPP4", "GLP1", "SGLT2", "SU", "TZD", "Inje"))
    ) %>%
    mutate(
      percent = n / sum(n) * 100,
      yaxis = "Overall"
    ) %>%
    ggplot(aes(x = yaxis, y = percent, fill = pred.rank1_drug_name)) +
    geom_col(width = 0.7) +
    coord_flip() +
    scale_fill_manual(
      values = drug_colours_github, 
      labels = drug_names
    ) +
    theme_void() +
    theme(
      axis.text.y = element_text(),
      legend.title = element_blank(),
      legend.position = "top"
    ),
  
  
  ncol = 1, nrow = 1
  
) &
  theme(
    legend.position = "top"
  )




pdf("Outputs/04.optimal_therapy_rank1.pdf", width = 10, height = 3.5)
plot_best_drug_github &
  theme(
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 10)
  )
dev.off()


## Overall calibration ----

plot_calibration_rank1 <- overall_benefit_calibration_rank1 %>%
  ggplot(aes(x = mean, y = coef, ymin = coef_low, ymax = coef_high)) +
  geom_vline(aes(xintercept = 0), colour = "black", linetype = "dashed") +
  geom_hline(aes(yintercept = 0), colour = "black", linetype = "dashed") +
  geom_abline(aes(intercept = 0, slope = 1), colour = "red") +
  geom_point() +
  geom_errorbar() +
  geom_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE) +
  theme_minimal() +
  labs(x = "Predicted HbA1c benefit (mmol/mol)", y = "Observed HbA1c benefit* (mmol/mol)", title = paste0("Overall benefit (", sum(overall_benefit_calibration_rank1$n), " matched pairs)"))

plot_calibration_tol3 <- overall_benefit_calibration_tolerance3 %>%
  ggplot(aes(x = mean, y = coef, ymin = coef_low, ymax = coef_high)) +
  geom_vline(aes(xintercept = 0), colour = "black", linetype = "dashed") +
  geom_hline(aes(yintercept = 0), colour = "black", linetype = "dashed") +
  geom_abline(aes(intercept = 0, slope = 1), colour = "red") +
  geom_point() +
  geom_errorbar() +
  geom_smooth(method = "lm", formula = y ~ poly(x, 3), se = TRUE) +
  theme_minimal() +
  labs(x = "Predicted HbA1c benefit (mmol/mol)", y = "Observed HbA1c benefit* (mmol/mol)", title = paste0("Overall benefit (3 mmol/mol tolerance, ", sum(overall_benefit_calibration_tolerance3$n), " matched pairs)"))

pdf("Outputs/04.post_overall_calibration.pdf", width = 7, height = 5)
plot_calibration_rank1 +
  theme(
    axis.title = element_text(size = 17),
    axis.text = element_text(size = 15),
    plot.margin = margin(16.5, 16.5, 5.5, 5.5, unit = "pt")
  )
plot_calibration_tol3 +
  theme(
    axis.title = element_text(size = 17),
    axis.text = element_text(size = 15),
    plot.margin = margin(16.5, 16.5, 5.5, 5.5, unit = "pt")
  )
dev.off()



# Plots ############################################

drug_names <- c(
  "SGLT2" = "SGLT2i",
  "GLP1"= "GLP-1RA",
  "SU" = "SU",
  "DPP4" = "DPP4i",
  "TZD" = "TZD"
)

## Standard ----
plot_drugpairs <- unified_analysis_adj %>%
  filter(!(n_groups %in% c(5, 10) & drug1 == "GLP1" & drug2 == "DPP4")) %>%
  filter(!(n_groups %in% c(5, 10) & drug1 == "GLP1" & drug2 == "TZD")) %>%
  filter(!(n_groups %in% c(10) & drug1 == "SU" & drug2 == "DPP4")) %>%
  filter(!(n_groups %in% c(5, 10) & drug1 == "TZD" & drug2 == "DPP4")) %>%
  filter(!(n_groups %in% c(10) & drug1 == "SGLT2" & drug2 == "DPP4")) %>%
  mutate(
    drug1 = str_replace_all(drug1, drug_names),
    drug2 = str_replace_all(drug2, drug_names)
  ) %>%
  mutate(drugcombo = paste(drug1, drug2)) %>%
  group_by(drugcombo, n_groups) %>%
  mutate(min_val = min(n_drug1, n_drug2)) %>%
  ungroup(n_groups) %>%
  mutate(
    select_grouping = ifelse(min_val > 100, n_groups, NA),
    select_grouping = max(select_grouping, na.rm = TRUE),
    select_grouping = ifelse(is.infinite(abs(select_grouping)), 3, select_grouping)
  ) %>%
  ungroup() %>%
  filter(select_grouping == n_groups) %>%
  select(-c(drugcombo, min_val, select_grouping)) %>%
  mutate(title = paste(drug1, "vs", drug2)) %>%
  ggplot(aes(x = mean, y = coef, ymin = coef_low, ymax = coef_high)) +
  geom_vline(aes(xintercept = 0), colour = "black", linetype = "dashed") +
  geom_hline(aes(yintercept = 0), colour = "black", linetype = "dashed") +
  geom_abline(aes(intercept = 0, slope = 1), colour = "red") +
  geom_point() +
  geom_errorbar() +
  facet_wrap(~title, nrow = 2) +
  theme_minimal() +
  labs(x = "Predicted HbA1c benefit (mmol/mol)", y = "Observed HbA1c benefit* (mmol/mol)")


pdf("Outputs/04.drug_pair_standard.pdf", width = 12, height = 5)
plot_drugpairs +
  theme(
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.spacing = unit(1, "lines"),
    strip.text = element_text(size = 13)
  )
dev.off()


# BMI categories: Predicted vs Observed response ----

# Create BMI categories

# Create BMI categories and add observed response
analysis_female45y_bmi <- analysis_female45y %>%
  mutate(
    bmi_category = case_when(
      prebmi < 30 ~ "BMI: <30 kg/m²",
      prebmi < 35 ~ "BMI: 30-<35 kg/m²",
      prebmi < 40 ~ "BMI: 35-<40 kg/m²",
      TRUE ~ "BMI: ≥40 kg/m²"
    ),
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: ≥40 kg/m²")),
    observed_response = posthba1cfinal - prehba1c
  )

# Table of characteristics by BMI category ----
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

# Calculate predicted and observed HbA1c for each drug by BMI category
bmi_drug_response <- analysis_female45y_bmi %>%
  filter(!is.na(bmi_category)) %>%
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
    n = n(),
    .groups = "drop"
  )

# Add sample size to facet labels
bmi_category_labels <- analysis_female45y_bmi %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  group_by(bmi_category) %>%
  summarise(n_total = n(), .groups = "drop") %>%
  mutate(bmi_label = paste0(bmi_category, "\n(n=", format(n_total, big.mark=","), ")"))

bmi_drug_response <- bmi_drug_response %>%
  left_join(bmi_category_labels %>% select(bmi_category, bmi_label), by = "bmi_category") %>%
  mutate(bmi_category = factor(bmi_label, levels = bmi_category_labels$bmi_label)) %>%
  select(-bmi_label)

# Create plot
plot_bmi_drug_response <- bmi_drug_response %>%
  ggplot(aes(x = drug, y = mean_predicted_response, fill = drug)) +
  geom_col(width = 0.7) +
  facet_wrap(~bmi_category, ncol = 4) +
  scale_fill_manual(
    values = drug_colours_github,
    labels = drug_names,
    name = "Drug",
    guide = "none"
  ) +
  scale_y_continuous(limits = c(-15, 0), breaks = seq(-15, 0, 5)) +
  theme_minimal() +
  labs(
    x = NULL,
    y = "Predicted HbA1c response (mmol/mol)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines")
  )

pdf("Outputs/04.bmi_drug_predicted_response.pdf", width = 8, height = 4)
plot_bmi_drug_response
dev.off()


# Validation: Observed response by drug and BMI category ----

# Calculate observed response for each drug and BMI category
bmi_drug_observed <- analysis_female45y_bmi %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  mutate(
    observed_response = posthba1cfinal - prehba1c
  ) %>%
  group_by(bmi_category, drugclass) %>%
  summarise(
    mean_observed_response = mean(observed_response, na.rm = TRUE),
    mean_baseline_hba1c = mean(prehba1c, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  rename(drug = drugclass)

# Add sample size labels to match predicted plot
bmi_drug_observed <- bmi_drug_observed %>%
  left_join(bmi_category_labels %>% select(bmi_category, bmi_label), by = "bmi_category") %>%
  mutate(bmi_category = factor(bmi_label, levels = bmi_category_labels$bmi_label)) %>%
  select(-bmi_label)

# Create observed response plot
plot_bmi_drug_observed <- bmi_drug_observed %>%
  ggplot(aes(x = drug, y = mean_observed_response, fill = drug)) +
  geom_col(width = 0.7) +
  facet_wrap(~bmi_category, ncol = 4) +
  scale_fill_manual(
    values = drug_colours_github,
    labels = drug_names,
    name = "Drug",
    guide = "none"
  ) +
  scale_y_continuous(limits = c(-15, 0), breaks = seq(-15, 0, 5)) +
  theme_minimal() +
  labs(
    x = NULL,
    y = "Observed HbA1c response (mmol/mol)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines")
  )

pdf("Outputs/04.bmi_drug_observed_response.pdf", width = 8, height = 4)
plot_bmi_drug_observed
dev.off()

# Check baseline HbA1c balance across drugs within BMI categories
baseline_balance_check <- bmi_drug_observed %>%
  select(bmi_category, drug, mean_baseline_hba1c) %>%
  pivot_wider(names_from = drug, values_from = mean_baseline_hba1c, names_prefix = "baseline_")


# Adjusted observed response (adjusting for baseline HbA1c) ----

# Calculate adjusted mean observed response using linear model
bmi_drug_observed_adj <- analysis_female45y_bmi %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  mutate(
    observed_response = posthba1cfinal - prehba1c,
    bmi_drug = paste(bmi_category, drugclass, sep = "_")
  ) %>%
  # Fit model adjusting for baseline HbA1c
  {
    model_adj <- lm(observed_response ~ prehba1c + bmi_drug - 1, data = .)
    
    # Get unique combinations
    unique_combos <- distinct(., bmi_category, drugclass, bmi_drug)
    
    # Create prediction data at mean baseline HbA1c
    mean_baseline <- mean(.$prehba1c, na.rm = TRUE)
    
    pred_data <- unique_combos %>%
      mutate(prehba1c = mean_baseline)
    
    # Get adjusted predictions
    pred_data$mean_observed_response_adj <- predict(model_adj, newdata = pred_data)
    
    # Also get sample sizes
    sample_sizes <- group_by(., bmi_category, drugclass) %>%
      summarise(n = n(), .groups = "drop")
    
    pred_data %>%
      select(bmi_category, drugclass, mean_observed_response_adj) %>%
      left_join(sample_sizes, by = c("bmi_category", "drugclass"))
  } %>%
  rename(drug = drugclass)

# Add sample size labels to match predicted plot
bmi_drug_observed_adj <- bmi_drug_observed_adj %>%
  left_join(bmi_category_labels %>% select(bmi_category, bmi_label), by = "bmi_category") %>%
  mutate(bmi_category = factor(bmi_label, levels = bmi_category_labels$bmi_label)) %>%
  select(-bmi_label)

# Create adjusted observed response plot
plot_bmi_drug_observed_adj <- bmi_drug_observed_adj %>%
  ggplot(aes(x = drug, y = mean_observed_response_adj, fill = drug)) +
  geom_col(width = 0.7) +
  facet_wrap(~bmi_category, ncol = 4) +
  scale_fill_manual(
    values = drug_colours_github,
    labels = drug_names,
    name = "Drug",
    guide = "none"
  ) +
  scale_y_continuous(limits = c(-15, 0), breaks = seq(-15, 0, 5)) +
  theme_minimal() +
  labs(
    x = NULL,
    y = "Adjusted observed HbA1c response (mmol/mol)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines")
  )

pdf("Outputs/04.bmi_drug_observed_response_adjusted.pdf", width = 8, height = 4)
plot_bmi_drug_observed_adj
dev.off()


# Predicted vs observed side-by-side (per BMI facet) ----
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

pdf("Outputs/04.bmi_drug_pred_vs_obs_side_by_side.pdf", width = 8, height = 4)
plot_bmi_side_by_side
dev.off()

