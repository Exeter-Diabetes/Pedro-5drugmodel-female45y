# Model calibration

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


# Characteristics table by drug class (pre-imputation) #########################################

analysis_edited_drugclass <- analysis_edited %>%
  mutate(
    observed_response = posthba1cfinal - prehba1c,
    # Missing data indicators for key variables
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

## Table of characteristics stratified by drug class
drugclass_vars <- c(
  "agetx", "missing_agetx", 
  "t2dmduration", "missing_t2dmduration", 
  "ethnicity", "imd5", "smoke", 
  "prebmi", "missing_prebmi",
  "prehba1c", "missing_prehba1c", 
  "preegfr", "missing_preegfr", 
  "pretotalcholesterol", "missing_pretotalcholesterol", 
  "prehdl", "missing_prehdl", 
  "prealt", "missing_prealt", 
  "drugline", "ncurrtx", 
  "hba1cmonth", 
  "posthba1cfinal", "missing_posthba1cfinal",
  "observed_response"
)

drugclass_table <- CreateTableOne(
  vars = drugclass_vars,
  strata = "drugclass",
  data = analysis_edited_drugclass,
  factorVars = c("ethnicity", "imd5", "smoke", "drugline", "ncurrtx", 
                 "missing_agetx", "missing_t2dmduration", "missing_prehba1c", 
                 "missing_prebmi", "missing_preegfr", "missing_pretotalcholesterol", 
                 "missing_prehdl", "missing_prealt", "missing_posthba1cfinal"),
  includeNA = TRUE,
  test = FALSE
)

## Export table
drugclass_table_df <- print(
  drugclass_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE,
  includeOverall = TRUE
)
write.csv(drugclass_table_df, "Outputs/02.secondary_analysis.csv", row.names = TRUE)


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



# Analysis of HbA1c #########################################

## Number of patients who achieved <58 mmol/mol at 6/12 months
analysis_imputed %>%
  filter(!is.na(posthba1cfinal)) %>%
  summarise(
    total_patients = n(),
    achieved_target = sum(posthba1cfinal < 58, na.rm = TRUE),
    percent_achieved = achieved_target / total_patients * 100,
    mean_time_to_achieve = mean(hba1cmonth[posthba1cfinal < 58], na.rm = TRUE),
    median_time_to_achieve = median(hba1cmonth[posthba1cfinal < 58], na.rm = TRUE)
  ) %>% t()


analysis_primaryoutcome <- analysis_imputed %>%
  filter(!is.na(posthba1cfinal))

# number of patients
nrow(analysis_primaryoutcome)
length(unique(analysis_primaryoutcome %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid) %>% unlist()))

# predictions from the model
analysis_primaryoutcome <- analysis_primaryoutcome %>%
  mutate(
    pred.SGLT2 = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "SGLT2")),
    pred.GLP1 = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "GLP1")),
    pred.DPP4 = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "DPP4")),
    pred.SU = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "SU")),
    pred.TZD = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "TZD"))
  )


# Predicted optimal therapy #########################################


# Find optimal drug ----

rank1_optimal <- analysis_primaryoutcome %>%
  cateval::get_best_drugs(
    rank = 1,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("rank1"))

# Optimal drug breakdown
rank1_optimal %>%
  count(pred.rank1_drug_name) %>%
  print()
#   pred.rank1_drug_name    n
# 1                 GLP1 5119
# 2                SGLT2 6690
# 3                   SU  271
# 4                  TZD  950

analysis_primaryoutcome %>%
  select(drugclass) %>%
  cbind(rank1_optimal %>% select(pred.rank1_drug_name)) %>%
  mutate(
    concordant = ifelse(drugclass == pred.rank1_drug_name, "Concordant", "Discordant")
  ) %>%
  select(concordant) %>%
  table()
# Concordant Discordant 
#       2237      10793 

analysis_primaryoutcome %>%
  select(drugclass) %>%
  cbind(rank1_optimal %>% select(pred.rank1_drug_name)) %>%
  mutate(
    concordant = ifelse(drugclass == pred.rank1_drug_name, "Concordant", "Discordant")
  ) %>%
  select(concordant) %>%
  table() %>%
  prop.table()
# Concordant Discordant 
#  0.1716807  0.8283193 

tolerance3_optimal <- analysis_primaryoutcome %>%
  cateval::get_best_drugs(
    tolerance = 3,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("within"))




# Overall calibration #########################################

## Rank 1 ----

overall_benefit_calibration_rank1_summary <- cateval::compute_overall_benefit_performance(
  data = analysis_primaryoutcome %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

overall_benefit_calibration_rank1 <- cateval::compute_overall_benefit(
  data = analysis_primaryoutcome %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  cal_groups = 10,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

overall_benefit_calibration_rank1_estimate_value <- cateval::compute_overall_benefit(
  data = analysis_primaryoutcome %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  cal_groups = 1,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)
#       mean     coef coef_low coef_high n_groups    n
# 1 6.049731 5.990057 5.128141  6.851973        1 2234



# Unified validation ########################################

unified_analysis_adj <- cateval::unified_validation(
  data = analysis_primaryoutcome, 
  drug_var = "drugclass",
  drugs = c("SGLT2", "GLP1", "TZD", "SU", "DPP4"),
  prediction_vars = paste0("pred.", c("SGLT2", "GLP1", "TZD", "SU", "DPP4")),
  outcome_var = "posthba1cfinal",
  cal_groups = c(3, 5, 10),
  adjustment_var = c("t2dmduration", "prebmi", "prehba1c", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline")
)



##############################################################################
# Plots from model outputs

## Optimal drug combinations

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
  "TZD" = "TZD"
)

plot_tol3_optimal <- tolerance3_optimal %>%
  select(pred.within_3_of_best_drug_name) %>%
  mutate(
    pred.within_3_of_best_drug_name = str_replace_all(pred.within_3_of_best_drug_name, drug_names)
  ) %>%
  unlist() %>%
  cateval::optimal_drug_comparison_plot(groups = groups)

pdf("Outputs/02.drug_combinations.pdf", width = 14, height = 6)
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
names(drug_colours_viridis) <- c("DPP4", "GLP1", "SGLT2", "SU", "TZD")

drug_colours_github <- c(
  "SGLT2" = "#E69F00",
  "GLP1"= "#56B4E9",
  "SU" = "#CC79A7",
  "DPP4" = "#0072B2",
  "TZD" = "#D55E00"
)

#### For overall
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


pdf("Outputs/02.optimal_therapy_rank1.pdf", width = 10, height = 3.5)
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
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
  theme_minimal() +
  labs(x = "Predicted HbA1c benefit (mmol/mol)", y = "Observed HbA1c benefit* (mmol/mol)", title = paste0("Overall benefit (", sum(overall_benefit_calibration_rank1$n), " matched pairs)"))

pdf("Outputs/02.post_overall_calibration.pdf", width = 7, height = 5)
plot_calibration_rank1 +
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


pdf("Outputs/02.drug_pair_standard.pdf", width = 12, height = 5)
plot_drugpairs +
  theme(
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.spacing = unit(1, "lines"),
    strip.text = element_text(size = 13)
  )
dev.off()



