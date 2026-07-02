# ============================================================================
# 06. Adherence (medication possession ratio, MPR) analysis
#
# Tests whether adherence explains the gap between model-predicted and observed
# HbA1c response (particularly for GLP-1RA).
#
# Requires: fivedrugmodel_5knot_share_20230823.Rdata (pre-fitted model)
#
# Overall flow:
#   1. Load the main cohort, impute predictors, and predict each drug class's
#      HbA1c response from the model.
#   2. Join the medication possession ratio (MPR) data and categorise adherence
#      (<=80% vs >80%).
#   3. Compare observed vs predicted response across BMI subgroups and adherence
#      categories.
#   4. Re-assess model calibration (overall and pairwise) stratified by
#      adherence.
#   5. Summarise MPR and estimate the effect of adherence on HbA1c response by
#      drug class.
#
# Produces:
#   - Observed vs predicted response figures by BMI subgroup and adherence
#   - Model calibration figures stratified by adherence
#   - MPR summary statistics and adherence-effect estimates (tables)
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




# Analysis of HbA1c #########################################

analysis_primaryoutcome <- analysis_imputed %>%
  filter(!is.na(posthba1cfinal))

# predictions from the model
analysis_primaryoutcome <- analysis_primaryoutcome %>%
  mutate(
    pred.SGLT2 = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "SGLT2")),
    pred.GLP1 = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "GLP1")),
    pred.DPP4 = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "DPP4")),
    pred.SU = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "SU")),
    pred.TZD = predict(m1.5.final, newdata = analysis_primaryoutcome %>% mutate(drugclass = "TZD"))
  )

# number of patients
nrow(analysis_primaryoutcome)
length(unique(analysis_primaryoutcome %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid) %>% unlist()))

analysis_glp1 <- analysis_primaryoutcome %>%
    filter(drugclass == "GLP1") %>%
    filter(!str_detect(tolower(drug_substance), "semaglutide"))

# number of patients
nrow(analysis_glp1)
length(unique(analysis_glp1 %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid) %>% unlist()))


## Investigating descrepancy between observed and predicted HbA1c in GLP1 group

# set up dataset
MPR_data <- analysis_female45y_raw %>%
  analysis$cached("analysis_female45y") %>%
  # select variables needed (to shorten the load time)
  select(
    patid, dstartdate, drug_substance, drug_class,
    contains("MPR")
  ) %>%
  collect() %>%
  mutate(patid=as.character(patid)) %>%
  mutate_if(is.integer64, as.integer) %>%
  group_by(patid, dstartdate, drug_class) %>%
  mutate(row = 1:n()) %>%
  ungroup() %>%
  filter(row == 1) %>%
  select(-row) %>%
  mutate(pated = paste(patid, dstartdate, drug_class, sep = ".")) %>%
  select(-patid, -dstartdate, -drug_class)


# BMI categories ########################################
# kept in line with 03.outcomes_by_bmi_analysis.R

bmi_levels <- c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing")

# BMI subgroups as plotted here: drug subgroups + an "Overall" column
bmi_plot_levels <- c(bmi_levels, "Overall")

add_bmi_category <- function(data) {
  data %>%
    mutate(
      bmi_category = case_when(
        is.na(prebmi)  ~ "Missing",
        prebmi < 30    ~ "BMI: <30 kg/m²",
        prebmi < 35    ~ "BMI: 30-<35 kg/m²",
        prebmi < 40    ~ "BMI: 35-<40 kg/m²",
        TRUE           ~ "BMI: >=40 kg/m²"
      ),
      bmi_category = factor(bmi_category, levels = bmi_levels)
    )
}


dataset_with_MPR <- analysis_primaryoutcome %>%
  left_join(MPR_data, by = c("pated", "drug_substance")) %>%
  select(
    pated, drugclass, drug_substance, prehba1c, posthba1cfinal, prebmi,
    pred.SGLT2, pred.DPP4, pred.GLP1, pred.TZD, pred.SU,
    MPR_raw_resphba1c, MPR_adj_resphba1c, MPR_strict_resphba1c, MPR_min1_resphba1c
  ) %>%
  add_bmi_category() %>%
  mutate(
    MPR_raw_cat = case_when(
      MPR_raw_resphba1c >= 20 & MPR_raw_resphba1c <= 80 ~ "<=80%",
      MPR_raw_resphba1c > 80 & MPR_raw_resphba1c <= 120 ~ ">80%",
      TRUE ~ NA_character_
    ),
    MPR_raw_cat = factor(MPR_raw_cat, levels = c("<=80%", ">80%")),
    MPR_raw_cat_simple = case_when(
      MPR_raw_resphba1c <= 80 ~ "<=80%",
      MPR_raw_resphba1c > 80 ~ ">80%",
      TRUE ~ NA_character_
    ),
    MPR_raw_cat_simple = factor(MPR_raw_cat_simple, levels = c("<=80%", ">80%")),
    MPR_adj_cat = case_when(
      MPR_adj_resphba1c >= 20 & MPR_adj_resphba1c <= 80 ~ "<=80%",
      MPR_adj_resphba1c > 80 & MPR_adj_resphba1c <= 120 ~ ">80%",
      TRUE ~ NA_character_
    ),
    MPR_adj_cat = factor(MPR_adj_cat, levels = c("<=80%", ">80%")),
    MPR_adj_cat_simple = case_when(
      MPR_adj_resphba1c <= 80 ~ "<=80%",
      MPR_adj_resphba1c > 80 ~ ">80%",
      TRUE ~ NA_character_
    ),
    MPR_adj_cat_simple = factor(MPR_adj_cat_simple, levels = c("<=80%", ">80%")),
    MPR_strict_cat = case_when(
      MPR_strict_resphba1c >= 20 & MPR_strict_resphba1c <= 80 ~ "<=80%",
      MPR_strict_resphba1c > 80 & MPR_strict_resphba1c <= 120 ~ ">80%",
      TRUE ~ NA_character_
    ),
    MPR_strict_cat = factor(MPR_strict_cat, levels = c("<=80%", ">80%")),
    MPR_strict_cat_simple = case_when(
      MPR_strict_resphba1c <= 80 ~ "<=80%",
      MPR_strict_resphba1c > 80 ~ ">80%",
      TRUE ~ NA_character_
    ),
    MPR_strict_cat_simple = factor(MPR_strict_cat_simple, levels = c("<=80%", ">80%")),
    MPR_min1_cat = case_when(
      MPR_min1_resphba1c >= 20 & MPR_min1_resphba1c <= 80 ~ "<=80%",
      MPR_min1_resphba1c > 80 & MPR_min1_resphba1c <= 120 ~ ">80%",
      TRUE ~ NA_character_
    ),
    MPR_min1_cat = factor(MPR_min1_cat, levels = c("<=80%", ">80%")),
    MPR_min1_cat_simple = case_when(
      MPR_min1_resphba1c <= 80 ~ "<=80%",
      MPR_min1_resphba1c > 80 ~ ">80%",
      TRUE ~ NA_character_
    ),
    MPR_min1_cat_simple = factor(MPR_min1_cat_simple, levels = c("<=80%", ">80%"))
  ) %>%
  mutate(
    pred.drugclass = case_when(
      drugclass == "GLP1" ~ pred.GLP1,
      drugclass == "SGLT2" ~ pred.SGLT2,
      drugclass == "DPP4" ~ pred.DPP4,
      drugclass == "SU" ~ pred.SU,
      drugclass == "TZD" ~ pred.TZD,
      TRUE ~ NA_real_
    )
  )



# Observed response by MPR category

drug_colours_github <- c(
  "SGLT2" = "#E69F00",
  "GLP1"= "#56B4E9",
  "SU" = "#CC79A7",
  "DPP4" = "#0072B2",
  "TZD" = "#D55E00"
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

# ---- HbA1c response by BMI subgroup and MPR category (with overall) ----

# Specify which MPR variable to use (easily changeable)
mpr_var <- "MPR_raw_cat_simple"  # Options: MPR_raw_cat_simple, MPR_adj_cat_simple, MPR_strict_cat_simple, MPR_min1_cat_simple

# Add overall BMI category
dataset_with_MPR_bmi_overall <- dataset_with_MPR %>%
  mutate(bmi_category = "Overall")

dataset_with_MPR_bmi_all <- bind_rows(dataset_with_MPR, dataset_with_MPR_bmi_overall)

# Calculate observed response (actual - baseline)
dataset_with_MPR_bmi_all <- dataset_with_MPR_bmi_all %>%
  mutate(
    observed_response = posthba1cfinal - prehba1c
  )

# Summarise observed response by BMI, drug, and MPR
bmi_mpr_drug_hba1c_observed <- dataset_with_MPR_bmi_all %>%
  filter(!is.na(bmi_category)) %>%
  filter(!is.na(!!sym(mpr_var))) %>%
  group_by(bmi_category, drugclass, !!sym(mpr_var)) %>%
  summarise(
    n = n(),
    response = mean(observed_response, na.rm = TRUE),
    se = sd(observed_response, na.rm = TRUE) / sqrt(sum(!is.na(observed_response))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  filter(n >= 10) %>%
  rename(drug = drugclass, mpr_category = !!sym(mpr_var))

# Get total n for each BMI category and MPR category
bmi_mpr_totals <- dataset_with_MPR_bmi_all %>%
  filter(!is.na(!!sym(mpr_var))) %>%
  group_by(bmi_category, !!sym(mpr_var)) %>%
  summarise(total_n = n(), .groups = "drop") %>%
  rename(mpr_category = !!sym(mpr_var))

# Add total n to the observed response data and create facet labels
bmi_mpr_drug_hba1c_observed <- bmi_mpr_drug_hba1c_observed %>%
  left_join(bmi_mpr_totals, by = c("bmi_category", "mpr_category")) %>%
  mutate(
    facet_label_bmi = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
    facet_label_bmi = factor(facet_label_bmi, levels = unique(facet_label_bmi[order(match(bmi_category, bmi_plot_levels))])),
    mpr_category = factor(mpr_category, levels = c("<=80%", ">80%")),
    type = "Observed"
  )

# Ensure proper BMI category order for observed data
bmi_mpr_drug_hba1c_observed <- bmi_mpr_drug_hba1c_observed %>%
  mutate(bmi_category = factor(bmi_category, levels = bmi_plot_levels))

# Calculate y-axis limits for observed only
y_min_obs <- min(bmi_mpr_drug_hba1c_observed$ci_low, na.rm = TRUE)
y_max_obs <- max(bmi_mpr_drug_hba1c_observed$ci_high, na.rm = TRUE)
y_buffer_obs <- (y_max_obs - y_min_obs) * 0.1
y_limits_obs <- c(y_min_obs - y_buffer_obs, y_max_obs + y_buffer_obs)

# Plot function for observed only
create_bmi_mpr_plot_observed <- function(data, mpr_cat, include_legend = FALSE, include_title = FALSE, y_lim = NULL) {
  data_filtered <- data %>% filter(mpr_category == mpr_cat)
  
  p <- data_filtered %>%
    ggplot(aes(x = drug, y = response, fill = drug)) +
    geom_col(width = 0.7, color = "black", size = 0.1) +
    geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.7, color = "black") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red", size = 0.5) +
    scale_fill_manual(values = drug_colours_github, name = NULL, labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
    scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
    scale_y_continuous(limits = y_lim) +
    facet_wrap(~ facet_label_bmi, nrow = 1) +
    labs(
      x = NULL,
      y = make_axis_label("HbA1c response (mmol/mol)"),
      title = if(include_title) make_axis_label(paste("HbA1c response (Observed) by BMI subgroup and", sub("_cat_simple|_cat", "", mpr_var))) else NULL,
      subtitle = paste("MPR:", mpr_cat)
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.spacing = unit(1, "lines"),
      legend.position = if(include_legend) "bottom" else "none",
      strip.text = element_text(size = 10),
      plot.title = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 11, hjust = 0.5)
    )
  
  return(p)
}

# Create observed-only plots for each MPR category
plot_obs_low <- create_bmi_mpr_plot_observed(bmi_mpr_drug_hba1c_observed, "<=80%", include_legend = FALSE, include_title = TRUE, y_lim = y_limits_obs)
plot_obs_high <- create_bmi_mpr_plot_observed(bmi_mpr_drug_hba1c_observed, ">80%", include_legend = TRUE, include_title = FALSE, y_lim = y_limits_obs)

# Combine observed plots with patchwork
plot_bmi_mpr_observed <- plot_obs_low / plot_obs_high

ggsave(
  paste0(output_path, "/06.bmi_drug_obs_error_bar_by_mpr.pdf"),
  plot_bmi_mpr_observed,
  width = 16,
  height = 8
)




# # ---- Observed and Predicted Response ----

# # Calculate predicted response by BMI, drug, and MPR
# bmi_mpr_drug_hba1c_predicted <- dataset_with_MPR_bmi_all %>%
#   filter(!is.na(bmi_category)) %>%
#   filter(!is.na(!!sym(mpr_var))) %>%
#   pivot_longer(
#     cols = starts_with("pred."),
#     names_to = "drug",
#     values_to = "predicted_hba1c",
#     names_prefix = "pred."
#   ) %>%
#   filter(drug != "drugclass") %>%  # Exclude pred.drugclass
#   mutate(
#     predicted_response = predicted_hba1c - prehba1c
#   ) %>%
#   group_by(bmi_category, drug, !!sym(mpr_var)) %>%
#   summarise(
#     n = n(),
#     response = mean(predicted_response, na.rm = TRUE),
#     se = sd(predicted_response, na.rm = TRUE) / sqrt(sum(!is.na(predicted_response))),
#     ci_low = response - 1.96 * se,
#     ci_high = response + 1.96 * se,
#     .groups = "drop"
#   ) %>%
#   filter(n >= 10) %>%
#   rename(mpr_category = !!sym(mpr_var)) %>%
#   left_join(bmi_mpr_totals, by = c("bmi_category", "mpr_category")) %>%
#   mutate(
#     facet_label_bmi = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
#     facet_label_bmi = factor(facet_label_bmi, levels = unique(facet_label_bmi[order(match(bmi_category, bmi_plot_levels))])),
#     mpr_category = factor(mpr_category, levels = c("<=80%", ">80%")),
#     type = "Predicted"
#   )

# # Combine observed and predicted (observed only from the original observed data)
# bmi_mpr_drug_hba1c_combined <- bind_rows(
#   bmi_mpr_drug_hba1c_observed,
#   bmi_mpr_drug_hba1c_predicted
# )

# # Ensure proper BMI category order for combined data
# bmi_mpr_drug_hba1c_combined <- bmi_mpr_drug_hba1c_combined %>%
#   mutate(bmi_category = factor(bmi_category, levels = bmi_plot_levels))

# # Calculate y-axis limits for combined data
# y_min_comb <- min(bmi_mpr_drug_hba1c_combined$ci_low, na.rm = TRUE)
# y_max_comb <- max(bmi_mpr_drug_hba1c_combined$ci_high, na.rm = TRUE)
# y_buffer_comb <- (y_max_comb - y_min_comb) * 0.1
# y_limits_comb <- c(y_min_comb - y_buffer_comb, y_max_comb + y_buffer_comb)

# # Plot function for observed and predicted
# create_bmi_mpr_plot_combined <- function(data, mpr_cat, include_legend = FALSE, include_title = FALSE, y_lim = NULL) {
#   data_filtered <- data %>% filter(mpr_category == mpr_cat)
  
#   p <- data_filtered %>%
#     ggplot(aes(x = drug, y = response, fill = drug)) +
#     geom_col(aes(alpha = type), position = position_dodge(width = 0.75), width = 0.7, color = "black", size = 0.1) +
#     geom_errorbar(aes(ymin = ci_low, ymax = ci_high, group = type), 
#                   position = position_dodge(width = 0.75), width = 0.3, linewidth = 0.7, color = "black") +
#     geom_hline(yintercept = 0, linetype = "dashed", color = "red", size = 0.5) +
#     scale_fill_manual(values = drug_colours_github, name = NULL, labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
#     scale_alpha_manual(values = c("Observed" = 1, "Predicted" = 0.5), name = NULL) +
#     scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
#     scale_y_continuous(limits = y_lim) +
#     facet_wrap(~ facet_label_bmi, nrow = 1) +
#     labs(
#       x = NULL,
#       y = make_axis_label("HbA1c response (mmol/mol)"),
#       title = if(include_title) make_axis_label(paste("HbA1c response (Observed vs Predicted) by BMI subgroup and", sub("_cat_simple|_cat", "", mpr_var))) else NULL,
#       subtitle = paste("MPR:", mpr_cat)
#     ) +
#     theme_minimal() +
#     theme(
#       axis.text.x = element_text(angle = 45, hjust = 1),
#       panel.spacing = unit(1, "lines"),
#       legend.position = if(include_legend) "bottom" else "none",
#       strip.text = element_text(size = 10),
#       plot.title = element_text(size = 14, face = "bold"),
#       plot.subtitle = element_text(size = 11, hjust = 0.5)
#     )
  
#   return(p)
# }

# # Create combined plots for each MPR category
# plot_comb_low <- create_bmi_mpr_plot_combined(bmi_mpr_drug_hba1c_combined, "<=80%", include_legend = FALSE, include_title = TRUE, y_lim = y_limits_comb)
# plot_comb_high <- create_bmi_mpr_plot_combined(bmi_mpr_drug_hba1c_combined, ">80%", include_legend = TRUE, include_title = FALSE, y_lim = y_limits_comb)

# # Combine observed + predicted plots with patchwork
# plot_bmi_mpr_combined <- plot_comb_low / plot_comb_high

# ggsave(
#   paste0(output_path, "/06.bmi_drug_obs_pred_error_bar_by_mpr.pdf"),
#   plot_bmi_mpr_combined,
#   width = 16,
#   height = 8
# )




# Calibration analysis by MPR category #########################################

# Filter to non-GLP1 drugs or GLP1 with MPR data
analysis_primaryoutcome_mpr <- analysis_primaryoutcome %>%
  left_join(MPR_data, by = c("pated", "drug_substance")) %>%
  filter(!is.na(MPR_adj_resphba1c)) %>%
  mutate(
    MPR_adj_cat_simple = case_when(
      MPR_adj_resphba1c <= 80 ~ "<=80%",
      MPR_adj_resphba1c > 80 ~ ">80%",
      TRUE ~ NA_character_
    ),
    MPR_adj_cat_simple = factor(MPR_adj_cat_simple, levels = c("<=80%", ">80%"))
  )

# Check sample sizes by MPR category
analysis_primaryoutcome_mpr %>%
  group_by(MPR_adj_cat_simple, drugclass) %>%
  summarise(n = n(), .groups = "drop") %>%
  print()

## Overall calibration by MPR category ----

### MPR <=80% ----

analysis_mpr_low <- analysis_primaryoutcome_mpr %>%
  filter(MPR_adj_cat_simple == "<=80%")

overall_benefit_calibration_mpr_low_summary <- cateval::compute_overall_benefit_performance(
  data = analysis_mpr_low %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

overall_benefit_calibration_mpr_low <- cateval::compute_overall_benefit(
  data = analysis_mpr_low %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  cal_groups = 10,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

overall_benefit_calibration_mpr_low_estimate <- cateval::compute_overall_benefit(
  data = analysis_mpr_low %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  cal_groups = 1,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

print("MPR <=80% Overall Benefit:")
print(overall_benefit_calibration_mpr_low_estimate)
#       mean     coef coef_low coef_high n_groups   n
# 1 5.981523 4.832891 3.121796  6.543985        1 593
### MPR >80% ----

analysis_mpr_high <- analysis_primaryoutcome_mpr %>%
  filter(MPR_adj_cat_simple == ">80%")

overall_benefit_calibration_mpr_high_summary <- cateval::compute_overall_benefit_performance(
  data = analysis_mpr_high %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

overall_benefit_calibration_mpr_high <- cateval::compute_overall_benefit(
  data = analysis_mpr_high %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  cal_groups = 10,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

overall_benefit_calibration_mpr_high_estimate <- cateval::compute_overall_benefit(
  data = analysis_mpr_high %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  cal_groups = 1,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group")
)

print("MPR >80% Overall Benefit:")
print(overall_benefit_calibration_mpr_high_estimate)
#       mean     coef coef_low coef_high n_groups    n
# 1 6.355921 7.758394  6.79777  8.719018        1 1635

## Pairwise calibration by MPR category ----

### MPR <=80% ----

unified_analysis_mpr_low <- cateval::unified_validation(
  data = analysis_mpr_low, 
  drug_var = "drugclass",
  drugs = c("SGLT2", "GLP1", "TZD", "SU", "DPP4"),
  prediction_vars = paste0("pred.", c("SGLT2", "GLP1", "TZD", "SU", "DPP4")),
  outcome_var = "posthba1cfinal",
  cal_groups = c(3, 5, 10),
  adjustment_var = c("t2dmduration", "prebmi", "prehba1c", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline")
)

### MPR >80% ----

unified_analysis_mpr_high <- cateval::unified_validation(
  data = analysis_mpr_high, 
  drug_var = "drugclass",
  drugs = c("SGLT2", "GLP1", "TZD", "SU", "DPP4"),
  prediction_vars = paste0("pred.", c("SGLT2", "GLP1", "TZD", "SU", "DPP4")),
  outcome_var = "posthba1cfinal",
  cal_groups = c(3, 5, 10),
  adjustment_var = c("t2dmduration", "prebmi", "prehba1c", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline")
)


## Calibration plots by MPR category ----

drug_names <- c(
  "SGLT2" = "SGLT2i",
  "GLP1"= "GLP-1RA",
  "SU" = "SU",
  "DPP4" = "DPP4i",
  "TZD" = "TZD"
)

### Overall calibration plots ----

plot_calibration_mpr_low <- overall_benefit_calibration_mpr_low %>%
  ggplot(aes(x = mean, y = coef, ymin = coef_low, ymax = coef_high)) +
  geom_vline(aes(xintercept = 0), colour = "black", linetype = "dashed") +
  geom_hline(aes(yintercept = 0), colour = "black", linetype = "dashed") +
  geom_abline(aes(intercept = 0, slope = 1), colour = "red") +
  geom_point() +
  geom_errorbar() +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
  scale_x_continuous(breaks = scales::breaks_width(2)) +
  scale_y_continuous(breaks = scales::breaks_width(2)) +
  coord_equal(
    xlim = range(c(overall_benefit_calibration_mpr_low$mean, overall_benefit_calibration_mpr_low$coef_low, overall_benefit_calibration_mpr_low$coef_high, 0), na.rm = TRUE),
    ylim = range(c(overall_benefit_calibration_mpr_low$mean, overall_benefit_calibration_mpr_low$coef_low, overall_benefit_calibration_mpr_low$coef_high, 0), na.rm = TRUE),
    expand = FALSE
  ) +
  theme_minimal() +
  labs(
    x = make_axis_label("Predicted HbA1c benefit (mmol/mol)"),
    y = make_axis_label("Observed HbA1c benefit (mmol/mol)"),
    title = paste0("Overall benefit: MPR <=80% (", sum(overall_benefit_calibration_mpr_low$n), " matched pairs)")
  )

plot_calibration_mpr_high <- overall_benefit_calibration_mpr_high %>%
  ggplot(aes(x = mean, y = coef, ymin = coef_low, ymax = coef_high)) +
  geom_vline(aes(xintercept = 0), colour = "black", linetype = "dashed") +
  geom_hline(aes(yintercept = 0), colour = "black", linetype = "dashed") +
  geom_abline(aes(intercept = 0, slope = 1), colour = "red") +
  geom_point() +
  geom_errorbar() +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
  scale_x_continuous(breaks = scales::breaks_width(2)) +
  scale_y_continuous(breaks = scales::breaks_width(2)) +
  coord_equal(
    xlim = range(c(overall_benefit_calibration_mpr_high$mean, overall_benefit_calibration_mpr_high$coef_low, overall_benefit_calibration_mpr_high$coef_high, 0), na.rm = TRUE),
    ylim = range(c(overall_benefit_calibration_mpr_high$mean, overall_benefit_calibration_mpr_high$coef_low, overall_benefit_calibration_mpr_high$coef_high, 0), na.rm = TRUE),
    expand = FALSE
  ) +
  theme_minimal() +
  labs(
    x = make_axis_label("Predicted HbA1c benefit (mmol/mol)"),
    y = make_axis_label("Observed HbA1c benefit (mmol/mol)"),
    title = paste0("Overall benefit: MPR >80% (", sum(overall_benefit_calibration_mpr_high$n), " matched pairs)")
  )

# Combine plots
plot_calibration_mpr_combined <- plot_calibration_mpr_low / plot_calibration_mpr_high

ggsave(
  paste0(output_path, "/06.overall_calibration_by_mpr.pdf"),
  plot_calibration_mpr_combined,
  width = 8,
  height = 10
)


### Pairwise calibration plots ----

plot_drugpairs_mpr_low <- unified_analysis_mpr_low %>%
  # filter(!(n_groups %in% c(5, 10) & drug1 == "GLP1" & drug2 == "DPP4")) %>%
  # filter(!(n_groups %in% c(5, 10) & drug1 == "GLP1" & drug2 == "TZD")) %>%
  # filter(!(n_groups %in% c(10) & drug1 == "SU" & drug2 == "DPP4")) %>%
  # filter(!(n_groups %in% c(5, 10) & drug1 == "TZD" & drug2 == "DPP4")) %>%
  # filter(!(n_groups %in% c(10) & drug1 == "SGLT2" & drug2 == "DPP4")) %>%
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
  geom_point(colour = "#800020") +
  geom_errorbar(colour = "#800020") +
  facet_wrap(~title, nrow = 2) +
  coord_fixed(ratio = 1) +
  scale_x_continuous(limits = function(x) c(-max(abs(x)), max(abs(x)))) +
  scale_y_continuous(limits = function(x) c(-max(abs(x)), max(abs(x)))) +
  theme_classic() +
  labs(
    x = make_axis_label("Predicted HbA1c benefit (mmol/mol)"),
    y = make_axis_label("Observed HbA1c benefit (mmol/mol)"),
    title = "Pairwise calibration: MPR <=80%"
  )

plot_drugpairs_mpr_high <- unified_analysis_mpr_high %>%
  # filter(!(n_groups %in% c(5, 10) & drug1 == "GLP1" & drug2 == "DPP4")) %>%
  # filter(!(n_groups %in% c(5, 10) & drug1 == "GLP1" & drug2 == "TZD")) %>%
  # filter(!(n_groups %in% c(10) & drug1 == "SU" & drug2 == "DPP4")) %>%
  # filter(!(n_groups %in% c(5, 10) & drug1 == "TZD" & drug2 == "DPP4")) %>%
  # filter(!(n_groups %in% c(10) & drug1 == "SGLT2" & drug2 == "DPP4")) %>%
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
  geom_point(colour = "#800020") +
  geom_errorbar(colour = "#800020") +
  facet_wrap(~title, nrow = 2) +
  coord_fixed(ratio = 1) +
  scale_x_continuous(limits = function(x) c(-max(abs(x)), max(abs(x)))) +
  scale_y_continuous(limits = function(x) c(-max(abs(x)), max(abs(x)))) +
  theme_classic() +
  labs(
    x = make_axis_label("Predicted HbA1c benefit (mmol/mol)"),
    y = make_axis_label("Observed HbA1c benefit (mmol/mol)"),
    title = "Pairwise calibration: MPR >80%"
  )

ggsave(
  paste0(output_path, "/06.pairwise_calibration_mpr_low.pdf"),
  plot_drugpairs_mpr_low +
    theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 13),
      panel.spacing = unit(1, "lines"),
      strip.text = element_text(size = 13),
      plot.title = element_text(size = 16, face = "bold")
    ),
  width = 12,
  height = 5
)

ggsave(
  paste0(output_path, "/06.pairwise_calibration_mpr_high.pdf"),
  plot_drugpairs_mpr_high +
    theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 13),
      panel.spacing = unit(1, "lines"),
      strip.text = element_text(size = 13),
      plot.title = element_text(size = 16, face = "bold")
    ),
  width = 12,
  height = 5
)


### Combined calibration figures (MPR <=80% and >80%) ----
# Two paper figures following the formatting of 04.figure_2.pdf:
#   - overall calibration for both MPR strata, side by side (A, B)
#   - pairwise calibration for both MPR strata, stacked one below the other (A, B)

# Overall calibration plots restyled to match 04.figure_2.pdf (theme_classic,
# no titles - panels distinguished by the A/B tags; subscript HbA1c axis labels
# already applied above)
theme_overall_combined <- theme_classic() +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 13)
  )

plot_calibration_mpr_low_combined <- plot_calibration_mpr_low +
  theme_overall_combined +
  labs(title = NULL)

plot_calibration_mpr_high_combined <- plot_calibration_mpr_high +
  theme_overall_combined +
  labs(title = NULL)

# Pairwise calibration plots - no titles; panels distinguished by the A/B tags
theme_pairwise_combined <- theme(
  axis.title = element_text(size = 14),
  axis.text = element_text(size = 12),
  panel.spacing = unit(1, "lines"),
  strip.text = element_text(size = 12)
)

plot_drugpairs_mpr_low_combined <- plot_drugpairs_mpr_low +
  labs(title = NULL) +
  theme_pairwise_combined

plot_drugpairs_mpr_high_combined <- plot_drugpairs_mpr_high +
  labs(title = NULL) +
  theme_pairwise_combined

# Figure 1: overall calibration for both MPR strata, side by side
plot_overall_calibration_by_mpr_paper <- (
  plot_calibration_mpr_low_combined | plot_calibration_mpr_high_combined
) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(size = 20, face = "bold")
  )

ggsave(
  paste0(output_path, "/06.overall_calibration_by_mpr_paper.pdf"),
  plot_overall_calibration_by_mpr_paper,
  width = 12,
  height = 6
)

ggsave(
  paste0(output_path, "/06.sfigure_4.pdf"),
  plot_overall_calibration_by_mpr_paper,
  width = 12,
  height = 6
)

# Figure 2: pairwise calibration for both MPR strata, stacked one below the other
plot_pairwise_calibration_by_mpr_paper <- (
  plot_drugpairs_mpr_low_combined / plot_drugpairs_mpr_high_combined
) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(size = 20, face = "bold")
  )

ggsave(
  paste0(output_path, "/06.pairwise_calibration_by_mpr_paper.pdf"),
  plot_pairwise_calibration_by_mpr_paper,
  width = 12,
  height = 12
)

ggsave(
  paste0(output_path, "/06.sfigure_5.pdf"),
  plot_pairwise_calibration_by_mpr_paper,
  width = 12,
  height = 12
)


# MPR summary statistics #########################################

## MPR summary by drug class ----

mpr_summary_by_drug <- dataset_with_MPR %>%
  filter(!is.na(MPR_adj_resphba1c)) %>%
  group_by(drugclass) %>%
  summarise(
    n = n(),
    mean_mpr = mean(MPR_adj_resphba1c, na.rm = TRUE),
    sd_mpr = sd(MPR_adj_resphba1c, na.rm = TRUE),
    n_mpr_less80 = sum(MPR_adj_resphba1c <= 80, na.rm = TRUE),
    pct_mpr_less80 = 100 * mean(MPR_adj_resphba1c <= 80, na.rm = TRUE),
    n_mpr_80plus = sum(MPR_adj_resphba1c > 80, na.rm = TRUE),
    pct_mpr_80plus = 100 * mean(MPR_adj_resphba1c > 80, na.rm = TRUE),
    .groups = "drop"
  )

print("MPR Summary by Drug Class:")
print(mpr_summary_by_drug)
#   drugclass     n mean_mpr sd_mpr n_mpr_less80 pct_mpr_less80 n_mpr_80plus
#   <chr>     <int>    <dbl>  <dbl>        <int>          <dbl>        <int>
# 1 DPP4       3785    101.    33.5          766           20.2         3019
# 2 GLP1       1193     83.9   49.7          453           38.0          740
# 3 SGLT2      3280     96.6   38.0          844           25.7         2436
# 4 SU         3925    103.   116.          1049           26.7         2876
# 5 TZD         849    101.    51.4          189           22.3          660

## Overall MPR summary ----

mpr_summary_overall <- dataset_with_MPR %>%
  filter(!is.na(MPR_adj_resphba1c)) %>%
  summarise(
    drugclass = "Overall",
    n = n(),
    mean_mpr = mean(MPR_adj_resphba1c, na.rm = TRUE),
    sd_mpr = sd(MPR_adj_resphba1c, na.rm = TRUE),
    n_mpr_less80 = sum(MPR_adj_resphba1c <= 80, na.rm = TRUE),
    pct_mpr_less80 = 100 * mean(MPR_adj_resphba1c <= 80, na.rm = TRUE),
    n_mpr_80plus = sum(MPR_adj_resphba1c > 80, na.rm = TRUE),
    pct_mpr_80plus = 100 * mean(MPR_adj_resphba1c > 80, na.rm = TRUE)
  )

print("Overall MPR Summary:")
print(mpr_summary_overall)
# 1   Overall 13032 98.96262 72.06981         3301       25.32996         9731
#   pct_mpr_80plus
# 1       74.67004

## Combined MPR summary table ----

mpr_summary_combined <- bind_rows(mpr_summary_by_drug, mpr_summary_overall)

write.csv(mpr_summary_combined, "Outputs/06.mpr_summary_combined.csv", row.names = FALSE)


# Coefficient for MPR on HbA1c response by drug #########################################

## Calculate HbA1c response ----

dataset_for_regression <- dataset_with_MPR %>%
  filter(!is.na(MPR_adj_cat_simple)) %>%
  mutate(
    hba1c_response = posthba1cfinal - prehba1c
  )

## Linear models for MPR effect on response by drug ----

mpr_coefficients_by_drug <- dataset_for_regression %>%
  group_by(drugclass) %>%
  summarise(
    n = n(),
    n_mpr_less80 = sum(MPR_adj_cat_simple == "<=80%", na.rm = TRUE),
    n_mpr_80plus = sum(MPR_adj_cat_simple == ">80%", na.rm = TRUE),
    model = list(lm(hba1c_response ~ MPR_adj_cat_simple + prehba1c)),
    .groups = "drop"
  ) %>%
  mutate(
    coefficient = map_dbl(model, ~coef(.x)[2]),
    se = map_dbl(model, ~summary(.x)$coefficients[2, 2]),
    ci_low = coefficient - 1.96 * se,
    ci_high = coefficient + 1.96 * se,
    p_value = map_dbl(model, ~summary(.x)$coefficients[2, 4])
  ) %>%
  select(-model)

print("Coefficient for MPR >80% vs <=80% on HbA1c Response by Drug:")
print(mpr_coefficients_by_drug)
#   drugclass     n n_mpr_less80 n_mpr_80plus coefficient    se ci_low ci_high
#   <chr>     <int>        <int>        <int>       <dbl> <dbl>  <dbl>   <dbl>
# 1 DPP4       3785          766         3019       -3.86 0.605  -5.04   -2.67
# 2 GLP1       1193          453          740       -5.83 0.965  -7.73   -3.94
# 3 SGLT2      3280          844         2436       -5.32 0.500  -6.30   -4.34
# 4 SU         3925         1049         2876       -4.09 0.533  -5.14   -3.05
# 5 TZD         849          189          660       -8.58 1.24  -11.0    -6.15

## Overall coefficient for MPR effect ----

mpr_model_overall <- lm(hba1c_response ~ MPR_adj_cat_simple + prehba1c, data = dataset_for_regression)

mpr_coefficient_overall <- data.frame(
  drugclass = "Overall",
  n = nrow(dataset_for_regression),
  n_mpr_less80 = sum(dataset_for_regression$MPR_adj_cat_simple == "<=80%", na.rm = TRUE),
  n_mpr_80plus = sum(dataset_for_regression$MPR_adj_cat_simple == ">80%", na.rm = TRUE),
  coefficient = coef(mpr_model_overall)[2],
  se = summary(mpr_model_overall)$coefficients[2, 2],
  ci_low = coef(mpr_model_overall)[2] - 1.96 * summary(mpr_model_overall)$coefficients[2, 2],
  ci_high = coef(mpr_model_overall)[2] + 1.96 * summary(mpr_model_overall)$coefficients[2, 2],
  p_value = summary(mpr_model_overall)$coefficients[2, 4]
)

print("Overall Coefficient for MPR >80% vs <=80% on HbA1c Response:")
print(mpr_coefficient_overall)
#                         drugclass     n n_mpr_less80 n_mpr_80plus coefficient
# MPR_adj_cat_simple>80%   Overall 13032         3301         9731   -4.405491
#                                se    ci_low   ci_high      p_value
# MPR_adj_cat_simple>80% 0.2987295 -4.991001 -3.819981 7.907793e-49

## Combined coefficients table ----

mpr_coefficients_combined <- bind_rows(mpr_coefficients_by_drug, mpr_coefficient_overall)

write.csv(mpr_coefficients_combined, "Outputs/06.mpr_coefficients_combined.csv", row.names = FALSE)

