# BMI Subgroup Analysis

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

additional_outcomes <- additional_outcomes %>%
  analysis$cached("analysis_female45y") %>%
  select(
    patid, dstartdate, drug_class,
    preweight, postweight12m, postweight6m,
    presbp, postsbp12m, postsbp6m,
    stopdrug_3m_3mFU, postdrug_first_dka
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

## Table of characteristics by BMI category
clinical_vars <- c(
  "drugclass", # drug taken at the top
  "agetx", "t2dmduration", "ethnicity", "imd5", "smoke", "prehba1c", "prebmi", "preegfr", "pretotalcholesterol", "prehdl", "prealt", "drugline", "ncurrtx", "hba1cmonth", "posthba1cfinal", "observed_response"
)

bmi_table <- CreateTableOne(
  vars = clinical_vars,
  strata = "bmi_category",
  data = female45y_bmi,
  factorVars = c("drugclass", "ethnicity", "imd5", "smoke", "drugline", "ncurrtx"),
  includeNA = TRUE,
  test = FALSE
)

## Export table
bmi_table_df <- print(
  bmi_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE,
  includeOverall = FALSE
)
write.csv(bmi_table_df, "Outputs/characteristics_females45y_by_bmi.csv", row.names = TRUE)



## Predicted vs observed side-by-side (per BMI facet)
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

## Prepare data for side-by-side plot
bmi_drug_response <- female45y_bmi %>%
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

## Observed response
bmi_drug_observed <- female45y_bmi %>%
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

## Plot side-by-side
plot_bmi_side_by_side <- bmi_drug_pred_obs %>%
  ggplot(aes(x = drug, y = response, fill = drug, alpha = type)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, color = "black", size = 0.1) +
  facet_wrap(~bmi_category, ncol = 4) +
  scale_fill_manual(values = drug_colours_github, guide = 'none') +
  scale_alpha_manual(values = c(Predicted = 0.6, Observed = 1), name = NULL) +
  scale_y_continuous(limits = c(-15, 0), breaks = seq(-15, 0, 5)) +
  labs(
    x = NULL,
    y = "HbA1c response (mmol/mol)",
    alpha = "Type"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom"
  )

pdf("Outputs/05.bmi_drug_pred_vs_obs_side_by_side.pdf", width = 8, height = 4)
print(plot_bmi_side_by_side)
dev.off()


## BMI subgroup outcome summary and plot
bmi_outcomes <- female45y_bmi %>%
  left_join(
    additional_outcomes %>%
      select(pated, dstartdate, preweight, postweight12m, postweight6m,
             presbp, postsbp12m, postsbp6m,
             stopdrug_3m_3mFU, postdrug_first_dka),
    by = "pated"
  ) %>%
  mutate(
    final_weight = ifelse(!is.na(postweight12m), postweight12m, postweight6m),
    weight_change = final_weight - preweight,
    final_sbp = ifelse(!is.na(postsbp12m), postsbp12m, postsbp6m),
    sbp_change = final_sbp - presbp,
    dka_within_1y = ifelse(!is.na(postdrug_first_dka) & as.numeric(difftime(postdrug_first_dka, dstartdate, units = "days")) <= 365, 1, 0)
  )

## Summarise by BMI category and drugclass, with CIs
bmi_outcomes_summary <- bmi_outcomes %>%
  group_by(bmi_category, drugclass) %>%
  summarise(
    n = n(),
    mean_weight_change = mean(weight_change, na.rm = TRUE),
    se_weight_change = sd(weight_change, na.rm = TRUE) / sqrt(n),
    mean_sbp_change = mean(sbp_change, na.rm = TRUE),
    se_sbp_change = sd(sbp_change, na.rm = TRUE) / sqrt(n),
    pct_discontinued = mean(stopdrug_3m_3mFU == 1, na.rm = TRUE) * 100,
    se_discontinued = sqrt(pct_discontinued * (100 - pct_discontinued) / n),
    pct_dka_1y = mean(dka_within_1y, na.rm = TRUE) * 100,
    se_dka_1y = sqrt(pct_dka_1y * (100 - pct_dka_1y) / n),
    .groups = "drop"
  )

## Plot: barplot for each outcome by BMI category and drugclass

## Prepare long format for mean and SE
bmi_outcomes_long <- bmi_outcomes_summary %>%
  pivot_longer(
    cols = c(mean_weight_change, mean_sbp_change, pct_discontinued, pct_dka_1y),
    names_to = "outcome",
    values_to = "value"
  ) %>%
  mutate(se = case_when(
    outcome == "mean_weight_change" ~ bmi_outcomes_summary$se_weight_change[match(interaction(bmi_category, drugclass), interaction(bmi_outcomes_summary$bmi_category, bmi_outcomes_summary$drugclass))],
    outcome == "mean_sbp_change" ~ bmi_outcomes_summary$se_sbp_change[match(interaction(bmi_category, drugclass), interaction(bmi_outcomes_summary$bmi_category, bmi_outcomes_summary$drugclass))],
    outcome == "pct_discontinued" ~ bmi_outcomes_summary$se_discontinued[match(interaction(bmi_category, drugclass), interaction(bmi_outcomes_summary$bmi_category, bmi_outcomes_summary$drugclass))],
    outcome == "pct_dka_1y" ~ bmi_outcomes_summary$se_dka_1y[match(interaction(bmi_category, drugclass), interaction(bmi_outcomes_summary$bmi_category, bmi_outcomes_summary$drugclass))],
    TRUE ~ NA_real_
  ))


## Facet titles: just the outcome
outcome_labels <- c(
  mean_weight_change = "Weight change",
  mean_sbp_change = "SBP change",
  pct_discontinued = "Discontinuation at 3m",
  pct_dka_1y = "DKA within 1 year"
)

## Y axis labels for each outcome
outcome_y_labels <- c(
  mean_weight_change = "kg",
  mean_sbp_change = "mmHg",
  pct_discontinued = "%",
  pct_dka_1y = "%"
)


plot_bmi_outcomes <- wrap_plots(
  lapply(names(outcome_y_labels), function(outcome) {
    bmi_outcomes_long %>%
      filter(outcome == !!outcome) %>%
      ggplot(aes(x = bmi_category, y = value, fill = drugclass)) +
      geom_col(position = position_dodge2(width = 0.8, padding = 0), width = 0.7) +
      scale_fill_manual(values = drug_colours_github, name = NULL) +
      scale_x_discrete(expand = expansion(mult = c(0.2, 0.2))) +
      labs(
        x = NULL,
        y = outcome_y_labels[[outcome]],
        title = outcome_labels[[outcome]]
      ) +
      theme_minimal(base_size = 15) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        strip.text = element_text(size = 18),
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        plot.title = element_text(size = 18, hjust = 0.5, face = "bold")
      )
  }),
  ncol = 2, guides = "collect"
) + plot_layout(guides = 'collect', ncol = 2, nrow = 2) &
  theme(legend.position = 'bottom')

pdf("Outputs/05.bmi_subgroup_outcomes.pdf", width = 12, height = 7)
print(plot_bmi_outcomes)
dev.off()


## Point + error bar plot for means and 95% CI
bmi_outcomes_long <- bmi_outcomes_long %>%
  mutate(
    ci_low = case_when(
      outcome %in% c("pct_discontinued", "pct_dka_1y") ~ pmax(0, value - 1.96 * se),
      TRUE ~ value - 1.96 * se
    ),
    ci_high = value + 1.96 * se
  )

plot_bmi_outcomes_points <- wrap_plots(
  lapply(names(outcome_y_labels), function(outcome) {
    bmi_outcomes_long %>%
      filter(outcome == !!outcome) %>%
      ggplot(aes(x = bmi_category, y = value, color = drugclass, group = drugclass)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
      geom_point(position = position_dodge(width = 0.6), size = 2.5) +
      geom_errorbar(aes(ymin = ci_low, ymax = ci_high),
                    width = 0.2, position = position_dodge(width = 0.6), linewidth = 1) +
      scale_color_manual(values = drug_colours_github, name = NULL) +
      labs(
        x = NULL,
        y = outcome_y_labels[[outcome]],
        title = outcome_labels[[outcome]]
      ) +
      theme_minimal(base_size = 15) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 15),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 18),
        strip.text = element_text(size = 18),
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        plot.title = element_text(size = 18, hjust = 0.5, face = "bold")
      )
  }),
  ncol = 2, guides = "collect"
) + plot_layout(guides = 'collect', ncol = 2, nrow = 2) &
  theme(legend.position = 'bottom')

pdf("Outputs/05.bmi_subgroup_outcomes_points.pdf", width = 12, height = 7)
print(plot_bmi_outcomes_points)
dev.off()

