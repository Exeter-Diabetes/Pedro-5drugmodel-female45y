
# Initial set-up ###########################################

# load libraries
library(tidyverse)
library(aurum)
library(rms)
# remotes::install_github("PM-Cardoso/cateval")
library(cateval)
library(viridis)
library(patchwork)


# set up aurum
cprd = CPRDData$new(cprdEnv = "diabetes-jun2024", cprdConf = "~/.aurum.yaml")
analysis = cprd$analysis("pedro_mm")

## functions ----
is.integer64 <- function(x){
  class(x)=="integer64"
}


source("Scripts/02.impute_missingness.R")
source("Scripts/03.model_predictions.R")


# load model
load("fivedrugmodel_5knot_share_20230823.Rdata")


# set up dataset
analysis_female40y_raw <- analysis_female40y_raw %>%
  analysis$cached("analysis_female40y") %>%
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

analysis_female40y <- analysis_female40y_raw %>%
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
  filter(INS != 1) %>%
  filter(sex == "Female") %>%
  filter(agetx <= 40) %>%
  filter(!(drug_substance %in% c("Low-dose semaglutide", "Oral semaglutide", "Semaglutide, dose unclear")))



# Missing data imputation ######################################

### By mice
analysis_female40y_mice_imputation <- imputation_methods(data = analysis_female40y,
                                                         method = "mice", 
                                                         mice.m = 20, 
                                                         mice.maxit = 10,
                                                         mice.ignore.vars = c("pated", "drug_substance", "drugclass", "hba1cmonth", "posthba1cfinal"))




# Predictions from datasets #########################################

### Imputation by mice
analysis_female40y_prediction_mice <- predict_5drugmodel(analysis_female40y_mice_imputation,
                                                         model = m1.5.final,
                                                         drug_var = "drugclass",
                                                         drugs = c("DPP4", "GLP1", "SGLT2", "SU", "TZD"))


### merge impute columns into main dataset
analysis_female40y <- analysis_female40y %>%
  select(-c("prebmi", "preegfr", "pretotalcholesterol", "prehdl", "prealt")) %>%
  cbind(
    analysis_female40y_prediction_mice %>%
      select(contains("mice_impute")) %>%
      rename_with(~ str_replace(., "_mice_impute", "")),
    analysis_female40y_prediction_mice %>%
      select(contains("pred.mice")) %>%
      rename_with(~ str_replace(., "pred\\.mice\\.", "pred."))
  )



# Find optimal drug ----

rank1_optimal <- analysis_female40y %>%
  cateval::get_best_drugs(
    rank = 1,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("rank1"))

tolerance3_optimal <- analysis_female40y %>%
  cateval::get_best_drugs(
    tolerance = 3,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("within"))




# Overall calibration #########################################

## Rank 1 ----

overall_benefit_calibration_rank1_summary <- cateval::compute_overall_benefit_performance(
  data = analysis_female40y %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("sex", "hba1c_group")
)

overall_benefit_calibration_rank1 <- cateval::compute_overall_benefit(
  data = analysis_female40y %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  cal_groups = 10,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("sex", "hba1c_group")
)


## Tolerance 3 mmol/mol ----


overall_benefit_calibration_tolerance_summary <- cateval::compute_overall_benefit_performance(
  data = analysis_female40y %>% mutate(hba1c_group = ntile(prehba1c, 10)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  conc_tolerance = 3,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("sex", "hba1c_group")
)

overall_benefit_calibration_tolerance3 <- cateval::compute_overall_benefit(
  data = analysis_female40y %>% mutate(hba1c_group = ntile(prehba1c, 10)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  conc_tolerance = 3,
  cal_groups = 10,
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("sex", "hba1c_group")
)




# Unified validation ########################################

unified_analysis_adj <- cateval::unified_validation(
  data = analysis_female40y, 
  drug_var = "drugclass",
  drugs = c("SGLT2", "GLP1", "TZD", "SU", "DPP4"),
  prediction_vars = paste0("pred.", c("SGLT2", "GLP1", "TZD", "SU", "DPP4")),
  outcome_var = "posthba1cfinal",
  cal_groups = c(3, 5, 10),
  adjustment_var = c("t2dmduration", "prebmi", "prehba1c", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "sex", "smoke", "imd5", "ncurrtx", "drugline")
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

pdf("Outputs/05.drug_combinations.pdf", width = 14, height = 6)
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




pdf("Outputs/05.optimal_therapy_rank1.pdf", width = 10, height = 3.5)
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

pdf("Outputs/05.post_overall_calibration.pdf", width = 7, height = 5)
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


pdf("Outputs/05.drug_pair_standard.pdf", width = 12, height = 5)
plot_drugpairs +
  theme(
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.spacing = unit(1, "lines"),
    strip.text = element_text(size = 13)
  )
dev.off()



