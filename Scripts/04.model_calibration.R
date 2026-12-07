# ============================================================================
# 04. Five-drug model validation and clinical utility
#
# Core analysis: applies the pre-fitted five-drug model to this cohort and tests
# whether following its recommendation improves outcomes.
#
# Requires: fivedrugmodel_5knot_share_20230823.Rdata (pre-fitted model)
#
# Overall flow:
#   1. Load the main cohort and multiply impute missing predictors (mean across
#      imputations).
#   2. Predict each individual's 12-month HbA1c for every drug class from the
#      model.
#   3. Identify each individual's model-recommended (optimal) drug and flag
#      whether the drug they received was concordant or discordant with it.
#   4. Assess model calibration: overall benefit (1:1 matched concordant vs
#      discordant) and all pairwise drug-class comparisons.
#   5. Summarise the distribution of recommended drugs (overall and by BMI) and
#      near-optimal drug combinations.
#   6. Compare outcomes between concordant and discordant initiations, including
#      the odds of reaching target HbA1c.
#
# Produces:
#   - Overall and pairwise calibration figures
#   - Distribution of the model-recommended (optimal) therapy (overall and by BMI)
#   - Concordant vs discordant outcome estimates (tables and figures), including
#     the odds ratio for reaching target HbA1c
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
cat("Initiations in cohort:", nrow(analysis_female45y_raw), "\n")
cat("Women in cohort:", length(unique(analysis_female45y_raw$patid)), "\n")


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

analysis_additional_outcomes <- analysis_female45y_raw %>%
  mutate(
    pated = paste(patid, dstartdate, drug_class, sep = "."),
    postweightfinal = ifelse(!is.na(postweight12m), postweight12m, postweight6m),
    postsbpfinal = ifelse(!is.na(postsbp12m), postsbp12m, postsbp6m),
    dka_within_1y = ifelse(!is.na(postdrug_first_dka) & as.numeric(difftime(postdrug_first_dka, dstartdate, units = "days")) <= 365, 1, 0),
    hypoglycaemia_within_1y = ifelse(!is.na(postdrug_first_hypoglycaemia) & as.numeric(difftime(postdrug_first_hypoglycaemia, dstartdate, units = "days")) <= 365, 1, 0)
  ) %>%
  select(pated, preweight, postweightfinal, presbp, postsbpfinal, stopdrug_3m_3mFU, dka_within_1y, hypoglycaemia_within_1y)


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

analysis_imputed <- analysis_dataset_complete %>%
  mutate(
    pred.SGLT2 = predict(m1.5.final, newdata = analysis_dataset_complete %>% mutate(drugclass = "SGLT2")),
    pred.GLP1 = predict(m1.5.final, newdata = analysis_dataset_complete %>% mutate(drugclass = "GLP1")),
    pred.DPP4 = predict(m1.5.final, newdata = analysis_dataset_complete %>% mutate(drugclass = "DPP4")),
    pred.SU = predict(m1.5.final, newdata = analysis_dataset_complete %>% mutate(drugclass = "SU")),
    pred.TZD = predict(m1.5.final, newdata = analysis_dataset_complete %>% mutate(drugclass = "TZD"))
  )



# Analysis of HbA1c #########################################

## Number of patients who achieved <58 mmol/mol at 6/12 months
cat("Achieved <58 mmol/mol at 6/12 months (among those with outcome HbA1c):\n")
analysis_imputed %>%
  filter(!is.na(posthba1cfinal)) %>%
  summarise(
    total_patients = n(),
    achieved_target = sum(posthba1cfinal < 58, na.rm = TRUE),
    percent_achieved = achieved_target / total_patients * 100,
    mean_time_to_achieve = mean(hba1cmonth[posthba1cfinal < 58], na.rm = TRUE),
    median_time_to_achieve = median(hba1cmonth[posthba1cfinal < 58], na.rm = TRUE)
  ) %>% t() %>% print()


analysis_primaryoutcome <- analysis_imputed %>%
  filter(!is.na(posthba1cfinal))

# number of patients
cat("Initiations with outcome HbA1c:", nrow(analysis_primaryoutcome), "\n")
cat("Women with outcome HbA1c:", length(unique(analysis_primaryoutcome %>% mutate(patid = sub("\\..*$", "", pated)) %>% select(patid) %>% unlist())), "\n")

# predictions from the model (already computed on analysis_imputed and carried
# through the !is.na(posthba1cfinal) filter above)




# Overall calibration #########################################

## Rank 1 ----

matched_rank1 <- cateval::match_benefit_pairs(
  data = analysis_primaryoutcome %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  drug_var = "drugclass",
  outcome_var = "posthba1cfinal",
  pred_cols = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
  matching_var = c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline"),
  match.exact = c("hba1c_group"),
  symmetric = FALSE,
  seed = 19840503
)

overall_benefit_calibration_rank1_summary <- cateval::benefit_citl_slope(matched_rank1$concordant)

overall_benefit_calibration_rank1 <- cateval::benefit_by_group(matched_rank1$concordant, cal_groups = 10)

overall_benefit_calibration_rank1_estimate_value <- cateval::benefit_overall(matched_rank1$concordant)

bind_rows(
  overall_benefit_calibration_rank1_estimate_value %>%
    transmute(metric = "overall_observed_benefit", estimate = observed, lower.ci, upper.ci, n),
  overall_benefit_calibration_rank1_summary
) %>% write.csv("Outputs/04.overall_benefit.csv", row.names = FALSE)



# Unified validation ########################################

unified_analysis_adj <- cateval::pairwise_calibration(
  data = analysis_primaryoutcome, 
  drug_var = "drugclass",
  drugs = c("SGLT2", "GLP1", "TZD", "SU", "DPP4"),
  prediction_vars = paste0("pred.", c("SGLT2", "GLP1", "TZD", "SU", "DPP4")),
  outcome_var = "posthba1cfinal",
  cal_groups = c(3, 5, 10),
  adjustment_var = c("t2dmduration", "prebmi", "prehba1c", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline")
)

# N per drug pair and number of calibration groups
write.csv(unified_analysis_adj, "Outputs/04.pairwise_n.csv", row.names = FALSE)



##############################################################################
# Plots from model outputs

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

## Overall calibration ----

plot_calibration_rank1 <- overall_benefit_calibration_rank1 %>%
  ggplot(aes(x = pred.benefit, y = obs.benefit, ymin = lower.ci, ymax = upper.ci)) +
  geom_vline(aes(xintercept = 0), colour = "black", linetype = "dashed") +
  geom_hline(aes(yintercept = 0), colour = "black", linetype = "dashed") +
  geom_abline(aes(intercept = 0, slope = 1), colour = "red") +
  geom_point() +
  geom_errorbar() +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
  scale_x_continuous(breaks = scales::breaks_width(2)) +
  scale_y_continuous(breaks = scales::breaks_width(2)) +
  coord_equal(
    xlim = range(c(overall_benefit_calibration_rank1$pred.benefit, overall_benefit_calibration_rank1$lower.ci, overall_benefit_calibration_rank1$upper.ci, 0), na.rm = TRUE) + c(-1, 1),
    ylim = range(c(overall_benefit_calibration_rank1$pred.benefit, overall_benefit_calibration_rank1$lower.ci, overall_benefit_calibration_rank1$upper.ci, 0), na.rm = TRUE) + c(-1, 1),
    expand = FALSE
  ) +
  theme_minimal() +
  labs(x = "Predicted HbA1c benefit (mmol/mol)", y = "Observed HbA1c benefit* (mmol/mol)", title = paste0("Overall benefit (", sum(overall_benefit_calibration_rank1$n), " matched pairs)"))

ggsave("Outputs/04.post_overall_calibration.pdf",
  plot_calibration_rank1 +
    theme(
      axis.title = element_text(size = 17),
      axis.text = element_text(size = 15),
      plot.margin = margin(16.5, 16.5, 5.5, 5.5, unit = "pt")
    ),
  width = 7,
  height = 7
)



## Pairwise calibration ----

drug_names <- c(
  "SGLT2" = "SGLT2i",
  "GLP1"= "GLP-1RA",
  "SU" = "SU",
  "DPP4" = "DPP4i",
  "TZD" = "TZD"
)

## Standard ----
plot_drugpairs <- unified_analysis_adj %>%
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
  labs(x = "Predicted HbA1c benefit (mmol/mol)", y = "Observed HbA1c benefit* (mmol/mol)")


ggsave("Outputs/04.drug_pair_standard.pdf",
  plot_drugpairs +
    theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 13),
      panel.spacing = unit(1, "lines"),
      strip.text = element_text(size = 13)
    ),
  width = 12,
  height = 5
)



## Plot combining overall and drug pairs ----
plot_combined <- patchwork::wrap_plots(
  patchwork::wrap_plots(
    patchwork::plot_spacer(),
    plot_calibration_rank1 +
    theme_classic() +
    theme(plot.title = element_blank(), axis.text = element_text(size = 16), axis.title = element_text(size = 16)) +
    labs(
      x = make_axis_label("Predicted HbA1c benefit (mmol/mol)"),
      y = make_axis_label("Observed HbA1c benefit (mmol/mol)")
    ),
    patchwork::plot_spacer(),
    ncol = 3,
    widths = c(0.5, 3, 0.5)
  ),
  patchwork::wrap_plots(
    patchwork::plot_spacer(),
    plot_drugpairs +
    theme(axis.title = element_text(size = 16)) +
    labs(
      x = make_axis_label("Predicted HbA1c benefit (mmol/mol)"),
      y = make_axis_label("Observed HbA1c benefit (mmol/mol)")
    ),
    patchwork::plot_spacer(),
    ncol = 3,
    widths = c(0.05, 1, 0.05)
  ),
  ncol = 1,
  heights = c(2.1, 2.6)
) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(size = 20, face = "bold")
  )

ggsave("Outputs/04.combined_calibration.pdf",
  plot_combined +
    theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 13),
      panel.spacing = unit(1, "lines"),
      strip.text = element_text(size = 13)
    ),
  width = 9,
  height = 10
)


ggsave("Outputs/04.figure_2.pdf",
  plot_combined +
    theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 13),
      panel.spacing = unit(1, "lines"),
      strip.text = element_text(size = 13)
    ),
  width = 9,
  height = 10
)



# Concordant vs discordant outcomes #########################################


## Find optimal drug ----

rank1_optimal <- analysis_primaryoutcome %>%
  cateval::get_best_drugs(
    rank = 1,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("rank1"))

## Optimal drug breakdown
rank1_optimal %>%
  count(pred.rank1_drug_name) %>%
  print()
#   pred.rank1_drug_name    n
# 1                 GLP1 5311
# 2                SGLT2 6996
# 3                   SU  277
# 4                  TZD  971

analysis_primaryoutcome %>%
  select(drugclass) %>%
  cbind(rank1_optimal %>% select(pred.rank1_drug_name)) %>%
  mutate(
    concordant = ifelse(drugclass == pred.rank1_drug_name, "Concordant", "Discordant")
  ) %>%
  select(concordant) %>%
  table()
# Concordant Discordant 
#       2322      11233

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
#  0.1713021  0.8286979

## Rank 1 optimal drug by BMI category ----

bmi_levels <- c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing")

rank1_drug_by_bmi <- analysis_primaryoutcome %>%
  select(pated) %>%
  cbind(rank1_optimal %>% select(pred.rank1_drug_name)) %>%
  # use the original (pre-imputation) prebmi so the Missing category is meaningful
  left_join(analysis_edited %>% select(pated, prebmi), by = "pated") %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30   ~ "BMI: <30 kg/m²",
      prebmi < 35   ~ "BMI: 30-<35 kg/m²",
      prebmi < 40   ~ "BMI: 35-<40 kg/m²",
      TRUE          ~ "BMI: >=40 kg/m²"
    )
  )

rank1_drug_by_bmi_table <- bind_rows(
  rank1_drug_by_bmi %>% mutate(bmi_category = "Overall"),
  rank1_drug_by_bmi
) %>%
  mutate(bmi_category = factor(bmi_category, levels = c("Overall", bmi_levels))) %>%
  count(bmi_category, pred.rank1_drug_name, name = "n") %>%
  pivot_wider(names_from = pred.rank1_drug_name, values_from = n, values_fill = 0) %>%
  arrange(bmi_category)

write.csv(rank1_drug_by_bmi_table, "Outputs/04.rank1_drug_by_bmi.csv", row.names = FALSE)


tolerance3_optimal <- analysis_primaryoutcome %>%
  cateval::get_best_drugs(
    tolerance = 3,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("within"))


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
  cateval::plot_optimal_drugs(groups = groups, subtitle = "Drug classes within 3 mmol/mol of the best predicted HbA1c response")

# render HbA1c with a subscript "1c" in the right-hand subplot title
plot_tol3_optimal[[2]] <- plot_tol3_optimal[[2]] +
  labs(title = expression("Predicted HbA"["1c"] * "-optimal drug classes"))

ggsave("Outputs/04.drug_combinations.pdf",
  plot_tol3_optimal &
    theme(
      plot.title = element_text(size = 18),
      plot.subtitle = element_text(size = 14),
      axis.text.x = element_text(size = 10)
    ),
  width = 14,
  height = 6
)

ggsave("Outputs/04.sfigure_6.pdf",
  plot_tol3_optimal &
    theme(
      plot.title = element_text(size = 18),
      plot.subtitle = element_text(size = 14),
      axis.text.x = element_text(size = 10)
    ),
  width = 14,
  height = 6
)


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


ggsave("Outputs/04.optimal_therapy_rank1.pdf",
  plot_best_drug_github &
    theme(
      axis.text.y = element_text(size = 18),
      legend.text = element_text(size = 10)
    ),
  width = 10,
  height = 3.5
)


## Outcomes ----

### Matched concordant/discordant patients ----
# Each outcome below is compared within its own matched cohort: concordant
# patients (received the model's HbA1c-recommended drug) matched 1:1 (with
# replacement) to a clinically similar discordant patient, via
# cateval::match_benefit_pairs(). The HbA1c outcome reuses matched_rank1
# (built earlier for the overall-benefit calibration, on the HbA1c-eligible
# population, matched on rank1_matching_var). Weight, SBP, discontinuation and
# DKA are matched separately, each restricted first to the population with that
# outcome's own data available (e.g. non-missing preweight & postweightfinal
# for weight), and matched on other_matching_var, which is rank1_matching_var
# without hba1cmonth (hba1cmonth is not imputed and is only observed for
# patients with an outcome HbA1c, so it would restrict these matches to them).
#
# match_benefit_pairs() only returns the matching covariates for the
# concordant (index) patient and no patient identifier, so `pated` is
# recovered for both patients of each pair via their row position in the same
# drop_na(matching_var) pipeline that match_benefit_pairs() runs internally
# (cateval_row_id_conc / _disc). Because matching is done with replacement,
# the same discordant patient can appear in more than one pair.

rank1_matching_var <- c("t2dmduration", "prebmi", "agetx", "prealt", "preegfr", "pretotalcholesterol", "prehdl", "hba1cmonth", "smoke", "imd5", "ncurrtx", "drugline")
other_matching_var <- setdiff(rank1_matching_var, "hba1cmonth")
rank1_pred_cols <- paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD"))

# Predictions for weight, SBP, discontinuation and DKA: initiations without an
# outcome HbA1c have no hba1cmonth, so predict at 12 months for them
analysis_imputed_secondary <- analysis_imputed %>%
  mutate(hba1cmonth = ifelse(is.na(hba1cmonth), 12, hba1cmonth))
for (drug in c("DPP4", "GLP1", "SGLT2", "SU", "TZD")) {
  analysis_imputed_secondary[[paste0("pred.", drug)]] <- predict(m1.5.final, newdata = analysis_imputed_secondary %>% mutate(drugclass = drug))
}
cat("Initiations with predictions at 12 months (no outcome HbA1c):", sum(is.na(analysis_imputed$hba1cmonth)), "
")

# Recover `pated` for both patients of every matched pair and reshape to one
# row per matched patient (long format).
attach_matched_patients <- function(matched_pairs, data, matching_var) {
  id_lookup <- data %>%
    tidyr::drop_na(all_of(matching_var)) %>%
    mutate(cateval_row_id = row_number()) %>%
    select(cateval_row_id, pated)

  bind_rows(
    matched_pairs %>%
      left_join(id_lookup, by = c("cateval_row_id_conc" = "cateval_row_id")) %>%
      transmute(pair_id = subclass, pated, drugclass = concordant_drug, concordant = "Concordant"),
    matched_pairs %>%
      left_join(id_lookup, by = c("cateval_row_id_disc" = "cateval_row_id")) %>%
      transmute(pair_id = subclass, pated, drugclass = discordant_drug, concordant = "Discordant")
  ) %>%
    mutate(concordant = factor(concordant, levels = c("Concordant", "Discordant")))
}

# Match on a given outcome's own eligible population (data already filtered to
# non-missing outcome_var) and return the long-format matched-patient table.
build_matched_outcome <- function(data, outcome_var) {
  matched <- cateval::match_benefit_pairs(
    data = data,
    drug_var = "drugclass",
    outcome_var = outcome_var,
    pred_cols = rank1_pred_cols,
    matching_var = other_matching_var,
    match.exact = c("hba1c_group"),
    symmetric = FALSE,
    seed = 19840503
  )
  attach_matched_patients(matched$concordant, data, other_matching_var)
}

matched_patients_rank1 <- attach_matched_patients(
  matched_rank1$concordant,
  analysis_primaryoutcome %>% mutate(hba1c_group = ntile(prehba1c, 20)),
  rank1_matching_var
) %>%
  left_join(analysis_primaryoutcome %>% select(pated, prehba1c, posthba1cfinal), by = "pated") %>%
  left_join(analysis_additional_outcomes, by = "pated")

## HbA1c change by concordance (lm model adjusted by baseline, matched sample)
analysis_edited_hba1c <- matched_patients_rank1 %>%
  filter(!is.na(prehba1c) & !is.na(posthba1cfinal))

lm_hba1c_change <- lm(posthba1cfinal ~ prehba1c + concordant, data = analysis_edited_hba1c)

ref_prehba1c <- mean(model.frame(lm_hba1c_change)$prehba1c, na.rm = TRUE)
concordance_levels <- unique(analysis_edited_hba1c$concordant)
prediction_grid_hba1c <- data.frame(
  prehba1c = ref_prehba1c,
  concordant = factor(concordance_levels, levels = concordance_levels)
)

hba1c_change_pred <- predict(lm_hba1c_change, newdata = prediction_grid_hba1c, interval = "confidence")

hba1c_change_results <- prediction_grid_hba1c %>%
  mutate(
    response = hba1c_change_pred[, "fit"] - ref_prehba1c,
    ci_low = hba1c_change_pred[, "lwr"] - ref_prehba1c,
    ci_high = hba1c_change_pred[, "upr"] - ref_prehba1c
  ) %>%
  select(concordant, response, ci_low, ci_high)

## HbA1c change (%) by concordance
hba1c_change_percent_results <- hba1c_change_results %>%
  mutate(
    response = response / 10.929,
    ci_low   = ci_low / 10.929,
    ci_high  = ci_high / 10.929
  )


## Target HbA1c < 7% by concordance (logistic regression adjusted by baseline, matched sample)
analysis_edited_target <- matched_patients_rank1 %>%
  mutate(target_hba1c = ifelse(posthba1cfinal < 53, 1, 0)) %>%
  filter(!is.na(prehba1c) & !is.na(posthba1cfinal))

glm_target_hba1c <- glm(target_hba1c ~ prehba1c + concordant, data = analysis_edited_target, family = binomial)

# information on odds for concordant therapy
glm_target_hba1c_swapped <- glm(target_hba1c ~ prehba1c + concordant, data = analysis_edited_target %>% mutate(concordant = factor(concordant, levels = c("Discordant", "Concordant"))), family = binomial)

print(exp(cbind(OR = coef(glm_target_hba1c_swapped), confint(glm_target_hba1c_swapped))))

# crude OR (no baseline HbA1c), concordant vs discordant
glm_target_hba1c_crude <- glm(target_hba1c ~ concordant, data = analysis_edited_target %>% mutate(concordant = factor(concordant, levels = c("Discordant", "Concordant"))), family = binomial)

target_or <- bind_rows(
  exp(cbind(OR = coef(glm_target_hba1c_swapped), confint(glm_target_hba1c_swapped)))["concordantConcordant", , drop = FALSE] %>%
    as.data.frame() %>% mutate(model = "Adjusted for baseline HbA1c"),
  exp(cbind(OR = coef(glm_target_hba1c_crude), confint(glm_target_hba1c_crude)))["concordantConcordant", , drop = FALSE] %>%
    as.data.frame() %>% mutate(model = "Crude")
) %>%
  transmute(model, comparison = "Concordant vs discordant", OR, ci_low = `2.5 %`, ci_high = `97.5 %`,
            n = nrow(analysis_edited_target))
write.csv(target_or, "Outputs/04.target_or.csv", row.names = FALSE)


ref_prehba1c_target <- mean(model.frame(glm_target_hba1c)$prehba1c, na.rm = TRUE)
concordance_levels <- unique(analysis_edited_target$concordant)
prediction_grid_target <- data.frame(
  prehba1c = ref_prehba1c_target,
  concordant = factor(concordance_levels, levels = concordance_levels)
)

target_hba1c_pred <- predict(glm_target_hba1c, newdata = prediction_grid_target, type = "link", se.fit = TRUE)

target_hba1c_results <- prediction_grid_target %>%
  mutate(
    response = plogis(target_hba1c_pred$fit),
    ci_low = plogis(target_hba1c_pred$fit - 1.96 * target_hba1c_pred$se.fit),
    ci_high = plogis(target_hba1c_pred$fit + 1.96 * target_hba1c_pred$se.fit)
  ) %>%
  select(concordant, response, ci_low, ci_high)

## Weight change by concordance (lm model adjusted by baseline, matched sample)
# Matched separately from HbA1c: population restricted to patients with a
# recorded weight change before matching.
matched_patients_weight <- build_matched_outcome(
  analysis_imputed_secondary %>%
    left_join(analysis_additional_outcomes, by = "pated") %>%
    filter(!is.na(preweight) & !is.na(postweightfinal)) %>%
    mutate(hba1c_group = ntile(prehba1c, 20)),
  outcome_var = "postweightfinal"
) %>%
  left_join(analysis_additional_outcomes, by = "pated")

analysis_edited_weight <- matched_patients_weight %>%
  filter(!is.na(preweight) & !is.na(postweightfinal))

lm_weight_change <- lm(postweightfinal ~ preweight + concordant, data = analysis_edited_weight)

ref_preweight <- mean(model.frame(lm_weight_change)$preweight, na.rm = TRUE)
concordance_levels <- unique(analysis_edited_weight$concordant)
prediction_grid_weight <- data.frame(
  preweight = ref_preweight,
  concordant = factor(concordance_levels, levels = concordance_levels)
)

weight_change_pred <- predict(lm_weight_change, newdata = prediction_grid_weight, interval = "confidence")

weight_change_results <- prediction_grid_weight %>%
  mutate(
    response = weight_change_pred[, "fit"] - ref_preweight,
    ci_low = weight_change_pred[, "lwr"] - ref_preweight,
    ci_high = weight_change_pred[, "upr"] - ref_preweight
  ) %>%
  select(concordant, response, ci_low, ci_high)

## SBP change by concordance (lm model adjusted by baseline, matched sample)
# Matched separately from HbA1c: population restricted to patients with a
# recorded SBP change before matching.
matched_patients_sbp <- build_matched_outcome(
  analysis_imputed_secondary %>%
    left_join(analysis_additional_outcomes, by = "pated") %>%
    filter(!is.na(presbp) & !is.na(postsbpfinal)) %>%
    mutate(hba1c_group = ntile(prehba1c, 20)),
  outcome_var = "postsbpfinal"
) %>%
  left_join(analysis_additional_outcomes, by = "pated")

analysis_edited_sbp <- matched_patients_sbp %>%
  filter(!is.na(presbp) & !is.na(postsbpfinal))

lm_sbp_change <- lm(postsbpfinal ~ presbp + concordant, data = analysis_edited_sbp)

ref_presbp <- mean(model.frame(lm_sbp_change)$presbp, na.rm = TRUE)
concordance_levels <- unique(analysis_edited_sbp$concordant)
prediction_grid_sbp <- data.frame(
  presbp = ref_presbp,
  concordant = factor(concordance_levels, levels = concordance_levels)
)

sbp_change_pred <- predict(lm_sbp_change, newdata = prediction_grid_sbp, interval = "confidence")

sbp_change_results <- prediction_grid_sbp %>%
  mutate(
    response = sbp_change_pred[, "fit"] - ref_presbp,
    ci_low = sbp_change_pred[, "lwr"] - ref_presbp,
    ci_high = sbp_change_pred[, "upr"] - ref_presbp
  ) %>%
  select(concordant, response, ci_low, ci_high)

## Discontinuation by concordance (logistic regression unadjusted, matched sample)
# Matched separately from HbA1c: population restricted to patients with
# recorded 3-month discontinuation status before matching.
matched_patients_discontinuation <- build_matched_outcome(
  analysis_imputed_secondary %>%
    left_join(analysis_additional_outcomes, by = "pated") %>%
    filter(!is.na(stopdrug_3m_3mFU)) %>%
    mutate(hba1c_group = ntile(prehba1c, 20)),
  outcome_var = "stopdrug_3m_3mFU"
) %>%
  left_join(analysis_additional_outcomes, by = "pated")

analysis_edited_discontinuation <- matched_patients_discontinuation %>%
  filter(!is.na(stopdrug_3m_3mFU))

glm_discontinuation <- glm(stopdrug_3m_3mFU ~ concordant, data = analysis_edited_discontinuation, family = binomial)

concordance_levels <- unique(analysis_edited_discontinuation$concordant)
prediction_grid_discontinuation <- data.frame(
  concordant = factor(concordance_levels, levels = concordance_levels)
)

discontinuation_pred <- predict(glm_discontinuation, newdata = prediction_grid_discontinuation, type = "link", se.fit = TRUE)

discontinuation_results <- prediction_grid_discontinuation %>%
  mutate(
    response = plogis(discontinuation_pred$fit),
    ci_low = plogis(discontinuation_pred$fit - 1.96 * discontinuation_pred$se.fit),
    ci_high = plogis(discontinuation_pred$fit + 1.96 * discontinuation_pred$se.fit)
  ) %>%
  select(concordant, response, ci_low, ci_high)

## DKA by concordance (logistic regression unadjusted, matched sample)
# Matched separately from HbA1c: population restricted to patients with
# recorded 1-year DKA status before matching.
matched_patients_dka <- build_matched_outcome(
  analysis_imputed_secondary %>%
    left_join(analysis_additional_outcomes, by = "pated") %>%
    filter(!is.na(dka_within_1y)) %>%
    mutate(hba1c_group = ntile(prehba1c, 20)),
  outcome_var = "dka_within_1y"
) %>%
  left_join(analysis_additional_outcomes, by = "pated")

analysis_edited_dka <- matched_patients_dka %>%
  filter(!is.na(dka_within_1y))

glm_dka <- glm(dka_within_1y ~ concordant, data = analysis_edited_dka, family = binomial)

concordance_levels <- unique(analysis_edited_dka$concordant)
prediction_grid_dka <- data.frame(
  concordant = factor(concordance_levels, levels = concordance_levels)
)

dka_pred <- predict(glm_dka, newdata = prediction_grid_dka, type = "link", se.fit = TRUE)

dka_results <- prediction_grid_dka %>%
  mutate(
    response = plogis(dka_pred$fit),
    ci_low = plogis(dka_pred$fit - 1.96 * dka_pred$se.fit),
    ci_high = plogis(dka_pred$fit + 1.96 * dka_pred$se.fit)
  ) %>%
  select(concordant, response, ci_low, ci_high)

### Table of values

n_hba1c <- model.frame(lm_hba1c_change) %>%
  count(concordant, name = "n") %>%
  mutate(events = NA_real_)

n_hba1c_percent <- n_hba1c

n_target_hba1c <- analysis_edited_target %>%
  group_by(concordant) %>%
  summarise(
    n = n(),
    events = sum(target_hba1c, na.rm = TRUE),
    .groups = "drop"
  )

n_weight <- model.frame(lm_weight_change) %>%
  count(concordant, name = "n") %>%
  mutate(events = NA_real_)

n_sbp <- model.frame(lm_sbp_change) %>%
  count(concordant, name = "n") %>%
  mutate(events = NA_real_)

n_discontinuation <- analysis_edited_discontinuation %>%
  group_by(concordant) %>%
  summarise(
    n = n(),
    events = sum(stopdrug_3m_3mFU, na.rm = TRUE),
    .groups = "drop"
  )

n_dka <- analysis_edited_dka %>%
  group_by(concordant) %>%
  summarise(
    n = n(),
    events = sum(dka_within_1y, na.rm = TRUE),
    .groups = "drop"
  )

build_outcome_section <- function(outcome_name, results_df, n_df) {
  results_df %>%
    left_join(n_df, by = "concordant") %>%
    mutate(
      event_n = events,
      mean_value = response
    ) %>%
    select(concordant, n, event_n, mean_value, ci_low, ci_high) %>%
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
    select(outcome, statistic, concordant, value) %>%
    pivot_wider(names_from = concordant, values_from = value)
}

outcomes_table <- bind_rows(
  build_outcome_section("HbA1c change (mmol/mol)", hba1c_change_results, n_hba1c),
  build_outcome_section("HbA1c change (%)", hba1c_change_percent_results, n_hba1c_percent),
  build_outcome_section("Target HbA1c <53 mmol/mol", target_hba1c_results, n_target_hba1c),
  # crude proportions (events / N, no adjustment)
  build_outcome_section("Target HbA1c <53 mmol/mol (crude)",
                        n_target_hba1c %>% transmute(concordant, response = events / n, ci_low = NA_real_, ci_high = NA_real_),
                        n_target_hba1c),
  build_outcome_section("Weight change", weight_change_results, n_weight),
  build_outcome_section("SBP change", sbp_change_results, n_sbp),
  build_outcome_section("Discontinuation", discontinuation_results, n_discontinuation),
  build_outcome_section("DKA", dka_results, n_dka)
)


### Save table
write.csv(outcomes_table, "Outputs/04.outcomes_by_concordance.csv", row.names = FALSE)

### Concordance counts
# before matching (initiations with outcome HbA1c) and optimal-drug (rank 1) counts
concordance_counts <- bind_rows(
  tibble(drugclass = analysis_primaryoutcome$drugclass, optimal = rank1_optimal$pred.rank1_drug_name) %>%
    mutate(category = ifelse(drugclass == optimal, "Concordant before matching", "Discordant before matching")) %>%
    count(category, name = "n") %>%
    mutate(analysis = "Before matching", measure = category, pct = n / sum(n) * 100),
  rank1_optimal %>%
    count(pred.rank1_drug_name, name = "n") %>%
    mutate(analysis = "Optimal drug (rank 1)", measure = pred.rank1_drug_name, pct = n / sum(n) * 100)
) %>%
  select(analysis, measure, n, pct)

# matching is with replacement: pairs and distinct initiations per matched outcome
matched_counts <- function(analysis_name, matched_patients) {
  tibble(
    analysis = analysis_name,
    measure = c("Matched pairs", "Distinct concordant initiations", "Distinct discordant initiations"),
    n = c(sum(matched_patients$concordant == "Concordant"),
          n_distinct(matched_patients$pated[matched_patients$concordant == "Concordant"]),
          n_distinct(matched_patients$pated[matched_patients$concordant == "Discordant"])),
    pct = NA_real_
  )
}

bind_rows(
  concordance_counts,
  matched_counts("HbA1c", matched_patients_rank1),
  matched_counts("Weight", matched_patients_weight),
  matched_counts("SBP", matched_patients_sbp),
  matched_counts("Discontinuation", matched_patients_discontinuation),
  matched_counts("DKA", matched_patients_dka)
) %>% write.csv("Outputs/04.concordance_counts.csv", row.names = FALSE)

## Plot of outcomes by drug class
concordance_colours <- c(
  "Concordant" = "#009E73",
  "Discordant" = "#7F7F7F"
)

plot_outcome <- function(df, title, y_label, as_percent = FALSE, sec_percent = FALSE) {
  plot_df <- df %>%
    mutate(
      concordant = factor(concordant, levels = c("Concordant", "Discordant")),
      response_plot = if (as_percent) response * 100 else response,
      ci_low_plot = if (as_percent) ci_low * 100 else ci_low,
      ci_high_plot = if (as_percent) ci_high * 100 else ci_high
    )

  y_scale <- if (sec_percent) {
    # add a second axis in % alongside the mmol/mol axis (change: mmol/mol / 10.929)
    scale_y_continuous(
      sec.axis = sec_axis(~ . / 10.929, name = make_axis_label("HbA1c response (%)"))
    )
  } else {
    NULL
  }

  ggplot(plot_df, aes(x = concordant, y = response_plot, fill = concordant)) +
    geom_col(width = 0.7, color = "black", size = 0.1) +
    geom_errorbar(aes(ymin = ci_low_plot, ymax = ci_high_plot), width = 0.3, linewidth = 0.7) +
    scale_fill_manual(values = concordance_colours, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    y_scale +
    labs(
      x = NULL,
      y = make_axis_label(paste0(title, " (", y_label, ")"))
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom",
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
  as_percent = TRUE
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

combined_outcomes_plot <- (
  plot_hba1c + plot_target
) / (
  plot_weight + plot_sbp
) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    # nudge tags left, away from the axis titles (decrease x to move further left)
    plot.tag = element_text(size = 20, face = "bold", hjust = 0, vjust = 1),
    plot.tag.position = c(-0.12, 1.1)
  )

ggsave("Outputs/04.outcomes_by_concordance.pdf",
  combined_outcomes_plot &
    theme(
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 11),
      legend.text = element_text(size = 15),
      legend.key.size = unit(1.2, "lines"),
      panel.spacing = unit(1, "lines"),
      plot.margin = margin(16.5, 16.5, 16.5, 16.5, unit = "pt")
    ),
  width = 6,
  height = 8
)

ggsave("Outputs/04.figure_3.pdf",
  combined_outcomes_plot &
    theme(
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 11),
      legend.text = element_text(size = 15),
      legend.key.size = unit(1.2, "lines"),
      panel.spacing = unit(1, "lines"),
      plot.margin = margin(16.5, 16.5, 16.5, 16.5, unit = "pt")
    ),
  width = 6,
  height = 8
)


# Outcomes by concordance - target HbA1c <64 mmol/mol (8%) #########################################
# Same figure as 04.outcomes_by_concordance.pdf, but the target panel uses an 8% (<64 mmol/mol)
# threshold instead of 7% (<53 mmol/mol). The HbA1c response / weight / SBP panels are unchanged.

## Target HbA1c < 8% (<64 mmol/mol) by concordance (logistic regression adjusted by baseline, matched sample)
analysis_edited_target_8 <- matched_patients_rank1 %>%
  mutate(target_hba1c = ifelse(posthba1cfinal < 64, 1, 0)) %>%
  filter(!is.na(prehba1c) & !is.na(posthba1cfinal))

glm_target_hba1c_8 <- glm(target_hba1c ~ prehba1c + concordant, data = analysis_edited_target_8, family = binomial)

ref_prehba1c_target_8 <- mean(model.frame(glm_target_hba1c_8)$prehba1c, na.rm = TRUE)
concordance_levels_8 <- unique(analysis_edited_target_8$concordant)
prediction_grid_target_8 <- data.frame(
  prehba1c = ref_prehba1c_target_8,
  concordant = factor(concordance_levels_8, levels = concordance_levels_8)
)

target_hba1c_pred_8 <- predict(glm_target_hba1c_8, newdata = prediction_grid_target_8, type = "link", se.fit = TRUE)

target_hba1c_results_8 <- prediction_grid_target_8 %>%
  mutate(
    response = plogis(target_hba1c_pred_8$fit),
    ci_low = plogis(target_hba1c_pred_8$fit - 1.96 * target_hba1c_pred_8$se.fit),
    ci_high = plogis(target_hba1c_pred_8$fit + 1.96 * target_hba1c_pred_8$se.fit)
  ) %>%
  select(concordant, response, ci_low, ci_high)

plot_target_8 <- plot_outcome(
  target_hba1c_results_8,
  title = "Target HbA1c <64 mmol/mol",
  y_label = "%",
  as_percent = TRUE
)

combined_outcomes_plot_8 <- (
  plot_hba1c + plot_target_8
) / (
  plot_weight + plot_sbp
) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    # nudge tags left, away from the axis titles (decrease x to move further left)
    plot.tag = element_text(size = 20, face = "bold", hjust = 0, vjust = 1),
    plot.tag.position = c(-0.12, 1.1)
  )

ggsave("Outputs/04.outcomes_by_concordance_target8.pdf",
  combined_outcomes_plot_8 &
    theme(
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 11),
      legend.text = element_text(size = 15),
      legend.key.size = unit(1.2, "lines"),
      panel.spacing = unit(1, "lines"),
      plot.margin = margin(16.5, 16.5, 16.5, 16.5, unit = "pt")
    ),
  width = 6,
  height = 8
)
