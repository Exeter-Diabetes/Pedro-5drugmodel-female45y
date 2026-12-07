# ============================================================================
# 02. Overall treatment outcomes by drug class
#
# Describes the cohort and compares observed 12-month outcomes across the five
# drug classes.
#
# Overall flow:
#   1. Load the main cohort and derive analysis variables (baseline and outcome
#      HbA1c, follow-up time, covariates).
#   2. Build a baseline characteristics table stratified by drug class.
#   3. Estimate each outcome by drug class:
#        - HbA1c change and target attainment (<53 mmol/mol), adjusted for
#          baseline HbA1c (linear / logistic regression);
#        - weight and systolic blood pressure change (baseline-adjusted);
#        - 3-month discontinuation and 1-year DKA (observed event rates).
#   4. Plot the outcomes as a multi-panel figure.
#
# Produces:
#   - Baseline characteristics table by drug class
#   - Table of outcome estimates by drug class
#   - Multi-panel figure of outcomes by drug class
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
cat("Initiations in cohort:", nrow(analysis_female45y_raw), "
")
cat("Women in cohort:", length(unique(analysis_female45y_raw$patid)), "
")

# cohort counts (all and with outcome HbA1c, overall and by drug class)
cohort_counts <- analysis_female45y_raw %>%
  mutate(has_outcome_hba1c = !is.na(ifelse(is.na(posthba1c12m), posthba1c6m, posthba1c12m))) %>%
  {bind_rows(
    mutate(., subset = "Full cohort"),
    filter(., has_outcome_hba1c) %>% mutate(subset = "With outcome HbA1c")
  )} %>%
  {bind_rows(
    group_by(., subset) %>% summarise(drug_class = "All", initiations = n(), women = n_distinct(patid), .groups = "drop"),
    group_by(., subset, drug_class) %>% summarise(initiations = n(), women = n_distinct(patid), .groups = "drop")
  )}
write.csv(cohort_counts, "Outputs/02.cohort_counts.csv", row.names = FALSE)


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


# Characteristics table by drug class (pre-imputation) #########################################
analysis_edited_drugclass <- analysis_edited %>%
  mutate(
    observed_response = posthba1cfinal - prehba1c,
    prehba1c_pct = (prehba1c / 10.929) + 2.15,
    posthba1cfinal_pct = (posthba1cfinal / 10.929) + 2.15,
    observed_response_pct = observed_response / 10.929,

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

drugclass_table <- CreateTableOne(
  vars = drugclass_vars,
  strata = "drugclass",
  data = analysis_edited_drugclass,
  factorVars = c("ethnicity", "imd5", "smoke", "drugline", "ncurrtx", 
                 "missing_agetx", "missing_t2dmduration", "missing_prehba1c", 
                 "missing_prebmi", "missing_preegfr", "missing_pretotalcholesterol", 
                 "missing_prehdl", "missing_prealt", "missing_posthba1cfinal"),
  includeNA = TRUE,
  test = FALSE,
  addOverall = TRUE
)

## Export table
drugclass_table_df <- print(
  drugclass_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE
)
write.csv(drugclass_table_df, "Outputs/02.secondary_analysis.csv", row.names = TRUE)

## Same table restricted to initiations with outcome HbA1c
analysed_table <- CreateTableOne(
  vars = drugclass_vars,
  strata = "drugclass",
  data = analysis_edited_drugclass %>% filter(!is.na(posthba1cfinal)),
  factorVars = c("ethnicity", "imd5", "smoke", "drugline", "ncurrtx", 
                 "missing_agetx", "missing_t2dmduration", "missing_prehba1c", 
                 "missing_prebmi", "missing_preegfr", "missing_pretotalcholesterol", 
                 "missing_prehdl", "missing_prealt", "missing_posthba1cfinal"),
  includeNA = TRUE,
  test = FALSE,
  addOverall = TRUE
)
analysed_table_df <- print(
  analysed_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE
)
write.csv(analysed_table_df, "Outputs/02.table1_analysed.csv", row.names = TRUE)

# Outcomes overall by drug class (pre-imputation) #########################################

## HbA1c change by drug class (lm model adjusted by baseline)
analysis_edited_hba1c <- analysis_edited %>%
  filter(!is.na(prehba1c) & !is.na(posthba1cfinal))

lm_hba1c_change <- lm(posthba1cfinal ~ prehba1c + drugclass, data = analysis_edited_hba1c)

ref_prehba1c <- mean(model.frame(lm_hba1c_change)$prehba1c, na.rm = TRUE)
drug_levels <- unique(analysis_edited_hba1c$drugclass)
prediction_grid_hba1c <- data.frame(
  prehba1c = ref_prehba1c,
  drugclass = factor(drug_levels, levels = drug_levels)
)

hba1c_change_pred <- predict(lm_hba1c_change, newdata = prediction_grid_hba1c, interval = "confidence")

hba1c_change_results <- prediction_grid_hba1c %>%
  mutate(
    response = hba1c_change_pred[, "fit"] - ref_prehba1c,
    ci_low = hba1c_change_pred[, "lwr"] - ref_prehba1c,
    ci_high = hba1c_change_pred[, "upr"] - ref_prehba1c
  ) %>%
  select(drugclass, response, ci_low, ci_high)

hba1c_change_results_pct <- hba1c_change_results %>%
  mutate(
    response = response / 10.929,
    ci_low = ci_low / 10.929,
    ci_high = ci_high / 10.929
  )

## Target HbA1c < 7% by drug class (logistic regression adjusted by baseline)
analysis_edited_target <- analysis_edited_hba1c %>%
  filter(!is.na(prehba1c) & !is.na(posthba1cfinal)) %>%
  mutate(target_hba1c = ifelse(posthba1cfinal < 53, 1, 0))

glm_target_hba1c <- glm(target_hba1c ~ prehba1c + drugclass, data = analysis_edited_target, family = binomial)

ref_prehba1c_target <- mean(model.frame(glm_target_hba1c)$prehba1c, na.rm = TRUE)
prediction_grid_target <- data.frame(
  prehba1c = ref_prehba1c_target,
  drugclass = factor(drug_levels, levels = drug_levels)
)

target_hba1c_pred <- predict(glm_target_hba1c, newdata = prediction_grid_target, type = "link", se.fit = TRUE)

target_hba1c_results <- prediction_grid_target %>%
  mutate(
    response = plogis(target_hba1c_pred$fit),
    ci_low = plogis(target_hba1c_pred$fit - 1.96 * target_hba1c_pred$se.fit),
    ci_high = plogis(target_hba1c_pred$fit + 1.96 * target_hba1c_pred$se.fit)
  ) %>%
  select(drugclass, response, ci_low, ci_high)

## Weight change by drug class (lm model adjusted by baseline)
analysis_edited_weight <- analysis_additional_outcomes %>%
  left_join(analysis_edited, by = "pated") %>%
  filter(!is.na(preweight) & !is.na(postweightfinal))

lm_weight_change <- lm(postweightfinal ~ preweight + drugclass, data = analysis_edited_weight)

ref_preweight <- mean(model.frame(lm_weight_change)$preweight, na.rm = TRUE)
prediction_grid_weight <- data.frame(
  preweight = ref_preweight,
  drugclass = factor(drug_levels, levels = drug_levels)
)

weight_change_pred <- predict(lm_weight_change, newdata = prediction_grid_weight, interval = "confidence")

weight_change_results <- prediction_grid_weight %>%
  mutate(
    response = weight_change_pred[, "fit"] - ref_preweight,
    ci_low = weight_change_pred[, "lwr"] - ref_preweight,
    ci_high = weight_change_pred[, "upr"] - ref_preweight
  ) %>%
  select(drugclass, response, ci_low, ci_high)

## SBP change by drug class (lm model adjusted by baseline)
analysis_edited_sbp <- analysis_additional_outcomes %>%
  left_join(analysis_edited, by = "pated") %>%
  filter(!is.na(presbp) & !is.na(postsbpfinal))

lm_sbp_change <- lm(postsbpfinal ~ presbp + drugclass, data = analysis_edited_sbp)

ref_presbp <- mean(model.frame(lm_sbp_change)$presbp, na.rm = TRUE)
prediction_grid_sbp <- data.frame(
  presbp = ref_presbp,
  drugclass = factor(drug_levels, levels = drug_levels)
)

sbp_change_pred <- predict(lm_sbp_change, newdata = prediction_grid_sbp, interval = "confidence")

sbp_change_results <- prediction_grid_sbp %>%
  mutate(
    response = sbp_change_pred[, "fit"] - ref_presbp,
    ci_low = sbp_change_pred[, "lwr"] - ref_presbp,
    ci_high = sbp_change_pred[, "upr"] - ref_presbp
  ) %>%
  select(drugclass, response, ci_low, ci_high)

## Discontinuation by drug class (logistic regression unadjusted)
analysis_edited_discontinuation <- analysis_additional_outcomes %>%
  left_join(analysis_edited, by = "pated") %>%
  filter(!is.na(stopdrug_3m_3mFU))

discontinuation_results <- analysis_edited_discontinuation %>%
  group_by(drugclass) %>%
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
  select(drugclass, response, ci_low, ci_high)

## DKA by drug class (logistic regression unadjusted)
analysis_edited_dka <- analysis_additional_outcomes %>%
  left_join(analysis_edited, by = "pated") %>%
  filter(!is.na(dka_within_1y))

dka_results <- analysis_edited_dka %>%
  group_by(drugclass) %>%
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
  select(drugclass, response, ci_low, ci_high)

## Table of values

### Per-outcome N by drug class (matching rows used in each analysis)
n_hba1c <- model.frame(lm_hba1c_change) %>%
  count(drugclass, name = "n") %>%
  mutate(events = NA_real_)

n_target_hba1c <- analysis_edited_target %>%
  group_by(drugclass) %>%
  summarise(
    n = n(),
    events = sum(target_hba1c, na.rm = TRUE),
    .groups = "drop"
  )

n_weight <- model.frame(lm_weight_change) %>%
  count(drugclass, name = "n") %>%
  mutate(events = NA_real_)

n_sbp <- model.frame(lm_sbp_change) %>%
  count(drugclass, name = "n") %>%
  mutate(events = NA_real_)

n_discontinuation <- analysis_edited_discontinuation %>%
  group_by(drugclass) %>%
  summarise(
    n = n(),
    events = sum(stopdrug_3m_3mFU, na.rm = TRUE),
    .groups = "drop"
  )

n_dka <- analysis_edited_dka %>%
  group_by(drugclass) %>%
  summarise(
    n = n(),
    events = sum(dka_within_1y, na.rm = TRUE),
    .groups = "drop"
  )

build_outcome_section <- function(outcome_name, results_df, n_df) {
  results_df %>%
    left_join(n_df, by = "drugclass") %>%
    mutate(
      event_n = events,
      mean_value = response
    ) %>%
    select(drugclass, n, event_n, mean_value, ci_low, ci_high) %>%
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
    select(outcome, statistic, drugclass, value) %>%
    pivot_wider(names_from = drugclass, values_from = value)
}

outcomes_table <- bind_rows(
  build_outcome_section("HbA1c change (mmol/mol)", hba1c_change_results, n_hba1c),
  build_outcome_section("HbA1c change (%)", hba1c_change_results_pct, n_hba1c),
  build_outcome_section("Target HbA1c <53 mmol/mol", target_hba1c_results, n_target_hba1c),
  build_outcome_section("Weight change", weight_change_results, n_weight),
  build_outcome_section("SBP change", sbp_change_results, n_sbp),
  build_outcome_section("Discontinuation", discontinuation_results, n_discontinuation),
  build_outcome_section("DKA", dka_results, n_dka)
)

### Save table
write.csv(outcomes_table, "Outputs/02.outcomes_by_drugclass.csv", row.names = FALSE)

## Plot of outcomes by drug class
drug_order <- c("DPP4", "GLP1", "SGLT2", "SU", "TZD")

drug_names <- c(
  "SGLT2" = "SGLT2i",
  "GLP1" = "GLP-1RA",
  "SU" = "SU",
  "DPP4" = "DPP4i",
  "TZD" = "TZD"
)

drug_colours_github <- c(
  "SGLT2" = "#E69F00",
  "GLP1" = "#56B4E9",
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

plot_outcome <- function(df, title, y_label, as_percent = FALSE, fixed_percent_range = FALSE, sec_percent = FALSE) {
  plot_df <- df %>%
    mutate(
      drugclass = factor(drugclass, levels = drug_order),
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

  ggplot(plot_df, aes(x = drugclass, y = response_plot, fill = drugclass)) +
    geom_col(width = 0.7, color = "black", size = 0.1) +
    geom_errorbar(aes(ymin = ci_low_plot, ymax = ci_high_plot), width = 0.3, linewidth = 0.7) +
    scale_fill_manual(values = drug_colours_github, labels = drug_names, drop = FALSE) +
    scale_x_discrete(labels = drug_names) +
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
    plot.tag.position = c(-0.09, 1.05)
  )

ggsave(
  paste0(output_path, "/02.outcomes_by_drugclass.pdf"),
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
  paste0(output_path, "/02.figure_1.pdf"),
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
