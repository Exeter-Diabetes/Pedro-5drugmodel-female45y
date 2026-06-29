# ============================================================================
# 03. Treatment outcomes by BMI subgroup
#
# Checks whether the drug-class outcome differences vary by baseline BMI.
#
# Overall flow:
#   1. Load the main cohort and assign BMI subgroups
#      (<30, 30-<35, 35-<40, >=40 kg/m2, and a Missing group).
#   2. Within each BMI subgroup, re-estimate the drug-class outcomes from
#      script 02 (baseline-adjusted HbA1c, target attainment, weight, SBP,
#      discontinuation).
#   3. Combine the subgroup estimates and plot them faceted by BMI subgroup.
#
# Produces:
#   - Table of outcome estimates by BMI subgroup x drug class
#   - Faceted figure of outcomes across BMI subgroups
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

analysis_additional_outcomes <- analysis_female45y_raw %>%
  mutate(
    pated = paste(patid, dstartdate, drug_class, sep = "."),
    postweightfinal = ifelse(!is.na(postweight12m), postweight12m, postweight6m),
    postsbpfinal = ifelse(!is.na(postsbp12m), postsbp12m, postsbp6m),
    dka_within_1y = ifelse(!is.na(postdrug_first_dka) & as.numeric(difftime(postdrug_first_dka, dstartdate, units = "days")) <= 365, 1, 0),
    hypoglycaemia_within_1y = ifelse(!is.na(postdrug_first_hypoglycaemia) & as.numeric(difftime(postdrug_first_hypoglycaemia, dstartdate, units = "days")) <= 365, 1, 0)
  ) %>%
  select(pated, preweight, postweightfinal, presbp, postsbpfinal, stopdrug_3m_3mFU, dka_within_1y, hypoglycaemia_within_1y)


# BMI categories ########################################

bmi_levels <- c("BMI: <30 kg/m\u00b2", "BMI: 30-<35 kg/m\u00b2", "BMI: 35-<40 kg/m\u00b2", "BMI: >=40 kg/m\u00b2", "Missing")

add_bmi_category <- function(data) {
  data %>%
    mutate(
      bmi_category = case_when(
        is.na(prebmi)  ~ "Missing",
        prebmi < 30    ~ "BMI: <30 kg/m\u00b2",
        prebmi < 35    ~ "BMI: 30-<35 kg/m\u00b2",
        prebmi < 40    ~ "BMI: 35-<40 kg/m\u00b2",
        TRUE           ~ "BMI: >=40 kg/m\u00b2"
      ),
      bmi_category = factor(bmi_category, levels = bmi_levels)
    )
}


# Outcomes overall by drug class (pre-imputation) #########################################

## HbA1c change by drug class (lm model adjusted by baseline)
analysis_edited_hba1c <- analysis_edited %>%
  filter(!is.na(prehba1c) & !is.na(posthba1cfinal)) %>%
  add_bmi_category()

hba1c_change_results <- tibble(
  drugclass = character(),
  bmi_category = character(),
  strata = character(),
  response = numeric(),
  ci_low = numeric(),
  ci_high = numeric()
)

for (bmi_cat in bmi_levels) {
  analysis_edited_hba1c_bmi <- analysis_edited_hba1c %>%
    filter(bmi_category == bmi_cat)

  lm_hba1c_change <- lm(posthba1cfinal ~ prehba1c + drugclass, data = analysis_edited_hba1c_bmi)

  ref_prehba1c <- mean(model.frame(lm_hba1c_change)$prehba1c, na.rm = TRUE)
  drug_levels <- unique(as.character(analysis_edited_hba1c_bmi$drugclass))

  prediction_grid_hba1c <- data.frame(
    prehba1c = ref_prehba1c,
    drugclass = factor(drug_levels, levels = drug_levels)
  )

  hba1c_change_pred <- predict(lm_hba1c_change, newdata = prediction_grid_hba1c, interval = "confidence")

  hba1c_change_results_bmi <- prediction_grid_hba1c %>%
    mutate(
      response = hba1c_change_pred[, "fit"] - ref_prehba1c,
      ci_low = hba1c_change_pred[, "lwr"] - ref_prehba1c,
      ci_high = hba1c_change_pred[, "upr"] - ref_prehba1c,
      bmi_category = bmi_cat,
      strata = bmi_cat
    ) %>%
    select(drugclass, bmi_category, strata, response, ci_low, ci_high)

  hba1c_change_results <- bind_rows(hba1c_change_results, hba1c_change_results_bmi)
}

hba1c_change_results_pct <- hba1c_change_results %>%
  mutate(
    response = response / 10.929,
    ci_low = ci_low / 10.929,
    ci_high = ci_high / 10.929
  )

## Target HbA1c < 7% by drug class (logistic regression adjusted by baseline)
analysis_edited_target <- analysis_edited %>%
  filter(!is.na(prehba1c) & !is.na(posthba1cfinal)) %>%
  add_bmi_category() %>%
  mutate(target_hba1c = ifelse(posthba1cfinal < 53, 1, 0))

target_hba1c_results <- tibble(
  drugclass = character(),
  bmi_category = character(),
  strata = character(),
  response = numeric(),
  ci_low = numeric(),
  ci_high = numeric()
)

for (bmi_cat in bmi_levels) {
  analysis_edited_target_bmi <- analysis_edited_target %>%
    filter(bmi_category == bmi_cat)

  glm_target_hba1c <- glm(target_hba1c ~ prehba1c + drugclass, data = analysis_edited_target_bmi, family = binomial)

  ref_prehba1c <- mean(model.frame(glm_target_hba1c)$prehba1c, na.rm = TRUE)
  drug_levels <- unique(as.character(analysis_edited_target_bmi$drugclass))

  prediction_grid_target <- data.frame(
    prehba1c = ref_prehba1c,
    drugclass = factor(drug_levels, levels = drug_levels)
  )
  
  target_hba1c_pred <- predict(glm_target_hba1c, newdata = prediction_grid_target, type = "link", se.fit = TRUE)
  target_hba1c_results_bmi <- prediction_grid_target %>%
    mutate(
        response = plogis(target_hba1c_pred$fit),
        ci_low = plogis(target_hba1c_pred$fit - 1.96 * target_hba1c_pred$se.fit),
        ci_high = plogis(target_hba1c_pred$fit + 1.96 * target_hba1c_pred$se.fit),
        bmi_category = bmi_cat,
        strata = bmi_cat
    ) %>%
    select(drugclass, bmi_category, strata, response, ci_low, ci_high)
  
  target_hba1c_results <- bind_rows(target_hba1c_results, target_hba1c_results_bmi)
}

## Weight change by drug class (lm model adjusted by baseline)
analysis_edited_weight <- analysis_additional_outcomes %>%
  left_join(analysis_edited, by = "pated") %>%
  filter(!is.na(preweight) & !is.na(postweightfinal)) %>%
  add_bmi_category()

weight_change_results <- tibble(
  drugclass = character(),
  bmi_category = character(),
  strata = character(),
  response = numeric(),
  ci_low = numeric(),
  ci_high = numeric()
)

for (bmi_cat in bmi_levels) {
  analysis_edited_weight_bmi <- analysis_edited_weight %>%
    filter(bmi_category == bmi_cat)

  lm_weight_change <- lm(postweightfinal ~ preweight + drugclass, data = analysis_edited_weight_bmi)

  ref_preweight <- mean(model.frame(lm_weight_change)$preweight, na.rm = TRUE)
  drug_levels <- unique(as.character(analysis_edited_weight_bmi$drugclass))

  prediction_grid_weight <- data.frame(
    preweight = ref_preweight,
    drugclass = factor(drug_levels, levels = drug_levels)
  )

  weight_change_pred <- predict(lm_weight_change, newdata = prediction_grid_weight, interval = "confidence")

  weight_change_results_bmi <- prediction_grid_weight %>%
    mutate(
      response = weight_change_pred[, "fit"] - ref_preweight,
      ci_low = weight_change_pred[, "lwr"] - ref_preweight,
      ci_high = weight_change_pred[, "upr"] - ref_preweight,
      bmi_category = bmi_cat,
      strata = bmi_cat
    ) %>%
    select(drugclass, bmi_category, strata, response, ci_low, ci_high)

    weight_change_results <- bind_rows(weight_change_results, weight_change_results_bmi)
}

## SBP change by drug class (lm model adjusted by baseline)
analysis_edited_sbp <- analysis_additional_outcomes %>%
  left_join(analysis_edited, by = "pated") %>%
  filter(!is.na(presbp) & !is.na(postsbpfinal)) %>%
  add_bmi_category()

sbp_change_results <- tibble(
  drugclass = character(),
  bmi_category = character(),
  strata = character(),
  response = numeric(),
  ci_low = numeric(),
  ci_high = numeric()
)

for (bmi_cat in bmi_levels) {
  analysis_edited_sbp_bmi_loop <- analysis_edited_sbp %>%
    filter(bmi_category == bmi_cat)

  lm_sbp_change <- lm(postsbpfinal ~ presbp + drugclass, data = analysis_edited_sbp_bmi_loop)

  ref_presbp <- mean(model.frame(lm_sbp_change)$presbp, na.rm = TRUE)
  drug_levels <- unique(as.character(analysis_edited_sbp_bmi_loop$drugclass))

  prediction_grid_sbp <- data.frame(
    presbp = ref_presbp,
    drugclass = factor(drug_levels, levels = drug_levels)
  )

  sbp_change_pred <- predict(lm_sbp_change, newdata = prediction_grid_sbp, interval = "confidence")

  sbp_change_results_bmi <- prediction_grid_sbp %>%
    mutate(
      response = sbp_change_pred[, "fit"] - ref_presbp,
      ci_low = sbp_change_pred[, "lwr"] - ref_presbp,
      ci_high = sbp_change_pred[, "upr"] - ref_presbp,
      bmi_category = bmi_cat,
      strata = bmi_cat
    ) %>%
    select(drugclass, bmi_category, strata, response, ci_low, ci_high)

  sbp_change_results <- bind_rows(sbp_change_results, sbp_change_results_bmi)
}

## Discontinuation by drug class (unadjusted, raw % + exact binomial CI)
analysis_edited_discontinuation <- analysis_additional_outcomes %>%
  left_join(analysis_edited, by = "pated") %>%
  filter(!is.na(stopdrug_3m_3mFU)) %>%
  add_bmi_category()

discontinuation_results <- tibble(
  drugclass = character(),
  bmi_category = character(),
  strata = character(),
  response = numeric(),
  ci_low = numeric(),
  ci_high = numeric()
)

for (bmi_cat in bmi_levels) {
  analysis_edited_discontinuation_bmi <- analysis_edited_discontinuation %>%
    filter(bmi_category == bmi_cat)

  disc_summary <- analysis_edited_discontinuation_bmi %>%
    group_by(drugclass) %>%
    summarise(n = n(), events = sum(stopdrug_3m_3mFU, na.rm = TRUE), .groups = "drop") %>%
    rowwise() %>%
    mutate(
      response = events / n,
      ci_low = binom.test(events, n)$conf.int[1],
      ci_high = binom.test(events, n)$conf.int[2]
    ) %>%
    ungroup() %>%
    mutate(bmi_category = bmi_cat, strata = bmi_cat)

  discontinuation_results_bmi <- disc_summary %>%
    select(drugclass, bmi_category, strata, response, ci_low, ci_high)

  discontinuation_results <- bind_rows(discontinuation_results, discontinuation_results_bmi)
}


## Table of values

### Per-outcome N by drug class and BMI category (sourced from each analysis dataset)
n_hba1c <- analysis_edited_hba1c %>%
  filter(bmi_category %in% bmi_levels) %>%
  group_by(drugclass, bmi_category) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(events = NA_real_)

n_target_hba1c <- analysis_edited_target %>%
  filter(bmi_category %in% bmi_levels) %>%
  group_by(drugclass, bmi_category) %>%
  summarise(n = n(), events = sum(target_hba1c, na.rm = TRUE), .groups = "drop")

n_weight <- analysis_edited_weight %>%
  filter(bmi_category %in% bmi_levels) %>%
  group_by(drugclass, bmi_category) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(events = NA_real_)

n_sbp <- analysis_edited_sbp %>%
  filter(bmi_category %in% bmi_levels) %>%
  group_by(drugclass, bmi_category) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(events = NA_real_)

n_discontinuation <- analysis_edited_discontinuation %>%
  filter(bmi_category %in% bmi_levels) %>%
  group_by(drugclass, bmi_category) %>%
  summarise(n = n(), events = sum(stopdrug_3m_3mFU, na.rm = TRUE), .groups = "drop")

### Build table
build_outcome_section_bmi <- function(outcome_name, results_df, n_df) {
  results_df %>%
    left_join(n_df, by = c("drugclass", "bmi_category")) %>%
    mutate(
      event_n = events,
      mean_value = response
    ) %>%
    select(bmi_category, drugclass, n, event_n, mean_value, ci_low, ci_high) %>%
    pivot_longer(
      cols      = c(n, event_n, mean_value, ci_low, ci_high),
      names_to  = "statistic",
      values_to = "value"
    ) %>%
    group_by(bmi_category, statistic) %>%
    filter(!(statistic == "event_n" & all(is.na(value)))) %>%
    ungroup() %>%
    mutate(
      statistic = factor(statistic,
                         levels = c("n", "event_n", "mean_value", "ci_low", "ci_high"),
                         labels = c("N", "Events", "Mean", "CI low", "CI high")),
      outcome = outcome_name
    ) %>%
    select(outcome, bmi_category, statistic, drugclass, value) %>%
    pivot_wider(names_from = drugclass, values_from = value)
}

outcomes_bmi_table <- bind_rows(
  build_outcome_section_bmi("HbA1c change (mmol/mol)", hba1c_change_results, n_hba1c),
  build_outcome_section_bmi("HbA1c change (%)", hba1c_change_results_pct, n_hba1c),
  build_outcome_section_bmi("Target HbA1c <53 mmol/mol", target_hba1c_results,    n_target_hba1c),
  build_outcome_section_bmi("Weight change",             weight_change_results,   n_weight),
  build_outcome_section_bmi("SBP change",                sbp_change_results,      n_sbp),
  build_outcome_section_bmi("Discontinuation",           discontinuation_results, n_discontinuation)
)

write.csv(outcomes_bmi_table, "Outputs/03.outcomes_by_drugclass_by_bmi.csv", row.names = FALSE)


## Plot of outcomes by BMI subgroup and drug class ########################################

drug_order <- c("DPP4", "GLP1", "SGLT2", "SU", "TZD")

drug_names <- c(
  "SGLT2" = "SGLT2i",
  "GLP1"  = "GLP-1RA",
  "SU"    = "SU",
  "DPP4"  = "DPP4i",
  "TZD"   = "TZD"
)

drug_colours_github <- c(
  "SGLT2" = "#E69F00",
  "GLP1"  = "#56B4E9",
  "SU"    = "#CC79A7",
  "DPP4"  = "#0072B2",
  "TZD"   = "#D55E00"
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

plot_outcome_bmi <- function(df, title, y_label, as_percent = FALSE, sec_percent = FALSE) {
  plot_df <- df %>%
    mutate(
      drugclass     = factor(drugclass,    levels = drug_order),
      bmi_category  = factor(bmi_category, levels = bmi_levels),
      response_plot = if (as_percent) response * 100 else response,
      ci_low_plot   = if (as_percent) ci_low   * 100 else ci_low,
      ci_high_plot  = if (as_percent) ci_high  * 100 else ci_high
    )

  y_scale <- if (sec_percent) {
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
    scale_x_discrete(limits = drug_order, labels = drug_names, drop = FALSE) +
    y_scale +
    facet_wrap(~bmi_category, nrow = 1) +
    labs(x = NULL, y = make_axis_label(paste0(title, " (", y_label, ")"))) +
    theme_classic() +
    theme(
      axis.text.x      = element_text(angle = 45, hjust = 1),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", size = 15)
    )
}

plot_hba1c_bmi  <- plot_outcome_bmi(hba1c_change_results, "HbA1c response", "mmol/mol", sec_percent = TRUE)
plot_target_bmi <- plot_outcome_bmi(target_hba1c_results, "Target HbA1c <53 mmol/mol", "%", as_percent = TRUE)
plot_weight_bmi <- plot_outcome_bmi(weight_change_results, "Weight response", "kg")
plot_sbp_bmi    <- plot_outcome_bmi(sbp_change_results, "Systolic blood pressure response", "mmHg")
plot_discontinuation_bmi   <- plot_outcome_bmi(discontinuation_results, "Discontinuation within 3 months", "%", as_percent = TRUE)


combined_bmi_outcomes_plot <- plot_hba1c_bmi / plot_target_bmi / plot_weight_bmi / plot_sbp_bmi / plot_discontinuation_bmi +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    # nudge tags left, away from the axis titles (decrease x to move further left)
    plot.tag = element_text(size = 20, face = "bold", hjust = 0, vjust = 1),
    plot.tag.position = c(-0.02, 1.05)
  )
  
ggsave(
  paste0(output_path, "/03.sfigure_3.pdf"),
  combined_bmi_outcomes_plot &
    theme(
      axis.title    = element_text(size = 13),
      axis.text     = element_text(size = 11),
      legend.text   = element_text(size = 15),
      legend.key.size = unit(1.2, "lines"),
      panel.spacing = unit(0.5, "lines"),
      plot.margin   = margin(16.5, 16.5, 16.5, 16.5, unit = "pt")
    ),
  width = 14,
  height = 20
)







