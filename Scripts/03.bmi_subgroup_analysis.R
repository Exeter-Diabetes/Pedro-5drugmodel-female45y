# BMI Subgroup Analysis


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

## Table of characteristics for BMI subgroup analysis

analysis_primaryoutcome_BMI <- analysis_edited %>%
  filter(!is.na(posthba1cfinal)) %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30 ~ "BMI: <30 kg/m²",
      prebmi < 35 ~ "BMI: 30-<35 kg/m²",
      prebmi < 40 ~ "BMI: 35-<40 kg/m²",
      TRUE ~ "BMI: >=40 kg/m²"
    ),
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing")),
    observed_response = posthba1cfinal - prehba1c,
    # Missing data indicators for key variables
    missing_agetx = as.numeric(is.na(agetx)),
    missing_t2dmduration = as.numeric(is.na(t2dmduration)),
    missing_prehba1c = as.numeric(is.na(prehba1c)),
    missing_preegfr = as.numeric(is.na(preegfr)),
    missing_pretotalcholesterol = as.numeric(is.na(pretotalcholesterol)),
    missing_prehdl = as.numeric(is.na(prehdl)),
    missing_prealt = as.numeric(is.na(prealt)),
    # Observed response by drug class
    observed_response_SGLT2 = ifelse(drugclass == "SGLT2", observed_response, NA),
    observed_response_GLP1 = ifelse(drugclass == "GLP1", observed_response, NA),
    observed_response_DPP4 = ifelse(drugclass == "DPP4", observed_response, NA),
    observed_response_SU = ifelse(drugclass == "SU", observed_response, NA),
    observed_response_TZD = ifelse(drugclass == "TZD", observed_response, NA)
  )

## Table of characteristics for BMI subgroup analysis
clinical_vars <- c(
  "drugclass",
  "agetx", "missing_agetx", "t2dmduration", "missing_t2dmduration", "ethnicity", "imd5", "smoke", "prehba1c", "missing_prehba1c", "preegfr", "missing_preegfr", "pretotalcholesterol", "missing_pretotalcholesterol", "prehdl", "missing_prehdl", "prealt", "missing_prealt", "drugline", "ncurrtx", "hba1cmonth", "posthba1cfinal", "observed_response",
  "observed_response_SGLT2", "observed_response_GLP1", "observed_response_DPP4", "observed_response_SU", "observed_response_TZD"
)

bmi_table <- CreateTableOne(
  vars = clinical_vars,
  strata = "bmi_category",
  data = analysis_primaryoutcome_BMI,
  factorVars = c("drugclass", "ethnicity", "imd5", "smoke", "drugline", "ncurrtx", "missing_agetx", "missing_t2dmduration", "missing_prehba1c", "missing_preegfr", "missing_pretotalcholesterol", "missing_prehdl", "missing_prealt"),
  includeNA = TRUE,
  test = FALSE
)

## Export table
bmi_table_df <- print(
  bmi_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Add overall column manually
overall_table <- CreateTableOne(
  vars = clinical_vars,
  data = analysis_primaryoutcome_BMI,
  factorVars = c("drugclass", "ethnicity", "imd5", "smoke", "drugline", "ncurrtx", "missing_agetx", "missing_t2dmduration", "missing_prehba1c", "missing_preegfr", "missing_pretotalcholesterol", "missing_prehdl", "missing_prealt"),
  includeNA = TRUE,
  test = FALSE
)

overall_table_df <- print(
  overall_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Combine tables
bmi_table_combined <- cbind(bmi_table_df, Overall = overall_table_df)

write.csv(bmi_table_combined, "Outputs/03.characteristics_females45y_by_bmi_preimputation.csv", row.names = TRUE)

## Plot of observed outcomes by BMI category and drug class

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

## HbA1c target achievement plots (overall and by BMI group)
drug_colours_with_all <- c(drug_colours_github, "All" = "grey70")

calc_target_summary <- function(data, group_vars = NULL) {
  data_with_all <- bind_rows(
    data %>% mutate(drugclass = as.character(drugclass)),
    data %>% mutate(drugclass = "All")
  )

  if (is.null(group_vars)) {
    summary_df <- data_with_all %>%
      group_by(drugclass) %>%
      summarise(
        n = n(),
        achieved = sum(posthba1cfinal < 58, na.rm = TRUE),
        .groups = "drop"
      )
  } else {
    summary_df <- data_with_all %>%
      group_by(across(all_of(group_vars)), drugclass) %>%
      summarise(
        n = n(),
        achieved = sum(posthba1cfinal < 58, na.rm = TRUE),
        .groups = "drop"
      )
  }

  summary_df %>%
    mutate(
      percent = achieved / n * 100,
      ci = purrr::map2(achieved, n, ~ stats::prop.test(.x, .y)$conf.int),
      ci_low = purrr::map_dbl(ci, 1) * 100,
      ci_high = purrr::map_dbl(ci, 2) * 100
    ) %>%
    select(-ci)
}

target_overall <- calc_target_summary(
  analysis_primaryoutcome_BMI %>% filter(!is.na(posthba1cfinal))
)

plot_target_overall <- target_overall %>%
  mutate(drugclass = factor(drugclass, levels = c("SGLT2", "GLP1", "DPP4", "SU", "TZD", "All"))) %>%
  ggplot(aes(x = drugclass, y = percent, fill = drugclass)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.7) +
  scale_fill_manual(
    values = drug_colours_with_all,
    labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD", "All" = "All")
  ) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD", "All" = "All")) +
  labs(
    x = NULL,
    y = "% achieving target",
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

pdf("Outputs/03.hba1c_target_overall.pdf", width = 7, height = 4)
print(plot_target_overall)
dev.off()

target_by_bmi <- calc_target_summary(
  analysis_primaryoutcome_BMI %>% filter(!is.na(posthba1cfinal), bmi_category != "Missing"),
  group_vars = c("bmi_category")
)

target_table <- bind_rows(
  target_by_bmi,
  target_overall %>% mutate(bmi_category = "Overall")
) %>%
  select(bmi_category, drugclass, n, achieved, percent, ci_low, ci_high) %>%
  arrange(bmi_category, drugclass)

write.csv(target_table, "Outputs/03.hba1c_target_by_bmi_and_overall.csv", row.names = FALSE)

plot_target_bmi <- target_by_bmi %>%
  mutate(drugclass = factor(drugclass, levels = c("SGLT2", "GLP1", "DPP4", "SU", "TZD", "All"))) %>%
  ggplot(aes(x = drugclass, y = percent, fill = drugclass)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.7) +
  scale_fill_manual(
    values = drug_colours_with_all,
    labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD", "All" = "All")
  ) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD", "All" = "All")) +
  facet_wrap(~bmi_category, nrow = 1) +
  labs(
    x = NULL,
    y = "% achieving target",
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    panel.spacing = unit(1, "lines")
  )

pdf("Outputs/03.hba1c_target_by_bmi.pdf", width = 12, height = 4)
print(plot_target_bmi)
dev.off()

## Observed response
bmi_drug_hba1c_observed <- analysis_primaryoutcome_BMI %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  group_by(bmi_category, drugclass) %>%
  summarise(
    n = n(),
    response = mean(observed_response, na.rm = TRUE),
    se = sd(observed_response, na.rm = TRUE) / sqrt(sum(!is.na(observed_response))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  rename(drug = drugclass) %>%
  mutate(ci_low = ifelse(ci_low > 0, 0, ci_low),
         ci_high = ifelse(ci_high > 0, 0, ci_high)
  )

# Get total n for each BMI category
bmi_totals <- analysis_primaryoutcome_BMI %>%
  group_by(bmi_category) %>%
  summarise(total_n = n(), .groups = "drop")

# Add total n to the observed response data and create facet labels
bmi_drug_hba1c_observed <- bmi_drug_hba1c_observed %>%
  left_join(bmi_totals, by = "bmi_category") %>%
  mutate(facet_label = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
         facet_label = factor(facet_label, levels = unique(facet_label[order(as.numeric(bmi_category))])))

## Plot side-by-side
plot_bmi_side_by_side <- bmi_drug_hba1c_observed %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.8, color = "black") +
  scale_fill_manual(values = drug_colours_github, name = NULL, labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_y_continuous(limits = c(-15, 0), breaks = seq(-15, 0, 5)) +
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

pdf("Outputs/03.bmi_drug_obs_error_bar.pdf", width = 8, height = 4)
print(plot_bmi_side_by_side)
dev.off()


# ---- HbA1c response by BMI subgroup and ethnicity (with overall) ----

# Prepare ethnicity variable (combine Mixed, Missing, Other)
analysis_primaryoutcome_BMI_eth <- analysis_primaryoutcome_BMI %>%
  mutate(
    ethnicity_group = case_when(
      ethnicity %in% c("Mixed", "Missing", "Other") ~ "Other/Mixed/Missing",
      TRUE ~ as.character(ethnicity)
    ),
    ethnicity_group = factor(ethnicity_group, levels = c("White", "South Asian", "Black", "Other/Mixed/Missing"))
  )

# Add overall BMI category
analysis_primaryoutcome_BMI_eth_overall <- analysis_primaryoutcome_BMI_eth %>%
  mutate(bmi_category = "Overall")

analysis_primaryoutcome_BMI_eth_all <- bind_rows(analysis_primaryoutcome_BMI_eth, analysis_primaryoutcome_BMI_eth_overall)

# Summarise observed response by BMI, drug, and ethnicity
bmi_eth_drug_hba1c_observed <- analysis_primaryoutcome_BMI_eth_all %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  group_by(bmi_category, drugclass, ethnicity_group) %>%
  summarise(
    n = n(),
    response = mean(observed_response, na.rm = TRUE),
    se = sd(observed_response, na.rm = TRUE) / sqrt(sum(!is.na(observed_response))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  filter(n >= 25) %>%
  rename(drug = drugclass)

# Get total n for each BMI category and ethnicity
bmi_eth_totals <- analysis_primaryoutcome_BMI_eth_all %>%
  group_by(bmi_category, ethnicity_group) %>%
  summarise(total_n = n(), .groups = "drop")

# Add total n to the observed response data and create facet labels
bmi_eth_drug_hba1c_observed <- bmi_eth_drug_hba1c_observed %>%
  left_join(bmi_eth_totals, by = c("bmi_category", "ethnicity_group")) %>%
  mutate(
    facet_label = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
    facet_label = factor(facet_label, levels = unique(facet_label[order(match(bmi_category, c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Overall")))]))
  )

# Facet by ethnicity (rows) and BMI category (columns)
plot_bmi_ethnicity_grid <- bmi_eth_drug_hba1c_observed %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.7, color = "black") +
  scale_fill_manual(values = drug_colours_github, name = "Drug class", labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  # scale_y_continuous(limits = c(-15, 0), breaks = seq(-15, 0, 5)) +
  facet_grid(rows = vars(ethnicity_group), cols = vars(bmi_category), labeller = label_wrap_gen(width = 12)) +
  labs(
    x = NULL,
    y = "HbA1c response (mmol/mol)",
    title = "HbA1c response by BMI subgroup and ethnicity (>25 initiations)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom",
    strip.text = element_text(size = 11),
    plot.title = element_text(size = 14, face = "bold")
  )

pdf("Outputs/03.bmi_drug_obs_error_bar_by_ethnicity.pdf", width = 16, height = 8)
print(plot_bmi_ethnicity_grid)
dev.off()




## Plot of additional outcomes by BMI category and drug class


### Table of characteristics for secondary outcomes by BMI category

analysis_secondaryoutcomes <- analysis_edited %>%
  left_join(analysis_additional_outcomes, by = "pated") %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30 ~ "BMI: <30 kg/m²",
      prebmi < 35 ~ "BMI: 30-<35 kg/m²",
      prebmi < 40 ~ "BMI: 35-<40 kg/m²",
      TRUE ~ "BMI: >=40 kg/m²"
    ),
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing")),
    weight_response = (postweightfinal - preweight) / preweight * 100,
    sbp_response = postsbpfinal - presbp,
    hba1c_response = posthba1cfinal - prehba1c,
    # Missing data indicators
    missing_weight_response = as.numeric(is.na(weight_response)),
    missing_sbp_response = as.numeric(is.na(sbp_response)),
    missing_hba1c_response = as.numeric(is.na(hba1c_response)),
    missing_preweight = as.numeric(is.na(preweight)),
    missing_postweight = as.numeric(is.na(postweightfinal)),
    missing_presbp = as.numeric(is.na(presbp)),
    missing_postsbp = as.numeric(is.na(postsbpfinal)),
    missing_discontinuation = as.numeric(is.na(stopdrug_3m_3mFU)),
    # HbA1c response by drug class
    hba1c_response_SGLT2 = ifelse(drugclass == "SGLT2", hba1c_response, NA),
    hba1c_response_GLP1 = ifelse(drugclass == "GLP1", hba1c_response, NA),
    hba1c_response_DPP4 = ifelse(drugclass == "DPP4", hba1c_response, NA),
    hba1c_response_SU = ifelse(drugclass == "SU", hba1c_response, NA),
    hba1c_response_TZD = ifelse(drugclass == "TZD", hba1c_response, NA),
    # Weight response by drug class
    weight_response_SGLT2 = ifelse(drugclass == "SGLT2", weight_response, NA),
    weight_response_GLP1 = ifelse(drugclass == "GLP1", weight_response, NA),
    weight_response_DPP4 = ifelse(drugclass == "DPP4", weight_response, NA),
    weight_response_SU = ifelse(drugclass == "SU", weight_response, NA),
    weight_response_TZD = ifelse(drugclass == "TZD", weight_response, NA),
    # SBP response by drug class
    sbp_response_SGLT2 = ifelse(drugclass == "SGLT2", sbp_response, NA),
    sbp_response_GLP1 = ifelse(drugclass == "GLP1", sbp_response, NA),
    sbp_response_DPP4 = ifelse(drugclass == "DPP4", sbp_response, NA),
    sbp_response_SU = ifelse(drugclass == "SU", sbp_response, NA),
    sbp_response_TZD = ifelse(drugclass == "TZD", sbp_response, NA),
    # Discontinuation by drug class
    discontinuation_SGLT2 = ifelse(drugclass == "SGLT2", stopdrug_3m_3mFU, NA),
    discontinuation_GLP1 = ifelse(drugclass == "GLP1", stopdrug_3m_3mFU, NA),
    discontinuation_DPP4 = ifelse(drugclass == "DPP4", stopdrug_3m_3mFU, NA),
    discontinuation_SU = ifelse(drugclass == "SU", stopdrug_3m_3mFU, NA),
    discontinuation_TZD = ifelse(drugclass == "TZD", stopdrug_3m_3mFU, NA)
  )

## Table of characteristics for secondary outcomes
secondary_vars <- c(
  "drugclass",
  "prehba1c", "posthba1cfinal", "hba1c_response", "missing_hba1c_response",
  "hba1c_response_SGLT2", "hba1c_response_GLP1", "hba1c_response_DPP4", "hba1c_response_SU", "hba1c_response_TZD",
  "preweight", "missing_preweight", "postweightfinal", "missing_postweight", "weight_response", "missing_weight_response",
  "weight_response_SGLT2", "weight_response_GLP1", "weight_response_DPP4", "weight_response_SU", "weight_response_TZD",
  "presbp", "missing_presbp", "postsbpfinal", "missing_postsbp", "sbp_response", "missing_sbp_response",
  "sbp_response_SGLT2", "sbp_response_GLP1", "sbp_response_DPP4", "sbp_response_SU", "sbp_response_TZD",
  "stopdrug_3m_3mFU", "missing_discontinuation",
  "discontinuation_SGLT2", "discontinuation_GLP1", "discontinuation_DPP4", "discontinuation_SU", "discontinuation_TZD",
  "dka_within_1y", "hypoglycaemia_within_1y"
)

secondary_table <- CreateTableOne(
  vars = secondary_vars,
  strata = "bmi_category",
  data = analysis_secondaryoutcomes,
  factorVars = c("drugclass", "missing_preweight", "missing_postweight", "missing_weight_response", "missing_presbp", "missing_postsbp", "missing_sbp_response", "missing_hba1c_response",
                 "stopdrug_3m_3mFU", "missing_discontinuation", "dka_within_1y", "hypoglycaemia_within_1y",
                 "discontinuation_SGLT2", "discontinuation_GLP1", "discontinuation_DPP4", "discontinuation_SU", "discontinuation_TZD"),
  includeNA = TRUE,
  test = FALSE
)

## Export table
secondary_table_df <- print(
  secondary_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Add overall column manually
secondary_overall_table <- CreateTableOne(
  vars = secondary_vars,
  data = analysis_secondaryoutcomes,
  factorVars = c("drugclass", "missing_preweight", "missing_postweight", "missing_weight_response", "missing_presbp", "missing_postsbp", "missing_sbp_response", "missing_hba1c_response",
                 "stopdrug_3m_3mFU", "missing_discontinuation", "dka_within_1y", "hypoglycaemia_within_1y",
                 "discontinuation_SGLT2", "discontinuation_GLP1", "discontinuation_DPP4", "discontinuation_SU", "discontinuation_TZD"),
  includeNA = TRUE,
  test = FALSE
)

secondary_overall_table_df <- print(
  secondary_overall_table,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  includeNA = TRUE
)

# Combine tables
secondary_table_combined <- cbind(secondary_table_df, Overall = secondary_overall_table_df)

write.csv(secondary_table_combined, "Outputs/03.secondary_outcomes_by_bmi.csv", row.names = TRUE)


### Weight change
weight_bmi_data <- analysis_edited %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30 ~ "BMI: <30 kg/m²",
      prebmi < 35 ~ "BMI: 30-<35 kg/m²",
      prebmi < 40 ~ "BMI: 35-<40 kg/m²",
      TRUE ~ "BMI: >=40 kg/m²"
    ),
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing")),
  ) %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  left_join(
    analysis_additional_outcomes %>% 
      select(pated, preweight, postweightfinal), by = "pated"
  ) %>%
  filter(!is.na(postweightfinal) & !is.na(preweight) & preweight > 0)

# Get total n for each BMI category for weight plot
weight_bmi_totals <- weight_bmi_data %>%
  group_by(bmi_category) %>%
  summarise(total_n = n(), .groups = "drop")

weight_drug_observed <- weight_bmi_data %>%
  group_by(bmi_category, drugclass) %>%
  summarise(
    n = n(),
    response = mean((postweightfinal - preweight) / preweight * 100, na.rm = TRUE),
    se = sd((postweightfinal - preweight) / preweight * 100, na.rm = TRUE) / sqrt(sum(!is.na((postweightfinal - preweight) / preweight))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  rename(drug = drugclass)

# Add facet labels with sample sizes
weight_drug_observed <- weight_drug_observed %>%
  left_join(weight_bmi_totals, by = "bmi_category") %>%
  mutate(facet_label = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
         facet_label = factor(facet_label, levels = unique(paste0(levels(bmi_category), "\n(n=", prettyNum(weight_bmi_totals$total_n[match(levels(bmi_category), weight_bmi_totals$bmi_category)], big.mark=","), ")"))))

## Plot side-by-side
plot_weight_changed <- weight_drug_observed %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.8, color = "black") +
  scale_fill_manual(values = drug_colours_github, name = NULL, labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  facet_wrap(~facet_label, nrow = 1) +
  labs(
    x = NULL,
    y = "%",
    title = "Weight change"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom",
    strip.text = element_text(size = 10)
  )


### SBP change
sbp_bmi_data <- analysis_edited %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30 ~ "BMI: <30 kg/m²",
      prebmi < 35 ~ "BMI: 30-<35 kg/m²",
      prebmi < 40 ~ "BMI: 35-<40 kg/m²",
      TRUE ~ "BMI: >=40 kg/m²"
    ),
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing")),
  ) %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  left_join(
    analysis_additional_outcomes %>% 
      select(pated, presbp, postsbpfinal), by = "pated"
  ) %>%
  filter(!is.na(postsbpfinal) & !is.na(presbp))

# Get total n for each BMI category for SBP plot
sbp_bmi_totals <- sbp_bmi_data %>%
  group_by(bmi_category) %>%
  summarise(total_n = n(), .groups = "drop")

sbp_drug_observed <- sbp_bmi_data %>%
  group_by(bmi_category, drugclass) %>%
  summarise(
    n = n(),
    response = mean(postsbpfinal - presbp, na.rm = TRUE),
    se = sd(postsbpfinal - presbp, na.rm = TRUE) / sqrt(sum(!is.na(postsbpfinal - presbp))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  rename(drug = drugclass)

# Add facet labels with sample sizes
sbp_drug_observed <- sbp_drug_observed %>%
  left_join(sbp_bmi_totals, by = "bmi_category") %>%
  mutate(facet_label = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
         facet_label = factor(facet_label, levels = unique(paste0(levels(bmi_category), "\n(n=", prettyNum(sbp_bmi_totals$total_n[match(levels(bmi_category), sbp_bmi_totals$bmi_category)], big.mark=","), ")"))))

## Plot side-by-side
plot_sbp_changed <- sbp_drug_observed %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.8, color = "black") +
  scale_fill_manual(values = drug_colours_github, name = NULL, labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  facet_wrap(~facet_label, nrow = 1) +
  labs(
    x = NULL,
    y = "mmHg",
    title = "Systolic blood pressure change"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom",
    strip.text = element_text(size = 10)
  )


### Discontinuation (categorical outcome)
discontinuation_bmi_data <- analysis_edited %>%
  mutate(
    bmi_category = case_when(
      is.na(prebmi) ~ "Missing",
      prebmi < 30 ~ "BMI: <30 kg/m²",
      prebmi < 35 ~ "BMI: 30-<35 kg/m²",
      prebmi < 40 ~ "BMI: 35-<40 kg/m²",
      TRUE ~ "BMI: >=40 kg/m²"
    ),
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing")),
  ) %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  left_join(
    analysis_additional_outcomes %>% 
      select(pated, stopdrug_3m_3mFU), by = "pated"
  ) %>%
  filter(!is.na(stopdrug_3m_3mFU))

# Get total n for each BMI category for discontinuation plot
discontinuation_bmi_totals <- discontinuation_bmi_data %>%
  group_by(bmi_category) %>%
  summarise(total_n = n(), .groups = "drop")

discontinuation_drug_observed <- discontinuation_bmi_data %>%
  group_by(bmi_category, drugclass) %>%
  summarise(
    n = n(),
    n_events = sum(stopdrug_3m_3mFU, na.rm = TRUE),
    proportion = mean(stopdrug_3m_3mFU, na.rm = TRUE),
    response = proportion * 100,
    se_proportion = sqrt(proportion * (1 - proportion) / n),
    se = se_proportion * 100,
    ci_low = pmax(0, response - 1.96 * se),
    ci_high = pmin(100, response + 1.96 * se),
    .groups = "drop"
  ) %>%
  rename(drug = drugclass)

# Add facet labels with sample sizes
discontinuation_drug_observed <- discontinuation_drug_observed %>%
  left_join(discontinuation_bmi_totals, by = "bmi_category") %>%
  mutate(facet_label = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
         facet_label = factor(facet_label, levels = unique(paste0(levels(bmi_category), "\n(n=", prettyNum(discontinuation_bmi_totals$total_n[match(levels(bmi_category), discontinuation_bmi_totals$bmi_category)], big.mark=","), ")"))))

## Plot side-by-side
plot_discontinuation <- discontinuation_drug_observed %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.8, color = "black") +
  scale_fill_manual(values = drug_colours_github, name = NULL , labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  facet_wrap(~facet_label, nrow = 1) +
  labs(
    x = NULL,
    y = "%",
    title = "Discontinuation within 3 months"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom",
    strip.text = element_text(size = 10)
  )

### DKA within 1 year (categorical outcome)
dka_drug_observed <- analysis_edited %>%
  left_join(
    analysis_additional_outcomes %>% 
      select(pated, dka_within_1y), by = "pated"
  ) %>%
  filter(!is.na(dka_within_1y)) %>%
  group_by(drugclass) %>%
  summarise(
    n = n(),
    n_events = sum(dka_within_1y, na.rm = TRUE),
    proportion = mean(dka_within_1y, na.rm = TRUE),
    response = proportion * 100,
    se_proportion = sqrt(proportion * (1 - proportion) / n),
    se = se_proportion * 100,
    ci_low = pmax(0, response - 1.96 * se),
    ci_high = pmin(100, response + 1.96 * se),
    .groups = "drop"
  ) %>%
  rename(drug = drugclass)

## Plot side-by-side
plot_dka_within_1y <- dka_drug_observed %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.8, color = "black") +
  scale_fill_manual(values = drug_colours_github, name = NULL , labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  labs(
    x = NULL,
    y = "%",
    title = "DKA within 1 year",
    subtitle = paste0("n=", format(sum(dka_drug_observed$n), big.mark = ","), " initiations")
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom"
  )

### Hypoglycaemia within 1 year (categorical outcome)
hypoglycaemia_drug_observed <- analysis_edited %>%
  left_join(
    analysis_additional_outcomes %>% 
      select(pated, hypoglycaemia_within_1y), by = "pated"
  ) %>%
  filter(!is.na(hypoglycaemia_within_1y)) %>%
  group_by(drugclass) %>%
  summarise(
    n = n(),
    n_events = sum(hypoglycaemia_within_1y, na.rm = TRUE),
    proportion = mean(hypoglycaemia_within_1y, na.rm = TRUE),
    response = proportion * 100,
    se_proportion = sqrt(proportion * (1 - proportion) / n),
    se = se_proportion * 100,
    ci_low = pmax(0, response - 1.96 * se),
    ci_high = pmin(100, response + 1.96 * se),
    .groups = "drop"
  ) %>%
  rename(drug = drugclass)

## Plot side-by-side
plot_hypoglycaemia_within_1y <- hypoglycaemia_drug_observed %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.8, color = "black") +
  scale_fill_manual(values = drug_colours_github, name = NULL , labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  labs(
    x = NULL,
    y = "%",
    title = "Hypoglycaemia within 1 year",
    subtitle = paste0("n=", format(sum(hypoglycaemia_drug_observed$n), big.mark = ","), " initiations")
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom"
  )



# Combine and save plots
combined_outcomes_plot <- (plot_weight_changed + plot_sbp_changed) / 
                          (plot_discontinuation + plot_dka_within_1y) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    axis.text.y = element_text(size = 14)
  )

pdf("Outputs/03.bmi_outcomes_combined.pdf", width = 12, height = 8)
print(combined_outcomes_plot)
dev.off()


# Combine and save plots (hba1c and weight)
combined_hba1c_weight_plot <- plot_bmi_side_by_side / plot_weight_changed + labs(y = "Weight response (%)") + theme(plot.title = element_blank()) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    axis.text.y = element_text(size = 14)
  )

pdf("Outputs/03.bmi_hba1c_weight_combined.pdf", width = 12, height = 8)
print(combined_hba1c_weight_plot)
dev.off()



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

# Observed and predicted HbA1c response by BMI category and drug class

## Observed response
bmi_drug_hba1c_observed <- analysis_primaryoutcome_BMI %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  group_by(bmi_category, drugclass) %>%
  summarise(
    n = n(),
    response = mean(observed_response, na.rm = TRUE),
    se = sd(observed_response, na.rm = TRUE) / sqrt(sum(!is.na(observed_response))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  rename(drug = drugclass) %>%
  mutate(
    ci_low = ifelse(ci_low > 0, 0, ci_low),
    ci_high = ifelse(ci_high > 0, 0, ci_high),
    type = "Observed"
  )

## Predicted response
# Add BMI category to analysis_primaryoutcome for predictions
analysis_primaryoutcome_with_bmi <- analysis_primaryoutcome %>%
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
  )

bmi_drug_hba1c_predicted <- analysis_primaryoutcome_with_bmi %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  pivot_longer(
    cols = starts_with("pred."),
    names_to = "drug",
    values_to = "predicted_hba1c",
    names_prefix = "pred."
  ) %>%
  mutate(predicted_response = predicted_hba1c - prehba1c) %>%
  group_by(bmi_category, drug) %>%
  summarise(
    n = n(),
    response = mean(predicted_response, na.rm = TRUE),
    se = sd(predicted_response, na.rm = TRUE) / sqrt(sum(!is.na(predicted_response))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(
    ci_low = ifelse(ci_low > 0, 0, ci_low),
    ci_high = ifelse(ci_high > 0, 0, ci_high),
    type = "Predicted"
  )

# Combine observed and predicted
bmi_drug_hba1c_combined <- bind_rows(bmi_drug_hba1c_observed, bmi_drug_hba1c_predicted)

# Get total n for each BMI category
bmi_totals <- analysis_primaryoutcome_BMI %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  group_by(bmi_category) %>%
  summarise(total_n = n(), .groups = "drop")

# Add total n to the combined data and create facet labels
bmi_drug_hba1c_combined <- bmi_drug_hba1c_combined %>%
  left_join(bmi_totals, by = "bmi_category") %>%
  mutate(
    facet_label = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
    facet_label = factor(facet_label, levels = unique(facet_label[order(as.numeric(bmi_category))])),
    type = factor(type, levels = c("Observed", "Predicted"))
  )

## Plot side-by-side with observed and predicted
plot_bmi_side_by_side <- bmi_drug_hba1c_combined %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(aes(alpha = type), position = position_dodge(width = 0.75), width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high, group = type), 
                position = position_dodge(width = 0.75), 
                width = 0.3, linewidth = 0.6, color = "black") +
  scale_fill_manual(values = drug_colours_github, name = NULL, 
                   labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_alpha_manual(values = c("Observed" = 1, "Predicted" = 0.5), name = NULL) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_y_continuous(limits = c(-15, 0), breaks = seq(-15, 0, 5)) +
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
  ) +
  guides(
    fill = guide_legend(order = 1, nrow = 1),
    alpha = guide_legend(order = 2, nrow = 1)
  )

pdf("Outputs/03.bmi_drug_obs_pred_error_bar.pdf", width = 10, height = 4)
print(plot_bmi_side_by_side)
dev.off()


# Observed and predicted HbA1c response by drug class for South asian with BMI < 30 kg/m²

## Observed response
bmi_drug_hba1c_observed_south_asian <- analysis_primaryoutcome_BMI %>%
  filter(!is.na(bmi_category), bmi_category == "BMI: <30 kg/m²", ethnicity == "South Asian") %>%
  group_by(bmi_category, drugclass) %>%
  summarise(
    n = n(),
    response = mean(observed_response, na.rm = TRUE),
    se = sd(observed_response, na.rm = TRUE) / sqrt(sum(!is.na(observed_response))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  rename(drug = drugclass) %>%
  mutate(
    ci_low = ifelse(ci_low > 0, 0, ci_low),
    ci_high = ifelse(ci_high > 0, 0, ci_high),
    type = "Observed"
  )

## Predicted response
# Add BMI category to analysis_primaryoutcome for predictions
analysis_primaryoutcome_with_bmi_south_asian <- analysis_primaryoutcome %>%
  filter(ethnicity == "South Asian") %>%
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
  filter(!is.na(bmi_category), bmi_category == "BMI: <30 kg/m²")


bmi_drug_hba1c_predicted_south_asian <- analysis_primaryoutcome_with_bmi_south_asian %>%
  filter(!is.na(bmi_category), bmi_category != "Missing") %>%
  pivot_longer(
    cols = starts_with("pred."),
    names_to = "drug",
    values_to = "predicted_hba1c",
    names_prefix = "pred."
  ) %>%
  mutate(predicted_response = predicted_hba1c - prehba1c) %>%
  group_by(bmi_category, drug) %>%
  summarise(
    n = n(),
    response = mean(predicted_response, na.rm = TRUE),
    se = sd(predicted_response, na.rm = TRUE) / sqrt(sum(!is.na(predicted_response))),
    ci_low = response - 1.96 * se,
    ci_high = response + 1.96 * se,
    .groups = "drop"
  ) %>%
  mutate(
    ci_low = ifelse(ci_low > 0, 0, ci_low),
    ci_high = ifelse(ci_high > 0, 0, ci_high),
    type = "Predicted"
  )


# Combine observed and predicted
bmi_drug_hba1c_combined <- bind_rows(bmi_drug_hba1c_observed_south_asian, bmi_drug_hba1c_predicted_south_asian)

# Get total n for each BMI category
bmi_totals <- analysis_primaryoutcome_BMI %>%
  filter(!is.na(bmi_category), bmi_category == "BMI: <30 kg/m²", ethnicity == "South Asian") %>%
  group_by(bmi_category) %>%
  summarise(total_n = n(), .groups = "drop")

# Add total n to the combined data and create facet labels
bmi_drug_hba1c_combined <- bmi_drug_hba1c_combined %>%
  left_join(bmi_totals, by = "bmi_category") %>%
  mutate(
    facet_label = paste0(bmi_category, "\n(n=", prettyNum(total_n, big.mark=","), ")"),
    facet_label = factor(facet_label, levels = unique(facet_label[order(as.numeric(bmi_category))])),
    type = factor(type, levels = c("Observed", "Predicted"))
  )

## Plot side-by-side with observed and predicted
plot_bmi_side_by_side <- bmi_drug_hba1c_combined %>%
  ggplot(aes(x = drug, y = response, fill = drug)) +
  geom_col(aes(alpha = type), position = position_dodge(width = 0.75), width = 0.7, color = "black", size = 0.1) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high, group = type), 
                position = position_dodge(width = 0.75), 
                width = 0.3, linewidth = 0.6, color = "black") +
  scale_fill_manual(values = drug_colours_github, name = NULL, 
                   labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  scale_alpha_manual(values = c("Observed" = 1, "Predicted" = 0.5), name = NULL) +
  scale_x_discrete(labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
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
  ) +
  guides(
    fill = guide_legend(order = 1, nrow = 1),
    alpha = guide_legend(order = 2, nrow = 1)
  )

pdf("Outputs/03.bmi_drug_obs_pred_error_bar_south_asian_bmi_lt_30.pdf", width = 7, height = 4)
print(plot_bmi_side_by_side)
dev.off()





# Predicted optimal therapy #########################################


# Find optimal drug ----

rank1_optimal <- analysis_primaryoutcome %>%
  cateval::get_best_drugs(
    rank = 1,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("rank1"))


tolerance3_optimal <- analysis_primaryoutcome %>%
  cateval::get_best_drugs(
    tolerance = 3,
    column_names = paste0("pred.", c("DPP4", "GLP1", "SGLT2", "SU", "TZD")),
    final_var_name = "pred."
  ) %>%
  select(matches("within"))


# Breakdown of rank 1 optimal drug by bmi categories
# Use pre-imputation BMI categories and append model predictions
rank1_bmi_subgroups <- analysis_primaryoutcome_BMI %>%
  select(pated, bmi_category) %>%
  left_join(
    analysis_primaryoutcome %>% 
      select(pated) %>%
      cbind(rank1_optimal %>% select(pred.rank1_drug_name)),
    by = "pated"
  ) %>%
  mutate(
    bmi_category = factor(bmi_category, 
                         levels = c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²", "Missing"))
  ) %>%
  filter(!is.na(pred.rank1_drug_name)) %>%
  group_by(bmi_category, pred.rank1_drug_name) %>%
  summarise(
    n = n(),
    .groups = "drop"
  ) %>%
  group_by(bmi_category) %>%
  mutate(
    total_n = sum(n),
    proportion = n / total_n * 100
  ) %>%
  ungroup()

base_bmi_levels <- levels(rank1_bmi_subgroups$bmi_category)

overall_rank1 <- analysis_primaryoutcome %>%
  cbind(rank1_optimal %>% select(pred.rank1_drug_name)) %>%
  group_by(pred.rank1_drug_name) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(
    total_n = sum(n),
    proportion = n / total_n * 100,
    bmi_category = "Overall"
  )

rank1_bmi_subgroups <- bind_rows(rank1_bmi_subgroups, overall_rank1) %>%
  mutate(bmi_category = factor(bmi_category, levels = c(base_bmi_levels, "Overall")))

# Create table with BMI categories as columns and drug classes as rows
# Get total n for each BMI category
bmi_totals_table <- rank1_bmi_subgroups %>%
  select(bmi_category, total_n) %>%
  distinct()

rank1_table <- rank1_bmi_subgroups %>%
  mutate(
    n_percent = paste0(n, " (", sprintf("%.1f", proportion), "%)"),
    pred.rank1_drug_name = factor(pred.rank1_drug_name, 
                                   levels = c("SGLT2", "GLP1", "DPP4", "SU", "TZD"))
  ) %>%
  select(bmi_category, pred.rank1_drug_name, n_percent) %>%
  pivot_wider(
    names_from = bmi_category,
    values_from = n_percent,
    values_fill = "0 (0.0%)"
  ) %>%
  arrange(pred.rank1_drug_name) %>%
  rename(`Optimal therapy` = pred.rank1_drug_name)

# Create n row
n_row <- bmi_totals_table %>%
  mutate(n_formatted = as.character(total_n)) %>%
  select(bmi_category, n_formatted) %>%
  pivot_wider(
    names_from = bmi_category,
    values_from = n_formatted
  ) %>%
  mutate(`Optimal therapy` = "n", .before = 1)

# Combine n row with drug rows
rank1_table <- bind_rows(n_row, rank1_table)

# Export table
write.csv(rank1_table, "Outputs/03.optimal_drug_by_bmi_table.csv", row.names = FALSE)

# Plot of optimal drug by BMI category (excluding Missing)
plot_bmi_levels <- c("BMI: <30 kg/m²", "BMI: 30-<35 kg/m²", "BMI: 35-<40 kg/m²", "BMI: >=40 kg/m²")

plot_optimal_drug_bmi <- rank1_bmi_subgroups %>%
  filter(bmi_category != "Missing") %>%
  ggplot(aes(y = bmi_category, x = proportion, fill = pred.rank1_drug_name)) +
  geom_col(position = "stack", width = 0.7, color = "black", size = 0.1) + 
  scale_fill_manual(values = drug_colours_github, name = NULL, labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD"), drop = FALSE) +
  scale_y_discrete(limits = c(rev(plot_bmi_levels), "Overall")) +
  labs(
    x = "Proportion (%)",
    y = NULL
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom"
  )

pdf("Outputs/03.optimal_drug_by_bmi.pdf", width = 8, height = 5)
print(plot_optimal_drug_bmi)
dev.off()



