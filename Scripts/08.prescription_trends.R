# ============================================================================
# 08. Second-line prescribing trends over time
#
# Describes how second-line drug-class prescribing has changed over calendar
# time.
#
# Overall flow:
#   1. Load the cohort and restrict to second-line initiations.
#   2. Compute each drug class's share of initiations within calendar-time
#      intervals (e.g. annual).
#   3. Plot the trend over time.
#
# Produces:
#   - Figure of each drug class's share of second-line initiations over time
# ============================================================================

# Initial set-up ###########################################

# load libraries
library(tidyverse)
library(aurum)

# set up aurum
cprd = CPRDData$new(cprdEnv = "diabetes-jun2024", cprdConf = "~/.aurum.yaml")
analysis = cprd$analysis("mm")

# set up dataset
t2d_1stinstance <- t2d_1stinstance %>%
  analysis$cached("20260205_t2d_1stinstance")

## functions ----
is.integer64 <- function(x){
  class(x)=="integer64"
}

# Flow diagram: inclusion/exclusions ----
analysis = cprd$analysis("pedro_mm")
## Datasets

# Final cohort
analysis_females45y <- analysis_females45y %>%
  analysis$cached("analysis_female45y") %>%
  # select variables needed (to shorten the load time)
  select(
    patid, dstartdate, drug_substance, drug_class, drugline_all
  ) %>%
  collect() %>%
  mutate(patid=as.character(patid)) %>%
  mutate_if(is.integer64, as.integer) %>%
  # Filter for second-line initiations only
  filter(drugline_all == 2) %>%
  group_by(patid, dstartdate, drug_class) %>%
  mutate(row = 1:n()) %>%
  ungroup() %>%
  filter(row == 1) %>%
  select(-row)


# Prescription proportions by time interval ######################

# Define drug colours
drug_colours_github <- c(
  "SGLT2" = "#E69F00",
  "GLP1"= "#56B4E9",
  "SU" = "#CC79A7",
  "DPP4" = "#0072B2",
  "TZD" = "#D55E00"
)

# Define function to calculate proportions by time interval
# months_interval: number of months for each interval (e.g., 3 for quarterly, 6 for semi-annual, 12 for annual)
# start_date: analysis start date (default: 2019-01-01)
# end_date: analysis end date (default: 2023-12-31)

calculate_prescription_proportions <- function(data, months_interval = 3, start_date = as.Date("2019-01-01"), end_date = as.Date("2023-12-31")) {
  
  # Filter data to start date onwards and up to end date
  data_filtered <- data %>%
    filter(dstartdate >= start_date & dstartdate <= end_date)
  
  # Create time intervals
  data_with_intervals <- data_filtered %>%
    mutate(
      months_from_start = as.numeric(difftime(dstartdate, start_date, units = "days")) / (365.25/12),
      interval_num = floor(months_from_start / months_interval),
      interval_start = start_date + months(interval_num * months_interval),
      interval_end = interval_start + months(months_interval) - days(1),
      interval_label = paste0(
        format(interval_start, "%b-%Y"), 
        " to ", 
        format(interval_end, "%b-%Y")
      )
    )
  
  # Calculate proportions by interval and drug_class
  proportions_summary <- data_with_intervals %>%
    group_by(interval_label, interval_start, drug_class) %>%
    summarise(
      n = n(),
      .groups = "drop"
    ) %>%
    group_by(interval_label, interval_start) %>%
    mutate(
      total = sum(n),
      proportion = n / total,
      pct = proportion * 100
    ) %>%
    ungroup() %>%
    arrange(interval_start, drug_class) %>%
    select(interval_start, interval_label, drug_class, n, total, proportion, pct)
  
  return(proportions_summary)
}

# Example usage: Annual intervals (12 months)
prescriptions_annual <- calculate_prescription_proportions(
  analysis_females45y, 
  months_interval = 12, 
  start_date = as.Date("2019-01-01"),
  end_date = as.Date("2023-12-31")
)

# Visualize proportions over time - Annual (line plot)
p_annual <- prescriptions_annual %>%
  mutate(interval_start = as.Date(interval_start)) %>%
  ggplot(aes(x = interval_start, y = pct, color = drug_class, group = drug_class)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  scale_color_manual(values = drug_colours_github, name = "Drug Class", labels = c("SGLT2" = "SGLT2i", "GLP1" = "GLP-1RA", "DPP4" = "DPP4i", "SU" = "SU", "TZD" = "TZD")) +
  labs(
    title = "Proportion of Drug Class Initiations",
    subtitle = paste("Total: ", sum(prescriptions_annual$total)),
    x = "Year",
    y = "Second-line initiations (%)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "bottom",
    legend.title = element_blank()
  )

pdf("Outputs/08.prescription_proportions_annual.pdf", width = 5, height = 4)
print(p_annual)
dev.off()




