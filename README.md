# Precision glucose-lowering therapy in women with early-onset type 2 diabetes

Analysis code for the manuscript:

> **Precision-guided glucose-lowering therapy in women with early-onset type 2
> diabetes improves preconception cardiometabolic health.**
> Pedro Cardoso, Katie G. Young, Andrew P. McGovern, Georgia Weston,
> Laura C. Kusinski, Beverley M. Shields, John M. Dennis\*, Claire L. Meek\*
> (\*joint senior authors). *Diabetes Care* (under review).
> Corresponding author: Claire L. Meek (cm881@leicester.ac.uk).

## Background

Women with early-onset type 2 diabetes (EOT2D, diagnosed before age 40) face high
risks of adverse pregnancy outcomes, and most pregnancies are unplanned — so
improving glycaemia at the population level matters even outside formal pregnancy
planning. This study applies an established **five-drug treatment-selection
model** for type 2 diabetes to **women aged 18–45 initiating second-line
glucose-lowering therapy**, to ask whether precision-guided drug choice could
improve HbA1c and other cardiometabolic risk factors relevant to preconception
health.

The model predicts the 12-month HbA1c response to each of five second-line drug
classes — DPP-4 inhibitors (DPP4i), GLP-1 receptor agonists (GLP-1RA), SGLT2
inhibitors (SGLT2i), sulfonylureas (SU) and thiazolidinediones (TZD) — and
recommends, for each individual, the class predicted to give the largest HbA1c
reduction. This repository contains the R code that defines the study cohort,
describes treatment outcomes, validates the model in this population, and runs
the secondary analyses reported in the manuscript.

---

## Repository structure

```
.
├── Scripts/        Analysis scripts, run in numbered order (01 -> 08)
├── LICENSE         GNU General Public License v3
└── README.md
```

Scripts are run in order: `01` builds the study cohorts; `02`–`08` each read those
cohorts and produce one part of the analysis. Each script begins with a header
comment describing its step-by-step flow and what it produces. Generated tables
and figures are not included in this repository.

---

## Scripts

| Script | Purpose | Produces |
|--------|---------|----------|
| `01.cohort_scripts.R` | Define the study populations (main second-line cohort + a semaglutide-only cohort) and record the inclusion/exclusion counts. **Run first.** | Study cohorts; flow-diagram counts |
| `02.outcomes_analysis.R` | Cohort characteristics and observed 12-month outcomes by drug class (HbA1c change, target HbA1c, weight, blood pressure, discontinuation, DKA). | Characteristics table; outcome estimates; outcomes figure |
| `03.outcomes_by_bmi_analysis.R` | The drug-class outcome comparisons repeated within BMI subgroups. | Estimates by BMI × drug class; faceted figure |
| `04.model_calibration.R` | Core model evaluation: predicted vs observed benefit (overall + pairwise calibration), distribution of the model-recommended drug, and concordant vs discordant outcomes. | Calibration figures; optimal-therapy distribution; concordance outcome tables/figures |
| `05.semaglutide.R` | Sub-analysis of subcutaneous vs oral semaglutide (vs older GLP-1RA). | Characteristics by semaglutide type; response comparison; outcomes table/figure |
| `06.adherence.R` | Whether adherence (medication possession ratio) explains the predicted-vs-observed response gap; calibration stratified by adherence. | Observed-vs-predicted figures; calibration by adherence; MPR summary tables |
| `07.oestrogens.R` | Association of recent oestrogen exposure with HbA1c and weight response, overall and by drug class. | Effect estimates (console) |
| `08.prescription_trends.R` | Trends in the share of second-line initiations by drug class over time. | Prescribing-trend figure |

---

## Software

This analysis uses the [`cateval`](https://github.com/PM-Cardoso/cateval) R
package for the calibration and treatment-benefit calculations.

---

## Data availability

The patient-level data are not included in this repository. CPRD data are
available by application to the CPRD Independent Scientific Advisory Committee
(https://cprd.com/data-access). The code used to build the underlying treatment-
response cohorts is available at
https://github.com/Exeter-Diabetes/CPRD-Cohort-scripts/tree/main/03-Treatment-response-(MASTERMIND).

Because the individual-level data cannot be shared, the scripts here will not run
end-to-end without access to the prepared dataset; they are provided for
transparency and to document the exact analysis underlying the manuscript. Only
aggregate results (the tables and figures) are reportable.

---

## License

Released under the **GNU General Public License v3** — see [LICENSE](LICENSE).
