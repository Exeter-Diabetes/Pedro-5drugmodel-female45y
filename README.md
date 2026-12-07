# Precision-guided selection of glucose-lowering therapy in women of reproductive age with early-onset type 2 diabetes

Analysis code for a study applying a five-drug treatment-selection model to women
of reproductive age with early-onset type 2 diabetes (EOT2D) in UK primary care.

> **Precision-guided selection of glucose-lowering therapy in women of
> reproductive age with early-onset type 2 diabetes: a UK population-based
> cohort study.**
> Pedro Cardoso, Katie G. Young, Andrew P. McGovern, Georgia Weston,
> Laura C. Kusinski, Beverley M. Shields, John M. Dennis\*, Claire L. Meek\*
> (\*contributed equally).
>
> Corresponding author: Claire L. Meek (<cm881@leicester.ac.uk>)

---

## Overview

Women with EOT2D face high risks of adverse pregnancy outcomes, and most
pregnancies in this group are unplanned. Improving glycaemia and related
cardiometabolic risk factors therefore matters at a population level, not only
within formal pregnancy-planning care.

This study applies the previously developed and validated
[five-drug treatment-selection model](https://doi.org/10.1016/S0140-6736(24)02617-5)
(Dennis et al., *Lancet* 2025) to women aged 18 to under 45 initiating a
second-line glucose-lowering therapy. The model predicts an individual's 12-month
HbA<sub>1c</sub> response to each of five drug classes — DPP-4 inhibitors
(DPP4i), GLP-1 receptor agonists (GLP-1RA), SGLT2 inhibitors (SGLT2i),
sulfonylureas (SU) and thiazolidinediones (TZD) — and recommends the class
predicted to achieve the lowest absolute 12-month HbA<sub>1c</sub>.

The repository contains the R code that defines the study cohorts, describes
observed treatment outcomes, evaluates model calibration in this population, and
runs the secondary and sensitivity analyses reported in the manuscript.

---

## Repository structure

```
.
├── Scripts/        Analysis scripts, run in numbered order (01 → 08)
│   └── README.md   Detailed per-script documentation
├── LICENSE         GNU General Public License v3
└── README.md       This file
```

Neither the patient-level data nor the generated tables and figures are tracked
in this repository (see [Data availability](#data-availability)). The pre-fitted
model object is also untracked; see [Requirements](#requirements).

---

## Requirements

Analyses were run under **R 4.4.1**. Package versions used for the reported
results:

| Package                                             | Version | Used for                                     |
| --------------------------------------------------- | ------- | -------------------------------------------- |
| `tidyverse`                                       | 2.0.0   | Data manipulation and plotting               |
| [`cateval`](https://github.com/PM-Cardoso/cateval) | 2.2.0   | Treatment-benefit calibration and validation |
| `rms`                                             | 6.8.1   | Restricted cubic splines used by the model   |
| `mice`                                            | 3.17.0  | Multiple imputation of missing predictors    |
| `tableone`                                        | 0.13.2  | Baseline characteristics tables              |
| `patchwork`                                       | 1.3.2   | Multi-panel figure assembly                  |
| `viridis`                                         | 0.6.5   | Colour scales                                |

Install `cateval` with:

```r
remotes::install_github("PM-Cardoso/cateval")
```

---

## Data availability

Individual-level patient data cannot be shared under the CPRD licence. CPRD data
are available to researchers by application to CPRD
([https://cprd.com/data-access](https://cprd.com/data-access)). Code to define the CPRD cohorts is available at
[Exeter-Diabetes/CPRD-Cohort-scripts](https://github.com/Exeter-Diabetes/CPRD-Cohort-scripts/tree/main/03-Treatment-response-(MASTERMIND)).

---

## License

Released under the **GNU General Public License v3** — see [LICENSE](LICENSE).
