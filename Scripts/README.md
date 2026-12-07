# Analysis scripts

Per-script documentation for the EOT2D five-drug model analysis. See the
[repository README](../README.md) for study background, requirements and the
mapping from manuscript objects to output files.

## Run order

`01` defines the cohorts and must be run first. Scripts `02`–`08` each read those
cohorts, are independent of one another, and may be run in any order.

```
01.cohort_scripts.R   ──┬──► 02.outcomes_analysis.R
                        ├──► 03.outcomes_by_bmi_analysis.R
                        ├──► 04.model_calibration.R
                        ├──► 05.semaglutide.R
                        ├──► 06.adherence.R
                        ├──► 07.oestrogens.R
                        └──► 08.prescription_trends.R
```
