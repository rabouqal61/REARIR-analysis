# REARIR: analysis code

R code for the analyses of the REARIR study, a prospective multicentre cohort of ICU-acquired
infections in 40 intensive care units in seven African countries (3045 adults, November 2023 to
April 2024).

The study protocol and the statistical analysis plan (versions 1.0 and 1.1) are on the Open Science
Framework project of the study. This repository contains code only.

## Data

No patient-level data are included. De-identified individual participant data and a data
dictionary are available from the principal investigator upon reasonable request, after approval
of a methodologically sound proposal by the ethics committee and the national authorities of the
participating countries, and signature of a data access agreement.

The scripts expect two files at the root of the repository, supplied under that agreement:

- `bdd_anonymisee_reproduction.rds`: de-identified patient-level analysis dataset
- `bsi_centre.csv`: centre-level bloodstream-infection counts (scripts 04, 11 and 18)

## Running the analyses

Run every script from the repository root (`setwd()` to this folder).

```r
source("run_reproduction.R")   # scripts 03 to 08
```

`06_gcomp.R` uses 500 cluster bootstrap resamples by default; the published estimates use 5000.

Additional analyses are run individually, for example `Rscript analysis_scripts/09_multistate.R`.

| Script | Content |
|---|---|
| 00_setup.R | Paths, conventions, seed (20231101), helper functions; sources quality-checks.R |
| 02_preparation.R | Data preparation from the original case report form files (not distributed; documents the derivation of the analysis dataset) |
| 03_descriptive.R | Patient and centre characteristics |
| 04_densities.R | Incidence densities: pooled, DerSimonian–Laird, multilevel Poisson; device utilisation ratios |
| 05_cox.R | Cause-specific Cox models with time-dependent infection (ICU death, discharge alive) |
| 06_gcomp.R | Parametric g-computation of excess mortality and length of stay; stratified cluster bootstrap |
| 07_resistance.R | Resistance profiles (S, MDR, XDR/PDR) as time-dependent exposures; Fine–Gray |
| 08_sensitivity.R | Sensitivity analyses (multiple imputation, cut-points, country exclusion, admission diagnosis) |
| 09_multistate.R | Unadjusted illness–death model (Aalen–Johansen, etm), excess length of stay |
| 10_dur_regional.R | Device utilisation ratios by country and region |
| 11_subgroup_meta.R | Multilevel Poisson by region (North Africa, sub-Saharan Africa) |
| 12_unadjusted_cox.R | Fixed-exposure (naive) Cox model, for comparison |
| 13_cutpoint_sensitivity.R | Alternative cut-points for the time-dependent coefficient |
| 14_multilevel_density_components.R | Variance components and median rate ratios |
| 15_descriptive_infections.R | Descriptive tables of infection episodes |
| 16_sepsis.R | Severe sepsis or septic shock at diagnosis; model among infected patients |
| 17_multilevel_forest.R | Forest plots of centre-level densities |
| 18_sampling.R | Microbiological sampling intensity and recorded incidence |
| 19_additional_sensitivity.R | E-values for the excess mortality among infected patients; additional adjustment for admission diagnosis; fixed versus time-dependent exposure (requires the outputs of 06_gcomp.R) |
| make_table1.R, make_flowchart.R | Table 1 and study flow chart |
| quality-checks.R | Aggregate data checks (no row-level output) |

Package versions are listed in `R_packages.txt`.

## Licence

MIT (see `LICENSE`).
