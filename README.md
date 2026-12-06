# Swiss Volume Thresholds

This repository contains the R code used for cohort construction, hospital-volume calculation, mortality modelling, threshold estimation, bootstrap uncertainty analyses, and figure generation in the manuscript **"Defining minimum hospital volumes for cancer surgery: a comparison of mortality-based threshold criteria in a nationwide Swiss cohort"**, submitted for double-blind peer review.

The code includes:

- Construction of four nationwide cohorts of adults undergoing elective cancer surgery (colon resection, deep rectal resection, anatomical lung resection, and cystectomy)
- Hierarchical logistic models of mortality in hospital or within 90 days after discharge, with standardised mortality curves by annual hospital volume
- Implementation and comparison of two mortality-based threshold criteria: reference-risk thresholds and statistical plateau thresholds
- Hospital-level cluster bootstrap analyses of threshold and patient-classification uncertainty
- Comparison with selected Swiss policy benchmarks, sensitivity and influence analyses, and generation of manuscript tables and figures

## Usage

All analyses were conducted in R version 4.5.2. Scripts are organised in numbered folders according to their intended execution order. Shared functions used across the cohort-specific analyses are stored in `analysis_helpers`. Because the underlying administrative data are not publicly available, the code cannot be executed without authorised access to the original dataset.

## Structure

- `analysis_helpers/` – Shared helper functions used throughout the analyses, including model fitting, standardisation of mortality across hospital volumes, threshold identification, and bootstrap procedures.
- `01_data_cleaning/` – Data preparation, cohort construction for the four procedures, variable derivation, hospital-volume calculation, and application of the study eligibility criteria.
- `02a_colon/` – Mortality modelling, threshold estimation, bootstrap analyses, and sensitivity analyses for colon cancer resection.
- `02b_rectal/` – Mortality modelling, threshold estimation, bootstrap analyses, sensitivity analyses, and comparison with the national policy benchmark for deep rectal resection.
- `02c_lung/` – Mortality modelling, threshold estimation, bootstrap analyses, sensitivity analyses, and comparison with the cantonal policy benchmark for anatomical lung resection.
- `02d_cystectomy/` – Mortality modelling, threshold estimation, bootstrap analyses, sensitivity and influence analyses, and comparison with the national policy benchmark for cystectomy.
- `03_results_and_figures/` – Compilation of results across the four cohorts and generation of manuscript tables and figures.
- `README.md` – Repository overview, usage information, and data-availability statement.

## Data availability

The analyses use anonymised administrative hospital data provided by the Swiss Federal Statistical Office under a data-use agreement. These data are not publicly available, and access requires approval from the Swiss Federal Statistical Office. The authors are not permitted to distribute the individual-level data. No patient-level data are included in this repository.

> ⚠️ This repository contains the peer-review version of the analysis code. A citable, versioned release will be archived on Zenodo upon acceptance.
