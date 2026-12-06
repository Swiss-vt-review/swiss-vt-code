# Defining minimum hospital volumes for cancer surgery: a comparison of
# mortality-based threshold criteria in a nationwide Swiss cohort
# 03 Results and figures
# - Summarise main, bootstrap and sensitivity results.
# - Compare external benchmarks and export tables and figures.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lme4)
  library(splines)
  library(ggplot2)
  library(patchwork)
  library(officer)
  library(flextable)
})
if (!requireNamespace("svglite", quietly = TRUE)) {
  stop("Install svglite for the manuscript SVG figures.")
}

results_dir <- Sys.getenv("VOLUME_OUTPUT_DIR", unset = "results")
if (!nzchar(results_dir) || !dir.exists(results_dir)) {
  stop("Set VOLUME_OUTPUT_DIR to the directory containing the saved analysis results.")
}
output_dir <- results_dir
data_dir <- results_dir

# Additional analyses and tables

# Classification below reference-risk thresholds

cases_env <- new.env()
index_env <- new.env()

load(
  file.path(output_dir, "volume_cases.RData"),
  envir = cases_env
)

load(
  file.path(output_dir, "volume_index.RData"),
  envir = index_env
)

stopifnot(
  exists("volume_cases", envir = cases_env, inherits = FALSE),
  exists("volume_index", envir = index_env, inherits = FALSE)
)

cohorts <- c("colon", "rectal", "lung", "cystectomy")
reference_thresholds <- bind_rows(lapply(cohorts, function(cohort_name) {
  summary <- readRDS(file.path(
    results_dir, paste0(cohort_name, "_threshold_uncertainty_summary.rds")
  )) %>% filter(method == "Reference risk")
  classification <- readRDS(file.path(
    results_dir, paste0(cohort_name, "_classification_uncertainty.rds")
  ))
  stopifnot(nrow(summary) == 1L, is.finite(summary$original_threshold),
            summary$original_threshold == classification$original_threshold,
            summary$n_identified == classification$n_reference_identified)
  tibble(cohort = cohort_name, reference_threshold = summary$original_threshold)
}))
reference_by_cohort <- setNames(reference_thresholds$reference_threshold,
                               reference_thresholds$cohort)
stopifnot(identical(as.integer(reference_by_cohort), c(43L, 24L, 85L, 18L)))

# Hospital-years: all qualifying elective admissions before index selection

classification_hospital_years <- cases_env$volume_cases %>%
  filter(
    as.character(admission_type) == "2",
    cohort %in% reference_thresholds$cohort
  ) %>%
  count(hospital_id, year, cohort, name = "volume") %>%
  left_join(reference_thresholds, by = "cohort") %>%
  mutate(
    below_reference = volume < reference_threshold
  )

stopifnot(
  !anyNA(classification_hospital_years$reference_threshold),
  !anyNA(classification_hospital_years$hospital_id),
  !anyNA(classification_hospital_years$year)
)

hospital_year_summary <- classification_hospital_years %>%
  group_by(cohort, reference_threshold) %>%
  summarise(
    n_hospital_years = n(),
    n_hospital_years_below = sum(below_reference),
    pct_hospital_years_below =
      100 * mean(below_reference),
    .groups = "drop"
  )

# Patients: index-admission outcome cohort

classification_patients <- index_env$volume_index %>%
  filter(cohort %in% reference_thresholds$cohort) %>%
  select(cohort, patient_id, hospital_id, year, volume) %>%
  left_join(reference_thresholds, by = "cohort") %>%
  mutate(
    below_reference = volume < reference_threshold
  )

stopifnot(
  !anyNA(classification_patients$volume),
  !anyNA(classification_patients$reference_threshold),
  !anyNA(classification_patients$patient_id),
  !anyDuplicated(
    classification_patients[c("cohort", "patient_id")]
  )
)

# Verify that assigned index volumes agree with the reconstructed exposure.
volume_agreement <- classification_patients %>%
  transmute(
    cohort,
    hospital_id = as.character(hospital_id),
    year = as.character(year),
    index_volume = volume
  ) %>%
  left_join(
    classification_hospital_years %>%
      transmute(
        cohort,
        hospital_id = as.character(hospital_id),
        year = as.character(year),
        reconstructed_volume = volume
      ),
    by = c("cohort", "hospital_id", "year")
  )

stopifnot(
  !anyNA(volume_agreement$reconstructed_volume),
  all(
    volume_agreement$index_volume ==
      volume_agreement$reconstructed_volume
  )
)

# Cystectomy volume gap between the lower-volume group and the high-volume hospital.
cystectomy_volumes <- sort(unique(classification_hospital_years$volume[
  classification_hospital_years$cohort == "cystectomy"
]))
stopifnot(any(cystectomy_volumes <= 40), any(cystectomy_volumes > 40))
gap_lower <- max(cystectomy_volumes[cystectomy_volumes <= 40]) + 1L
gap_upper <- min(cystectomy_volumes[cystectomy_volumes > 40]) - 1L
stopifnot(gap_lower <= gap_upper)
gap_label <- sprintf("%d–%d", gap_lower, gap_upper)

patient_summary <- classification_patients %>%
  group_by(cohort, reference_threshold) %>%
  summarise(
    n_patients = n(),
    n_patients_below = sum(below_reference),
    pct_patients_below = 100 * mean(below_reference),
    .groups = "drop"
  )

reference_classification_summary <- hospital_year_summary %>%
  left_join(
    patient_summary,
    by = c("cohort", "reference_threshold")
  ) %>%
  arrange(match(cohort, reference_thresholds$cohort))

reference_classification_summary %>%
  mutate(
    across(starts_with("pct_"), ~ round(.x, 1))
  ) %>%
  print(n = Inf, width = 160)

reference_classification_table <- reference_classification_summary %>%
  transmute(
    Procedure = recode(
      cohort,
      colon = "Colon",
      rectal = "Rectal",
      lung = "Lung",
      cystectomy = "Cystectomy"
    ),
    `Reference threshold` = reference_threshold,
    `Hospital-years, n` = n_hospital_years,
    `Hospital-years below threshold, n (%)` = sprintf(
      "%s (%.1f%%)",
      format(n_hospital_years_below, big.mark = ",", trim = TRUE),
      pct_hospital_years_below
    ),
    `Index patients, n` = n_patients,
    `Index patients below threshold, n (%)` = sprintf(
      "%s (%.1f%%)",
      format(n_patients_below, big.mark = ",", trim = TRUE),
      pct_patients_below
    )
  )

print(reference_classification_table, n = Inf, width = 160)

save(
  reference_thresholds,
  reference_classification_summary,
  reference_classification_table,
  file = file.path(
    output_dir, "reference_threshold_classification.RData"
  )
)

write.csv(
  reference_classification_table,
  file = file.path(
    output_dir, "reference_threshold_classification.csv"
  ),
  row.names = FALSE
)

cystectomy_env <- new.env()

load(
  file.path(output_dir, "cystectomy_model.RData"),
  envir = cystectomy_env
)

original_data <- cystectomy_env$cystectomy_data
original_model <- cystectomy_env$cystectomy_model

high_volume_hospital <- original_data %>%
  filter(volume > 40) %>%
  distinct(hospital_id) %>%
  pull(hospital_id) %>%
  as.character()

stopifnot(length(high_volume_hospital) == 1L)

cystectomy_influence_counts <- original_data %>%
  mutate(
    analysis_group = if_else(
      as.character(hospital_id) == high_volume_hospital,
      "Excluded hospital",
      "Remaining hospitals"
    )
  ) %>%
  group_by(analysis_group) %>%
  summarise(
    n_patients = n(),
    n_hospitals = n_distinct(hospital_id),
    n_hospital_years = n_distinct(hospital_id, year),
    deaths_90 = sum(death_90),
    mortality_90_pct = round(100 * mean(death_90), 2),
    min_volume = min(volume),
    max_volume = max(volume),
    .groups = "drop"
  )

print(cystectomy_influence_counts, width = 120)

# Retain the original spline knots and boundary knots

original_frame <- model.frame(original_model)

extract_spline_spec <- function(variable) {

  term_name <- paste0("splines::ns(", variable, ", df = 3)")
  basis <- original_frame[[term_name]]

  if (is.null(basis) || !inherits(basis, "ns")) {
    stop("Original spline basis not found: ", term_name)
  }

  list(
    knots = attr(basis, "knots"),
    Boundary.knots = attr(basis, "Boundary.knots")
  )
}

volume_spec <- extract_spline_spec("log_volume")
age_spec <- extract_spline_spec("age_mid")
eci_spec <- extract_spline_spec("eci")

cystectomy_without_high_data <- original_data %>%
  filter(
    as.character(hospital_id) != high_volume_hospital
  ) %>%
  droplevels()

stopifnot(
  nrow(cystectomy_without_high_data) > 0L,
  n_distinct(cystectomy_without_high_data$hospital_id) ==
    n_distinct(original_data$hospital_id) - 1L
)

# Refit with identical spline specifications

cystectomy_without_high_model <- glmer(
  death_90 ~
    splines::ns(
      log_volume,
      knots = volume_spec$knots,
      Boundary.knots = volume_spec$Boundary.knots
    ) +
    splines::ns(
      age_mid,
      knots = age_spec$knots,
      Boundary.knots = age_spec$Boundary.knots
    ) +
    splines::ns(
      eci,
      knots = eci_spec$knots,
      Boundary.knots = eci_spec$Boundary.knots
    ) +
    gender +
    year_factor +
    (1 | hospital_id),
  data = cystectomy_without_high_data,
  family = binomial("logit"),
  nAGQ = 1L,
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000),
    check.rankX = "stop.deficient"
  )
)

summary(cystectomy_without_high_model)

cystectomy_without_high_model@optinfo$conv$lme4$messages
isSingular(cystectomy_without_high_model, tol = 1e-4)
influence_messages <- unlist(cystectomy_without_high_model@optinfo$conv$lme4$messages,
                             use.names = FALSE)
stopifnot(all(cystectomy_without_high_model@optinfo$conv$opt == 0),
          !any(!grepl("boundary.*singular", influence_messages, ignore.case = TRUE)))

# Restrict subsequent curve comparisons to overlapping observed volumes

cystectomy_influence_range <- c(
  lower = max(
    cystectomy_env$cystectomy_search_range[["lower"]],
    min(cystectomy_without_high_data$volume)
  ),
  upper = min(
    cystectomy_env$cystectomy_search_range[["upper"]],
    max(cystectomy_without_high_data$volume)
  )
)

print(cystectomy_influence_range)

save(
  high_volume_hospital,
  cystectomy_influence_counts,
  cystectomy_without_high_data,
  cystectomy_without_high_model,
  cystectomy_influence_range,
  volume_spec,
  age_spec,
  eci_spec,
  file = file.path(
    output_dir,
    "cystectomy_influence_without_high_hospital.RData"
  )
)

# Figure S2: compare cystectomy curves on the same patient population

comparison_population <- cystectomy_without_high_data

comparison_grid <- seq.int(
  cystectomy_influence_range[["lower"]],
  cystectomy_influence_range[["upper"]]
)

# Gaussian quadrature

n_quad <- 30L
J <- matrix(0, n_quad, n_quad)

J[cbind(seq_len(n_quad - 1L), 2:n_quad)] <-
  sqrt(seq_len(n_quad - 1L))

quadrature <- eigen(J + t(J), symmetric = TRUE)
quad_nodes <- quadrature$values
quad_weights <- quadrature$vectors[1L, ]^2

# Standardised risk from either model

standardised_risk <- function(model, population, volume) {

  newdata <- population
  newdata$volume <- volume
  newdata$log_volume <- log(volume)

  eta <- as.numeric(predict(
    model,
    newdata = newdata,
    type = "link",
    re.form = NA,
    allow.new.levels = TRUE
  ))

  hospital_sd <- unname(getME(model, "theta"))
  stopifnot(length(hospital_sd) == 1L)

  risk <- sum(vapply(
    seq_along(quad_nodes),
    function(k) {
      quad_weights[k] *
        mean(plogis(eta + hospital_sd * quad_nodes[k]))
    },
    numeric(1)
  ))

  risk
}

cystectomy_influence_curve <- tibble(
  volume = comparison_grid,
  risk_full = vapply(
    comparison_grid,
    function(v) standardised_risk(
      original_model, comparison_population, v
    ),
    numeric(1)
  ),
  risk_without_high = vapply(
    comparison_grid,
    function(v) standardised_risk(
      cystectomy_without_high_model, comparison_population, v
    ),
    numeric(1)
  )
) %>%
  mutate(
    difference_pp = 100 * (risk_without_high - risk_full)
  )

cystectomy_influence_plot <- ggplot(
  cystectomy_influence_curve,
  aes(x = volume)
) +
  geom_line(
    aes(y = 100 * risk_full, colour = "All hospitals"),
    linewidth = 0.9
  ) +
  geom_line(
    aes(
      y = 100 * risk_without_high,
      colour = "Highest-volume hospital excluded"
    ),
    linewidth = 0.9,
    linetype = "dashed"
  ) +
  scale_colour_manual(
    values = c(
      "All hospitals" = "#2864B4",
      "Highest-volume hospital excluded" = "#C46A24"
    )
  ) +
  labs(
    title = "Cystectomy: influence of the highest-volume hospital",
    x = "Annual hospital volume",
    y = "Adjusted mortality (%)",
    colour = NULL,
    caption = paste(
      sprintf("Both models standardised to the same %s remaining patients.",
              format(nrow(comparison_population), big.mark = ",", trim = TRUE)),
      "Original spline knots retained; point estimates shown.",
      sep = "\n"
    )
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")

print(cystectomy_influence_plot)

cystectomy_influence_curve %>%
  filter(volume %in% c(1, 5, 10, 15, 18, 20, 25, 30, 31)) %>%
  transmute(
    volume,
    risk_full_pct = round(100 * risk_full, 3),
    risk_without_high_pct = round(100 * risk_without_high, 3),
    difference_pp = round(difference_pp, 3)
  ) %>%
  print(n = Inf, width = 120)

cystectomy_influence_curve %>%
  summarise(
    max_absolute_difference_pp = max(abs(difference_pp)),
    volume_at_max_difference =
      volume[which.max(abs(difference_pp))]
  ) %>%
  print()

ggsave(
  file.path(output_dir, "Cystectomy_hospital_influence.png"),
  plot = cystectomy_influence_plot,
  width = 9, height = 5.5, dpi = 300
)

save(
  cystectomy_influence_curve,
  cystectomy_influence_plot,
  cystectomy_influence_range,
  file = file.path(
    output_dir, "cystectomy_influence_curve_comparison.RData"
  )
)

# Reference thresholds on the common population and volume range

# Patient weights at observed volumes among the remaining patients.
remaining_volume_weights <- comparison_population %>%
  count(volume, name = "n_patients")

influence_reference_data <- cystectomy_influence_curve %>%
  left_join(remaining_volume_weights, by = "volume") %>%
  mutate(n_patients = coalesce(n_patients, 0L))

stopifnot(
  sum(influence_reference_data$n_patients) ==
    nrow(comparison_population)
)

reference_full_common <- with(
  influence_reference_data,
  weighted.mean(risk_full, n_patients)
)

reference_without_high <- with(
  influence_reference_data,
  weighted.mean(risk_without_high, n_patients)
)

find_reference_threshold <- function(volume, risk, benchmark) {

  ord <- order(volume)
  volume <- volume[ord]
  risk <- risk[ord]

  sustained_below <- rev(
    cumprod(as.integer(rev(risk < benchmark)))
  ) == 1L

  if (any(sustained_below)) {
    min(volume[sustained_below])
  } else {
    NA_integer_
  }
}

cystectomy_influence_thresholds <- tibble(
  model = c(
    "Full model, remaining population",
    "Highest-volume hospital excluded"
  ),
  reference_risk_pct = 100 * c(
    reference_full_common,
    reference_without_high
  ),
  reference_threshold = c(
    find_reference_threshold(
      cystectomy_influence_curve$volume,
      cystectomy_influence_curve$risk_full,
      reference_full_common
    ),
    find_reference_threshold(
      cystectomy_influence_curve$volume,
      cystectomy_influence_curve$risk_without_high,
      reference_without_high
    )
  ),
  search_lower = min(comparison_grid),
  search_upper = max(comparison_grid)
) %>%
  mutate(identifiable = !is.na(reference_threshold))

print(cystectomy_influence_thresholds, width = 120)

save(
  cystectomy_influence_thresholds,
  reference_full_common,
  reference_without_high,
  file = file.path(
    output_dir,
    "cystectomy_influence_reference_thresholds.RData"
  )
)

# Cystectomy bootstrap coverage (Table S5)
coverage <- readRDS(file.path(results_dir, "cystectomy_threshold_coverage_diagnostic.rds"))
locations <- readRDS(file.path(results_dir, "cystectomy_threshold_location_diagnostic.rds"))
coverage_detail <- locations$replicate_details
stopifnot(nrow(coverage_detail) == 1000L,
          !anyNA(coverage_detail$search_range_within_sample))
n_incomplete <- sum(!coverage_detail$search_range_within_sample)
n_plateau <- sum(coverage_detail$plateau_identified)
n_plateau_outside <- sum(coverage_detail$plateau_identified &
  coverage_detail$plateau_contrast_location == "Threshold contrast extends outside observed range")
n_plateau_incomplete <- sum(coverage_detail$plateau_identified &
  !coverage_detail$search_range_within_sample &
  coverage_detail$plateau_contrast_location == "Threshold contrast within observed range")
write.csv(coverage, file.path(results_dir, "Table_S5_coverage.csv"), row.names = FALSE)
write.csv(bind_rows(
  mutate(locations$reference, method = "Reference risk", location = reference_location) %>% select(-reference_location),
  mutate(locations$plateau, method = "Statistical plateau", location = plateau_contrast_location) %>% select(-plateau_contrast_location)
), file.path(results_dir, "Table_S5_threshold_location.csv"), row.names = FALSE)

# Below-threshold and below-reference-risk overlap
risk_overlap <- bind_rows(lapply(c("lung", "cystectomy"), function(cohort_name) {
  x <- readRDS(file.path(results_dir, paste0(cohort_name,
    "_below_threshold_and_reference_risk_summary.rds")))
  stopifnot(nrow(x) == 1L,
            x$reference_volume_threshold == reference_by_cohort[[cohort_name]])
  mutate(x, cohort = cohort_name, .before = 1)
}))
write.csv(risk_overlap, file.path(results_dir, "below_threshold_and_reference_risk_summary.csv"),
          row.names = FALSE)

# Combined main-results table

cohorts <- c("colon", "rectal", "lung", "cystectomy")

procedure_labels <- c(
  colon = "Colon",
  rectal = "Rectal",
  lung = "Lung",
  cystectomy = "Cystectomy"
)

volume_main_results <- bind_rows(lapply(cohorts, function(cohort_name) {

  threshold_summary <- readRDS(
    file.path(
      results_dir,
      paste0(cohort_name, "_threshold_uncertainty_summary.rds")
    )
  ) %>%
    filter(method == "Reference risk")

  classification <- readRDS(
    file.path(
      results_dir,
      paste0(cohort_name, "_classification_uncertainty.rds")
    )
  )

  patient_summary <- classification$summary %>%
    filter(population == "Index patients")

  stopifnot(
    nrow(threshold_summary) == 1L,
    nrow(patient_summary) == 1L,
    threshold_summary$n_identified ==
      classification$n_reference_identified
  )

  tibble(
    cohort = cohort_name,
    procedure = unname(procedure_labels[cohort_name]),
    reference_threshold = threshold_summary$original_threshold,
    threshold_lower = threshold_summary$lower_95,
    threshold_upper = threshold_summary$upper_95,
    n_attempted = threshold_summary$n_attempted,
    n_fit_ok = threshold_summary$n_evaluable,
    n_reference_identified = threshold_summary$n_identified,
    reference_identified_pct =
      100 * n_reference_identified / n_fit_ok,
    n_patients = patient_summary$n_total,
    n_patients_below = patient_summary$original_n_below,
    pct_patients_below = 100 * n_patients_below / n_patients,
    patient_pct_lower = patient_summary$lower_95_pct,
    patient_pct_upper = patient_summary$upper_95_pct
  )
}))

format_n <- function(x) {
  formatC(x, format = "d", big.mark = ",")
}

volume_main_table <- volume_main_results %>%
  transmute(
    Procedure = procedure,

    `Reference threshold` = reference_threshold,

    `Threshold: conditional 95% interval` = sprintf(
      "%.1f–%.1f", threshold_lower, threshold_upper
    ),

    `Reference identified, n/N (%)` = sprintf(
      "%s/%s (%.1f%%)",
      format_n(n_reference_identified),
      format_n(n_fit_ok),
      reference_identified_pct
    ),

    `Index patients below threshold, n/N (%)` = sprintf(
      "%s/%s (%.1f%%)",
      format_n(n_patients_below),
      format_n(n_patients),
      pct_patients_below
    ),

    `Patient percentage: conditional 95% interval` = sprintf(
      "%.1f–%.1f%%", patient_pct_lower, patient_pct_upper
    )
  )

print(volume_main_table, width = 180)

volume_main_ft <- flextable(volume_main_table) %>%
  set_caption(
    "Reference-risk thresholds and classification uncertainty"
  ) %>%
  theme_booktabs() %>%
  font(fontname = "Arial", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header") %>%
  align(j = 1, align = "left", part = "all") %>%
  align(j = 2:6, align = "center", part = "all") %>%
  valign(valign = "center", part = "all") %>%
  add_footer_lines(values = c(
    paste(
      "Thresholds represent annual qualifying elective admissions per",
      "hospital. Annual volume includes all eligible admissions before",
      "index selection; patient counts include the first eligible",
      "admission per patient within each cohort."
    ),
    paste(
      "Each cohort had 1,000 hospital-level bootstrap attempts.",
      "N in the reference-identification column denotes successful fits.",
      "Intervals are 2.5th–97.5th bootstrap percentiles conditional on",
      "an identifiable reference threshold."
    ),
    paste(
      "Below threshold means volume strictly less than the threshold.",
      "Patient point estimates use the original threshold.",
      "Classification intervals apply bootstrap thresholds to the fixed",
      "original population. Below-threshold classification does not",
      "indicate inadequate care or regulatory non-compliance."
    ),
    paste(
      "No statistical plateau was identified in any original analysis.",
      "For cystectomy, the fixed search range exceeded the sampled volume",
      sprintf("range in %d bootstrap replicates; these replicates remain included", n_incomplete),
      "when the reference threshold was identifiable.",
      "Coverage diagnostics are reported separately."
    )
  )) %>%
  fontsize(size = 8, part = "footer") %>%
  align(align = "left", part = "footer") %>%
  autofit() %>%
  set_table_properties(layout = "autofit", width = 1)

volume_main_ft

saveRDS(
  list(
    results = volume_main_results,
    display_table = volume_main_table,
    flextable = volume_main_ft
  ),
  file = file.path(results_dir, "volume_main_results_table.rds")
)

flextable::save_as_docx(
  `Main results` = volume_main_ft,
  path = file.path(results_dir, "volume_main_results_table.docx"),
  pr_section = officer::prop_section(
    page_size = officer::page_size(orient = "landscape"),
    page_margins = officer::page_mar(
      top = 0.6, bottom = 0.6,
      left = 0.6, right = 0.6
    )
  )
)

# Combined supplementary bootstrap tables

cohorts <- c("colon", "rectal", "lung", "cystectomy")

procedure_labels <- c(
  colon = "Colon",
  rectal = "Rectal",
  lung = "Lung",
  cystectomy = "Cystectomy"
)

format_n <- function(x) {
  formatC(as.integer(x), format = "d", big.mark = ",")
}

volume_supp_results <- bind_rows(lapply(cohorts, function(cohort_name) {

  boot <- readRDS(file.path(
    results_dir,
    paste0(cohort_name, "_bootstrap_1000.rds")
  ))$results

  plateau <- readRDS(file.path(
    results_dir,
    paste0(cohort_name, "_threshold_uncertainty_summary.rds")
  )) %>%
    filter(method == "Statistical plateau")

  hospital_years <- readRDS(file.path(
    results_dir,
    paste0(cohort_name, "_classification_uncertainty.rds")
  ))$summary %>%
    filter(population == "Hospital-years")

  stopifnot(
    nrow(boot) == 1000L,
    !anyDuplicated(boot$replicate),
    nrow(plateau) == 1L,
    nrow(hospital_years) == 1L
  )

  tibble(
    cohort = cohort_name,
    Procedure = unname(procedure_labels[cohort_name]),
    n_attempted = nrow(boot),
    n_fit_ok = sum(boot$fit_status %in% "ok"),
    n_fit_failed = sum(!boot$fit_status %in% "ok"),
    n_variance_boundary = sum(
      boot$fit_status %in% "ok" &
        boot$plateau_status %in% "variance_boundary"
    ),
    n_plateau_evaluable = sum(
      boot$fit_status %in% "ok" &
        boot$plateau_status %in% c("identified", "not_identified")
    ),
    n_plateau_identified = sum(
      boot$fit_status %in% "ok" &
        boot$plateau_status %in% "identified"
    ),
    n_plateau_not_identified = sum(
      boot$fit_status %in% "ok" &
        boot$plateau_status %in% "not_identified"
    ),
    plateau_median = plateau$median_threshold,
    plateau_lower = plateau$lower_95,
    plateau_upper = plateau$upper_95,
    n_hospital_years = hospital_years$n_total,
    n_hospital_years_below = hospital_years$original_n_below,
    hospital_year_pct_lower = hospital_years$lower_95_pct,
    hospital_year_pct_upper = hospital_years$upper_95_pct
  )
}))

# Table S3: bootstrap fitting and plateau evaluability.
bootstrap_status_table <- volume_supp_results %>%
  transmute(
    Procedure,
    Attempts = n_attempted,
    `Successful fits` = n_fit_ok,
    `Fit failures` = n_fit_failed,
    `Variance boundary` = n_variance_boundary,
    `Plateau evaluable` = n_plateau_evaluable,
    `Plateau identified` = n_plateau_identified,
    `Plateau not identified` = n_plateau_not_identified
  )

# Table S4: conditional plateau distributions.
plateau_distribution_table <- volume_supp_results %>%
  transmute(
    Procedure,
    `Original plateau` = "Not identified",
    `Identified / evaluable, n/N (%)` = sprintf(
      "%s/%s (%.1f%%)",
      format_n(n_plateau_identified),
      format_n(n_plateau_evaluable),
      100 * n_plateau_identified / n_plateau_evaluable
    ),
    `Conditional median` = plateau_median,
    `Conditional 95% percentile interval` = sprintf(
      "%.1f–%.1f", plateau_lower, plateau_upper
    )
  )

# Table S7: hospital-year classification below reference thresholds.
hospital_year_table <- volume_supp_results %>%
  mutate(
    reference_threshold = unname(reference_by_cohort[cohort])
  ) %>%
  transmute(
    Procedure,
    `Reference threshold` = reference_threshold,
    `Hospital-years below, n/N (%)` = sprintf(
      "%s/%s (%.1f%%)",
      format_n(n_hospital_years_below),
      format_n(n_hospital_years),
      100 * n_hospital_years_below / n_hospital_years
    ),
    `Percentage: conditional 95% interval` = sprintf(
      "%.1f–%.1f%%",
      hospital_year_pct_lower,
      hospital_year_pct_upper
    )
  )

make_supp_ft <- function(data, caption, notes) {
  flextable(data) %>%
    set_caption(caption) %>%
    theme_booktabs() %>%
    font(fontname = "Arial", part = "all") %>%
    fontsize(size = 9, part = "all") %>%
    bold(part = "header") %>%
    align(align = "center", part = "all") %>%
    align(j = 1, align = "left", part = "all") %>%
    valign(valign = "center", part = "all") %>%
    add_footer_lines(values = notes) %>%
    fontsize(size = 8, part = "footer") %>%
    align(align = "left", part = "footer") %>%
    autofit() %>%
    set_table_properties(layout = "autofit", width = 1)
}

bootstrap_status_ft <- make_supp_ft(
  bootstrap_status_table,
  "Bootstrap fitting and plateau evaluability",
  paste(
    "Variance-boundary replicates are successful model fits but are not",
    "evaluable for plateau estimation under the implemented procedure.",
    "They are distinct from evaluable replicates with no identified plateau.",
    "Fit failures are reported separately."
  )
)

plateau_distribution_ft <- make_supp_ft(
  plateau_distribution_table,
  "Plateau identification and conditional threshold distributions",
  c(
    paste(
      "No plateau was identified in any original analysis.",
      "Medians and percentile intervals include only replicates with an",
      "identified plateau; they are not plateau estimates for the original",
      "analysis. Denominators exclude fits failing convergence checks and",
      "replicates not evaluable for plateau estimation."
    ),
    paste(
      sprintf("Cystectomy: in %d of %d identified plateaus, the threshold-defining",
              n_plateau_outside, n_plateau),
      "ten-admission contrast extended beyond the sampled volume range.",
      sprintf("A further %d had an in-range threshold contrast but incomplete",
              n_plateau_incomplete),
      "coverage of the remaining search range. The conditional distribution",
      "therefore includes estimates dependent on extrapolation."
    )
  )
)

hospital_year_ft <- make_supp_ft(
  hospital_year_table,
  "Hospital-years below reference-risk thresholds",
  c(
    paste(
      "Hospital-years are defined from all qualifying elective admissions",
      "before index selection. Below means strictly less than the threshold.",
      "Point estimates use the original reference threshold."
    ),
    paste(
      "Intervals apply identifiable bootstrap reference thresholds to the",
      "fixed original hospital-year population. They are conditional on",
      "reference-threshold identifiability. Cystectomy results include",
      "replicates lacking full coverage of the fixed search range."
    )
  )
)

saveRDS(
  list(
    numerical_results = volume_supp_results,
    bootstrap_status = bootstrap_status_table,
    plateau_distribution = plateau_distribution_table,
    hospital_year_classification = hospital_year_table
  ),
  file = file.path(
    results_dir, "volume_supplement_bootstrap_tables.rds"
  )
)

flextable::save_as_docx(
  `Bootstrap status` = bootstrap_status_ft,
  `Plateau distributions` = plateau_distribution_ft,
  `Hospital-year classification` = hospital_year_ft,
  path = file.path(
    results_dir, "volume_supplement_bootstrap_tables.docx"
  ),
  pr_section = officer::prop_section(
    page_size = officer::page_size(orient = "landscape"),
    page_margins = officer::page_mar(
      top = 0.6, bottom = 0.6,
      left = 0.6, right = 0.6
    )
  )
)

print(bootstrap_status_table, width = 160)
print(plateau_distribution_table, width = 160)
print(hospital_year_table, width = 160)

# Supplement table: sensitivity to the mortality window

procedure_labels <- c(
  colon = "Colon",
  rectal = "Rectal",
  lung = "Lung",
  cystectomy = "Cystectomy"
)

outcome_window_results <- bind_rows(
  lapply(names(procedure_labels), function(cohort_name) {

    main <- readRDS(file.path(
      results_dir,
      paste0(cohort_name, "_threshold_uncertainty_summary.rds")
    ))

    if ("coverage_group" %in% names(main)) {
      main <- main %>%
        filter(coverage_group == "All replicates")
    }

    sensitivity <- readRDS(file.path(
      results_dir,
      paste0(cohort_name, "_30_threshold_results.rds")
    ))

    reference_90 <- main %>%
      filter(method == "Reference risk")

    plateau_90 <- main %>%
      filter(method == "Statistical plateau")

    stopifnot(
      nrow(reference_90) == 1L,
      nrow(plateau_90) == 1L
    )

    tibble(
      cohort = cohort_name,
      procedure = unname(procedure_labels[cohort_name]),
      reference_90 = reference_90$original_threshold,
      reference_30 = sensitivity$reference_threshold,
      change = reference_30 - reference_90,
      plateau_90 = plateau_90$original_threshold,
      plateau_30 = sensitivity$plateau_threshold,
      plateau_30_status = sensitivity$plateau_status,
      reference_risk_30_pct = sensitivity$reference_risk_pct
    )
  })
)

outcome_window_table <- outcome_window_results %>%
  transmute(
    Procedure = procedure,
    `Reference threshold: 90 days` = reference_90,
    `Reference threshold: 30 days` = reference_30,
    `Change: 30 minus 90 days` = sprintf("%+d", change),
    `Plateau: 90 days` = if_else(
      is.na(plateau_90),
      "Not identifiable",
      as.character(plateau_90)
    ),
    `Plateau: 30 days` = case_when(
      plateau_30_status == "identified" ~ as.character(plateau_30),
      plateau_30_status == "not_identified" ~ "Not identifiable",
      TRUE ~ paste("Not evaluable:", plateau_30_status)
    )
  )

print(outcome_window_table, width = Inf)

outcome_window_ft <- flextable(outcome_window_table) %>%
  theme_booktabs() %>%
  fontsize(size = 10, part = "all") %>%
  bold(part = "header") %>%
  align(j = 2:6, align = "center", part = "all") %>%
  valign(valign = "top", part = "all") %>%
  add_footer_lines(values = c(
    paste(
      "Both outcomes include death during the index hospitalisation",
      "or within the specified number of days after discharge."
    ),
    paste(
      "Thresholds are annual hospital volumes. Cohorts, adjustment variables,",
      "spline specifications and threshold-search ranges were unchanged.",
      "The plateau contrast used an increment of 10 annual cases."
    ),
    paste(
      "Results are point estimates from the original cohorts.",
      "Separate bootstrap intervals were not calculated for the 30-day analysis."
    )
  )) %>%
  fontsize(size = 9, part = "footer") %>%
  set_table_properties(layout = "autofit", width = 1)

saveRDS(
  outcome_window_results,
  file.path(results_dir, "outcome_window_sensitivity_summary.rds")
)

save_as_docx(
  `Sensitivity to the mortality outcome window` =
    outcome_window_ft,
  path = file.path(
    results_dir,
    "outcome_window_sensitivity_table.docx"
  ),
  pr_section = prop_section(
    page_size = page_size(orient = "landscape"),
    page_margins = page_mar(
      top = 0.7, bottom = 0.7,
      left = 0.7, right = 0.7
    )
  )
)

# Figure S3: compare risk curves across volume-spline specifications

cohort_labels <- c(
  colon = "Colon",
  rectal = "Rectal",
  lung = "Lung",
  cystectomy = "Cystectomy"
)

# Calculate standardised risks from the saved model matrix.
spline_risk_curve <- function(fit, volume_grid) {

  X <- as.matrix(lme4::getME(fit, "X"))
  beta <- lme4::fixef(fit)
  hospital_sd <- unname(lme4::getME(fit, "theta"))

  stopifnot(
    identical(colnames(X), names(beta)),
    length(hospital_sd) == 1L
  )

  volume_columns <- grep(
    "log_volume", colnames(X), fixed = TRUE
  )

  mf <- model.frame(fit)
  basis_column <- grep(
    "log_volume", names(mf), fixed = TRUE
  )

  stopifnot(length(basis_column) == 1L)

  fitted_basis <- mf[[basis_column]]
  stopifnot(inherits(fitted_basis, "ns"))

  prediction_basis <- predict(
    fitted_basis,
    newx = log(volume_grid)
  )

  stopifnot(
    ncol(prediction_basis) == length(volume_columns)
  )

  eta_without_volume <- as.vector(
    X %*% beta -
      X[, volume_columns, drop = FALSE] %*% beta[volume_columns]
  )

  n_quad <- 30L
  J <- matrix(0, n_quad, n_quad)
  J[cbind(1:(n_quad - 1L), 2:n_quad)] <-
    sqrt(1:(n_quad - 1L))

  quadrature <- eigen(J + t(J), symmetric = TRUE)
  quad_nodes <- quadrature$values
  quad_weights <- quadrature$vectors[1L, ]^2

  risk <- vapply(seq_along(volume_grid), function(j) {

    eta <- eta_without_volume +
      sum(prediction_basis[j, ] * beta[volume_columns])

    sum(vapply(seq_along(quad_nodes), function(k) {
      quad_weights[k] *
        mean(plogis(eta + hospital_sd * quad_nodes[k]))
    }, numeric(1)))

  }, numeric(1))

  tibble(
    volume = volume_grid,
    risk_pct = 100 * risk
  )
}

curve_list <- list()
summary_list <- list()

for (cohort_name in names(cohort_labels)) {

  message("Calculating curves: ", cohort_name)

  saved <- readRDS(file.path(
    results_dir,
    paste0(cohort_name, "_spline_sensitivity.rds")
  ))

  stopifnot(
    all(saved$summary$fit_status == "ok"),
    all(c("df2", "df3", "df4") %in% names(saved$models))
  )

  volume_grid <- seq.int(
    saved$search_range[["lower"]],
    saved$search_range[["upper"]]
  )

  for (volume_df in 2:4) {

    curve_list[[paste(cohort_name, volume_df, sep = "_")]] <-
      spline_risk_curve(
        fit = saved$models[[paste0("df", volume_df)]],
        volume_grid = volume_grid
      ) %>%
      mutate(
        cohort = cohort_name,
        volume_df = volume_df
      )
  }

  summary_list[[cohort_name]] <- saved$summary
}

spline_comparison_curves <- bind_rows(curve_list) %>%
  mutate(
    Procedure = factor(
      cohort,
      levels = names(cohort_labels),
      labels = unname(cohort_labels)
    ),
    Specification = factor(
      volume_df,
      levels = c(2, 3, 4),
      labels = c("2 df", "3 df (main analysis)", "4 df")
    )
  )

spline_comparison_summary <- bind_rows(summary_list)

# Mark the interval between the last lower-volume and first higher-volume
# observations in the cystectomy cohort.
gap_annotation <- tibble(
  Procedure = factor(
    "Cystectomy",
    levels = unname(cohort_labels)
  ),
  xmin = gap_lower - 0.5,
  xmax = gap_upper + 0.5
)

spline_comparison_plot <- ggplot(
  spline_comparison_curves,
  aes(
    x = volume,
    y = risk_pct,
    colour = Specification,
    linetype = Specification
  )
) +
  geom_rect(
    data = gap_annotation,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE,
    fill = "grey93",
    colour = NA
  ) +
  geom_line(linewidth = 0.85) +
  facet_wrap(~ Procedure, scales = "free", ncol = 2) +
  scale_colour_manual(values = c(
    "2 df" = "#666666",
    "3 df (main analysis)" = "#2166AC",
    "4 df" = "#B35806"
  )) +
  scale_linetype_manual(values = c(
    "2 df" = "dashed",
    "3 df (main analysis)" = "solid",
    "4 df" = "dotdash"
  )) +
  labs(
    title = "Sensitivity to the volume-spline specification",
    subtitle = "Death in hospital or within 90 days after discharge",
    x = "Annual hospital volume",
    y = "Adjusted mortality (%)",
    colour = NULL,
    linetype = NULL,
    caption = paste(
      "Point estimates; no confidence intervals shown. Panel axis scales vary.",
      "\nOnly the degrees of freedom of the log-volume spline were changed.",
      sprintf("\nGrey shading in cystectomy: no observed hospital-year volumes from %d to %d.",
              gap_lower, gap_upper)
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    plot.caption = element_text(hjust = 0, size = 9),
    panel.spacing = grid::unit(1.2, "lines")
  )

for (extension in c("png", "pdf")) {
  ggsave(
    filename = file.path(
      results_dir,
      paste0("volume_spline_sensitivity_curves.", extension)
    ),
    plot = spline_comparison_plot,
    width = 10,
    height = 8,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

saveRDS(
  list(
    curves = spline_comparison_curves,
    summary = spline_comparison_summary,
    plot = spline_comparison_plot
  ),
  file.path(results_dir, "volume_spline_sensitivity_comparison.rds")
)

print(list.files(
  results_dir,
  pattern = "^volume_spline_sensitivity_curves\\.(png|pdf)$",
  full.names = TRUE
))

# Table S6: combined sensitivity table

cohorts <- c("colon", "rectal", "lung", "cystectomy")

scenario_order <- c(
  "Main analysis",
  "30-day outcome",
  "Plateau increment: +5",
  "Plateau increment: +20",
  "Volume spline: 2 df",
  "Volume spline: 4 df"
)

sensitivity_results <- bind_rows(lapply(cohorts, function(cohort_name) {

  spline <- readRDS(file.path(
    results_dir,
    paste0(cohort_name, "_spline_sensitivity.rds")
  ))$summary

  increments <- readRDS(file.path(
    results_dir,
    paste0(cohort_name, "_increment_sensitivity.rds")
  ))

  outcome_30 <- readRDS(file.path(
    results_dir,
    paste0(cohort_name, "_30_threshold_results.rds")
  ))

  stopifnot(
    all(spline$fit_status == "ok"),
    nrow(spline) == 3L,
    setequal(spline$volume_df, 2:4),
    setequal(increments$increment, c(5L, 10L, 20L))
  )

  spline_rows <- spline %>%
    transmute(
      cohort = cohort_name,
      scenario = case_when(
        volume_df == 3L ~ "Main analysis",
        volume_df == 2L ~ "Volume spline: 2 df",
        volume_df == 4L ~ "Volume spline: 4 df"
      ),
      reference_threshold,
      plateau_threshold,
      plateau_status
    )

  outcome_row <- tibble(
    cohort = cohort_name,
    scenario = "30-day outcome",
    reference_threshold = outcome_30$reference_threshold,
    plateau_threshold = outcome_30$plateau_threshold,
    plateau_status = outcome_30$plateau_status
  )

  increment_rows <- increments %>%
    filter(increment %in% c(5L, 20L)) %>%
    transmute(
      cohort = cohort_name,
      scenario = paste0("Plateau increment: +", increment),
      reference_threshold,
      plateau_threshold,
      plateau_status
    )

  bind_rows(spline_rows, outcome_row, increment_rows)
})) %>%
  mutate(
    scenario = factor(scenario, levels = scenario_order),
    cohort = factor(cohort, levels = cohorts)
  ) %>%
  arrange(scenario, cohort)

saveRDS(
  sensitivity_results,
  file.path(results_dir, "combined_sensitivity_results.rds")
)

sensitivity_table <- sensitivity_results %>%
  mutate(
    Reference = if_else(
      is.na(reference_threshold),
      "NI",
      as.character(reference_threshold)
    ),
    Plateau = case_when(
      plateau_status == "identified" ~ as.character(plateau_threshold),
      plateau_status == "not_identified" ~ "NI",
      TRUE ~ paste0("NE (", plateau_status, ")")
    )
  ) %>%
  select(scenario, cohort, Reference, Plateau) %>%
  pivot_wider(
    names_from = cohort,
    values_from = c(Reference, Plateau),
    names_glue = "{cohort}_{.value}"
  )

column_order <- unlist(lapply(
  cohorts,
  function(x) paste0(x, c("_Reference", "_Plateau"))
))

sensitivity_table <- sensitivity_table %>%
  select(scenario, all_of(column_order)) %>%
  mutate(scenario = as.character(scenario))

header_labels <- c(
  scenario = "Analysis",
  setNames(rep(c("Reference", "Plateau"), 4), column_order)
)

sensitivity_ft <- flextable(sensitivity_table) %>%
  set_header_labels(values = header_labels) %>%
  add_header_row(
    values = c("", "Colon", "Rectal", "Lung", "Cystectomy"),
    colwidths = c(1, 2, 2, 2, 2)
  ) %>%
  theme_booktabs() %>%
  fontsize(size = 10, part = "all") %>%
  bold(part = "header") %>%
  bold(i = 1, part = "body") %>%
  align(j = 2:9, align = "center", part = "all") %>%
  valign(valign = "center", part = "all") %>%
  add_footer_lines(values = c(
    paste(
      "Thresholds are annual hospital volumes.",
      "Reference = reference-risk threshold; NI = not identifiable;",
      "NE = not evaluable."
    ),
    paste(
      "Main analysis: death in hospital or within 90 days after discharge;",
      "3 df for the log-volume spline; plateau increment of 10 cases.",
      "Each sensitivity analysis changed only the stated component."
    ),
    paste(
      "The 30-day outcome also includes in-hospital deaths.",
      "Cohorts and threshold-search ranges were unchanged.",
      "Both volumes in each contrast had to lie within the search range."
    ),
    paste(
      "Results refer to the original cohorts.",
      "No additional bootstrap resampling was performed for these sensitivities.",
      "Plateau identification uses the stated confidence-interval rule;",
      "it does not establish absence of further benefit."
    )
  )) %>%
  fontsize(size = 9, part = "footer") %>%
  set_table_properties(layout = "autofit", width = 1)

save_as_docx(
  `Sensitivity of estimated volume thresholds` =
    sensitivity_ft,
  path = file.path(
    results_dir,
    "combined_sensitivity_table.docx"
  ),
  pr_section = prop_section(
    page_size = page_size(orient = "landscape"),
    page_margins = page_mar(
      top = 0.7, bottom = 0.7,
      left = 0.7, right = 0.7
    )
  )
)

print(sensitivity_table, width = Inf)

# HSM benchmarks

# HSM benchmarks: classification in the original study cohorts

hsm_env <- new.env()

load(
  file.path(results_dir, "volume_cases.RData"),
  envir = hsm_env
)

load(
  file.path(results_dir, "volume_index.RData"),
  envir = hsm_env
)

# All qualifying elective admissions before index selection.
hsm_hospital_volume <- hsm_env$volume_cases %>%
  filter(
    as.character(admission_type) == "2",
    cohort %in% c("rectal", "cystectomy")
  ) %>%
  count(hospital_id, year, cohort, name = "volume")

# Original index population with its previously assigned annual volume.
hsm_index <- hsm_env$volume_index %>%
  filter(cohort %in% c("rectal", "cystectomy"))

rm(hsm_env)

stopifnot(
  !anyNA(hsm_hospital_volume$volume),
  !anyNA(hsm_index$volume),
  sum(hsm_index$cohort == "rectal") == 6970L,
  sum(hsm_index$cohort == "cystectomy") == 3771L,
  sum(hsm_hospital_volume$cohort == "rectal") == 687L,
  sum(hsm_hospital_volume$cohort == "cystectomy") == 475L
)

# Numerical external benchmarks and original estimated thresholds.
hsm_boundaries <- tibble(
  cohort = c("rectal", "rectal", "cystectomy", "cystectomy"),
  boundary_type = rep(
    c("HSM numerical benchmark", "Reference-risk threshold"),
    2
  ),
  threshold = c(20L, reference_by_cohort[["rectal"]],
                10L, reference_by_cohort[["cystectomy"]])
)

hsm_classification <- bind_rows(lapply(
  seq_len(nrow(hsm_boundaries)),
  function(i) {

    cohort_name <- hsm_boundaries$cohort[i]
    boundary <- hsm_boundaries$threshold[i]

    hy <- hsm_hospital_volume %>%
      filter(cohort == cohort_name)

    patients <- hsm_index %>%
      filter(cohort == cohort_name)

    tibble(
      cohort = cohort_name,
      boundary_type = hsm_boundaries$boundary_type[i],
      threshold = boundary,
      n_hospital_years = nrow(hy),
      n_hospital_years_below = sum(hy$volume < boundary),
      pct_hospital_years_below =
        100 * n_hospital_years_below / n_hospital_years,
      n_patients = nrow(patients),
      n_patients_below = sum(patients$volume < boundary),
      pct_patients_below =
        100 * n_patients_below / n_patients
    )
  }
))

hsm_classification_difference <- hsm_classification %>%
  group_by(cohort) %>%
  summarise(
    additional_hospital_years =
      n_hospital_years_below[
        boundary_type == "Reference-risk threshold"
      ] -
      n_hospital_years_below[
        boundary_type == "HSM numerical benchmark"
      ],
    additional_patients =
      n_patients_below[
        boundary_type == "Reference-risk threshold"
      ] -
      n_patients_below[
        boundary_type == "HSM numerical benchmark"
      ],
    .groups = "drop"
  )

print(
  hsm_classification %>%
    mutate(across(starts_with("pct_"), ~ round(.x, 1))),
  width = 180
)

print(hsm_classification_difference, width = 120)

saveRDS(
  list(
    boundaries = hsm_boundaries,
    classification = hsm_classification,
    classification_difference = hsm_classification_difference,
    interpretation = paste(
      "External numerical benchmark comparison in study-defined cohorts;",
      "not an assessment of regulatory compliance."
    )
  ),
  file = file.path(results_dir, "hsm_classification_comparison.rds")
)

hsm_saved <- setNames(
  lapply(c("rectal", "cystectomy"), function(cohort_name) {

    env <- new.env()

    load(
      file.path(
        results_dir,
        paste0(cohort_name, "_curves_and_thresholds.RData")
      ),
      envir = env
    )

    env
  }),
  c("rectal", "cystectomy")
)

# Extract risks and +10 contrasts at the HSM benchmarks

hsm_benchmark_values <- c(rectal = 20L, cystectomy = 10L)

hsm_risk_comparison <- bind_rows(lapply(
  names(hsm_benchmark_values),
  function(cohort_name) {

    env <- hsm_saved[[cohort_name]]
    benchmark <- hsm_benchmark_values[[cohort_name]]

    curve_name <- paste0(cohort_name, "_curve")
    contrast_name <- paste0(cohort_name, "_contrasts")

    stopifnot(
      exists(curve_name, envir = env, inherits = FALSE),
      exists(contrast_name, envir = env, inherits = FALSE)
    )

    curve <- get(curve_name, envir = env)
    contrasts <- get(contrast_name, envir = env)

    risk_at_benchmark <- curve %>%
      filter(volume == benchmark)

    risk_plus_10 <- curve %>%
      filter(volume == benchmark + 10L)

    contrast <- contrasts %>%
      filter(
        volume == benchmark,
        volume_plus_10 == benchmark + 10L
      )

    stopifnot(
      nrow(risk_at_benchmark) == 1L,
      nrow(risk_plus_10) == 1L,
      nrow(contrast) == 1L
    )

    probabilities <- c(
      risk_at_benchmark$risk,
      risk_at_benchmark$lower,
      risk_at_benchmark$upper,
      risk_plus_10$risk
    )

    stopifnot(
      all(is.finite(probabilities)),
      all(probabilities >= 0 & probabilities <= 1),
      isTRUE(all.equal(
        100 * (risk_at_benchmark$risk - risk_plus_10$risk),
        contrast$reduction_pp,
        tolerance = 1e-6
      ))
    )

    tibble(
      cohort = cohort_name,
      benchmark = benchmark,
      volume_plus_10 = benchmark + 10L,
      risk_at_benchmark_pct = 100 * risk_at_benchmark$risk,
      risk_lower_pct = 100 * risk_at_benchmark$lower,
      risk_upper_pct = 100 * risk_at_benchmark$upper,
      risk_plus_10_pct = 100 * risk_plus_10$risk,
      reduction_pp = contrast$reduction_pp,
      reduction_lower_pp = contrast$lower_pp,
      reduction_upper_pp = contrast$upper_pp,
      ci_includes_zero = contrast$ci_includes_zero
    )
  }
))

print(
  hsm_risk_comparison %>%
    mutate(across(where(is.double), ~ round(.x, 3))),
  width = 180
)

saveRDS(
  hsm_risk_comparison,
  file = file.path(
    results_dir,
    "hsm_risk_and_contrast_comparison.rds"
  )
)

# HSM comparison table and benchmark plots

hsm_classification <- readRDS(
  file.path(results_dir, "hsm_classification_comparison.rds")
)$classification

hsm_risk_comparison <- readRDS(
  file.path(results_dir, "hsm_risk_and_contrast_comparison.rds")
)

hsm_results <- hsm_risk_comparison %>%
  left_join(
    hsm_classification %>%
      filter(boundary_type == "HSM numerical benchmark") %>%
      select(-boundary_type),
    by = c("cohort", "benchmark" = "threshold")
  ) %>%
  arrange(match(cohort, c("rectal", "cystectomy")))

stopifnot(
  nrow(hsm_results) == 2L,
  !anyNA(hsm_results$n_patients),
  !anyNA(hsm_results$n_hospital_years)
)

format_n <- function(x) {
  formatC(as.integer(x), format = "d", big.mark = ",")
}

hsm_display <- hsm_results %>%
  transmute(
    Procedure = recode(
      cohort,
      rectal = "Rectal",
      cystectomy = "Cystectomy"
    ),

    `HSM benchmark` = benchmark,

    `Adjusted mortality, % (95% CI)` = sprintf(
      "%.2f (%.2f–%.2f)",
      risk_at_benchmark_pct,
      risk_lower_pct,
      risk_upper_pct
    ),

    `+10 contrast` = paste0(benchmark, " → ", volume_plus_10),

    `Risk reduction, pp (95% CI)` = sprintf(
      "%.3f (%.3f to %.3f)",
      reduction_pp,
      reduction_lower_pp,
      reduction_upper_pp
    ),

    `Hospital-years below, n/N (%)` = sprintf(
      "%s/%s (%.1f%%)",
      format_n(n_hospital_years_below),
      format_n(n_hospital_years),
      100 * n_hospital_years_below / n_hospital_years
    ),

    `Index patients below, n/N (%)` = sprintf(
      "%s/%s (%.1f%%)",
      format_n(n_patients_below),
      format_n(n_patients),
      100 * n_patients_below / n_patients
    )
  )

hsm_ft <- flextable(hsm_display) %>%
  set_caption(
    "Comparison with selected numerical HSM volume benchmarks"
  ) %>%
  theme_booktabs() %>%
  font(fontname = "Arial", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  valign(valign = "center", part = "all") %>%
  add_footer_lines(values = c(
    paste(
      "Outcome: death during the index hospitalisation or within",
      "90 days after discharge. Mortality estimates are marginally",
      "standardised risks from the original fitted models."
    ),
    paste(
      "Risk reduction = risk at the benchmark minus risk at benchmark + 10;",
      "pp, percentage points. Confidence intervals are approximate",
      "model-based pointwise 95% intervals, not bootstrap percentile",
      "intervals. Positive contrasts favour the higher volume."
    ),
    paste(
      "Hospital-year volumes include all qualifying elective admissions",
      "before index selection. Patient counts use the original index",
      "population. Below means strictly less than the numerical benchmark."
    ),
    paste(
      "Selected HSM benchmarks: 20 procedures per site per year for deep",
      "rectal resection and 10 for radical and simple cystectomy.",
      "The selected allocations took effect on 1 January 2024 and",
      "1 July 2024, respectively. Study cohorts and hospital identifiers",
      "do not reproduce all HSM procedure definitions or site requirements.",
      "These comparisons do not assess regulatory compliance."
    )
  )) %>%
  fontsize(size = 8, part = "footer") %>%
  align(align = "left", part = "footer") %>%
  autofit() %>%
  set_table_properties(layout = "autofit", width = 1)

saveRDS(
  list(
    numerical_results = hsm_results,
    display_table = hsm_display
  ),
  file = file.path(results_dir, "hsm_comparison_table.rds")
)

flextable::save_as_docx(
  `HSM comparison` = hsm_ft,
  path = file.path(results_dir, "hsm_comparison_table.docx"),
  pr_section = officer::prop_section(
    page_size = officer::page_size(orient = "landscape"),
    page_margins = officer::page_mar(
      top = 0.6, bottom = 0.6,
      left = 0.6, right = 0.6
    )
  )
)

# Add HSM lines to the saved original risk plots.
# Existing curves, intervals and reference-risk lines are retained.
hsm_plot_benchmarks <- c(rectal = 20L, cystectomy = 10L)
hsm_plots <- list()

for (cohort_name in names(hsm_plot_benchmarks)) {

  plot_env <- new.env()

  load(
    file.path(
      results_dir,
      paste0(cohort_name, "_curves_and_thresholds.RData")
    ),
    envir = plot_env
  )

  plot_name <- paste0(cohort_name, "_risk_plot")

  stopifnot(exists(
    plot_name, envir = plot_env, inherits = FALSE
  ))

  original_plot <- get(plot_name, envir = plot_env)
  benchmark <- hsm_plot_benchmarks[[cohort_name]]

  benchmark_label <- data.frame(
    volume = benchmark,
    label = paste0("HSM benchmark: ", benchmark)
  )

  updated_plot <- original_plot +
    geom_vline(
      xintercept = benchmark,
      colour = "#B35806",
      linetype = "dotdash",
      linewidth = 0.7
    ) +
    geom_label(
      data = benchmark_label,
      aes(x = volume, y = Inf, label = label),
      inherit.aes = FALSE,
      vjust = 1.2,
      colour = "#B35806",
      fill = "white",
      size = 3
    )

  hsm_plots[[cohort_name]] <- updated_plot

  ggsave(
    filename = file.path(
      results_dir,
      paste0(cohort_name, "_risk_curve_HSM.png")
    ),
    plot = updated_plot,
    width = 8,
    height = 6,
    units = "in",
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      results_dir,
      paste0(cohort_name, "_risk_curve_HSM.pdf")
    ),
    plot = updated_plot,
    width = 8,
    height = 6,
    units = "in",
    bg = "white"
  )
}

saveRDS(
  hsm_plots,
  file = file.path(results_dir, "hsm_risk_plots.rds")
)

print(hsm_display, width = 180)

# HSM risk curves with observed hospital-year volume distributions

hsm_plots <- readRDS(
  file.path(results_dir, "hsm_risk_plots.rds")
)

# Reconstruct volumes from all qualifying elective admissions.
volume_env <- new.env()

load(
  file.path(results_dir, "volume_cases.RData"),
  envir = volume_env
)

plot_hospital_volume <- volume_env$volume_cases %>%
  filter(
    as.character(admission_type) == "2",
    cohort %in% c("rectal", "cystectomy")
  ) %>%
  count(hospital_id, year, cohort, name = "volume")

rm(volume_env)

benchmarks <- c(rectal = 20L, cystectomy = 10L)
search_upper <- vapply(names(benchmarks), function(cohort_name) {
  env <- hsm_saved[[cohort_name]]
  as.numeric(get(paste0(cohort_name, "_search_range"), envir = env)[["upper"]])
}, numeric(1))

hsm_distribution_plots <- list()

for (cohort_name in names(benchmarks)) {

  hospital_years <- plot_hospital_volume %>%
    filter(cohort == cohort_name)

  frequency <- tibble(
    volume = seq_len(max(hospital_years$volume))
  ) %>%
    left_join(
      hospital_years %>%
        count(volume, name = "n_hospital_years"),
      by = "volume"
    ) %>%
    mutate(
      n_hospital_years = coalesce(n_hospital_years, 0L)
    )

  stopifnot(
    sum(frequency$n_hospital_years) == nrow(hospital_years)
  )

  x_limits <- c(0, max(hospital_years$volume) + 1)
  x_breaks <- seq(0, max(hospital_years$volume), by = 10)

  risk_panel <- hsm_plots[[cohort_name]] +
    scale_x_continuous(
      breaks = x_breaks,
      expand = expansion(mult = 0)
    ) +
    coord_cartesian(xlim = x_limits) +
    geom_vline(
      xintercept = search_upper[[cohort_name]],
      colour = "grey45",
      linetype = "dotted",
      linewidth = 0.5
    ) +
    labs(x = NULL, caption = NULL) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      plot.margin = margin(5.5, 10, 0, 5.5)
    )

  volume_panel <- ggplot(
    frequency,
    aes(x = volume, y = n_hospital_years)
  ) +
    geom_col(
      width = 0.9,
      fill = "grey65"
    ) +
    geom_vline(
      xintercept = benchmarks[[cohort_name]],
      colour = "#B35806",
      linetype = "dotdash",
      linewidth = 0.7
    ) +
    geom_vline(
      xintercept = search_upper[[cohort_name]],
      colour = "grey45",
      linetype = "dotted",
      linewidth = 0.5
    ) +
    scale_x_continuous(
      breaks = x_breaks,
      expand = expansion(mult = 0)
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.12))
    ) +
    coord_cartesian(xlim = x_limits) +
    labs(
      x = "Annual hospital volume",
      y = "Hospital-years"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.margin = margin(0, 10, 5.5, 5.5)
    )

  if (cohort_name == "cystectomy") {
    volume_panel <- volume_panel +
      annotate(
        "text",
        x = mean(c(gap_lower, gap_upper)),
        y = max(frequency$n_hospital_years) * 0.60,
        label = paste0("No observed volumes\n", gap_label),
        size = 3,
        colour = "grey30"
      )
  }

  combined_plot <- (risk_panel / volume_panel) +
    plot_layout(heights = c(3.5, 1)) +
    plot_annotation(
      caption = paste(
        "Shading: approximate pointwise 95% CI.",
        "Horizontal dashed line: patient-weighted reference risk.",
        "\nOrange dot-dashed line: numerical HSM benchmark.",
        "Grey dotted line: upper threshold-search limit.",
        "\nBars: all qualifying elective hospital-years before index selection."
      ),
      theme = theme(
        plot.caption = element_text(
          size = 9,
          hjust = 0,
          margin = margin(t = 8)
        )
      )
    )

  hsm_distribution_plots[[cohort_name]] <- combined_plot

  for (extension in c("png", "pdf")) {
    ggsave(
      filename = file.path(
        results_dir,
        paste0(
          cohort_name,
          "_risk_curve_HSM_with_distribution.",
          extension
        )
      ),
      plot = combined_plot,
      width = 9,
      height = 8,
      units = "in",
      dpi = 300,
      bg = "white"
    )
  }
}

saveRDS(
  hsm_distribution_plots,
  file = file.path(
    results_dir,
    "hsm_risk_plots_with_distribution.rds"
  )
)

print(list.files(
  results_dir,
  pattern = "_risk_curve_HSM_with_distribution\\.(png|pdf)$",
  full.names = TRUE
))

# Manuscript figures

# Figure 1: adjusted mortality curves and hospital-year volume distributions
# Uses previously saved results; no models or bootstrap samples are refitted.

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

load_results <- function(filename) {

  path <- file.path(data_dir, filename)

  if (!file.exists(path)) {
    stop("File not found: ", path)
  }

  env <- new.env()
  load(path, envir = env)

  env
}

colon_joint <- load_results("colon_joint_uncertainty.RData")
colon_ref <- load_results("colon_reference_threshold.RData")

rectal <- load_results("rectal_curves_and_thresholds.RData")
lung <- load_results("lung_curves_and_thresholds.RData")
cyst <- load_results("cystectomy_curves_and_thresholds.RData")

prepared <- load_results("volume_index.RData")

# Colon confidence intervals
# Derive pointwise confidence intervals from saved risks, gradients and
# the joint covariance matrix. No model refitting is required.
# Parameter order: random-intercept SD, followed by fixed-effect coefficients.

components <- colon_joint$colon_joint_components
V_colon <- colon_joint$V_joint

stopifnot(
  length(components) > 0,
  !is.null(names(components)),
  is.matrix(V_colon),
  all(is.finite(V_colon))
)

colon_curve <- do.call(
  rbind,
  lapply(names(components), function(v) {

    component <- components[[v]]
    risk <- component$risk
    gradient <- component$gradient

    stopifnot(
      length(gradient) == nrow(V_colon),
      all(is.finite(gradient)),
      is.finite(risk),
      risk > 0,
      risk < 1
    )

    variance <- as.numeric(
      crossprod(gradient, V_colon %*% gradient)
    )

    stopifnot(
      is.finite(variance),
      variance >= -1e-12
    )

    se_logit <- sqrt(max(variance, 0)) / (risk * (1 - risk))

    data.frame(
      volume = as.numeric(v),
      risk = risk,
      lower = plogis(qlogis(risk) - qnorm(0.975) * se_logit),
      upper = plogis(qlogis(risk) + qnorm(0.975) * se_logit)
    )
  })
)

colon_curve <- colon_curve[order(colon_curve$volume), ]

curves <- list(
  colon = colon_curve,
  rectal = rectal$rectal_curve,
  lung = lung$lung_curve,
  cystectomy = cyst$cystectomy_curve
)

reference_risks <- c(
  colon = colon_ref$colon_reference_risk,
  rectal = rectal$rectal_reference_risk,
  lung = lung$lung_reference_risk,
  cystectomy = cyst$cystectomy_reference_risk
)

hospital_volume_distribution <- readRDS(
  file.path(data_dir, "hospital_volume_distribution.rds")
)

stopifnot(
  is.data.frame(hospital_volume_distribution),
  all(c("cohort", "volume", "hospital_years") %in%
        names(hospital_volume_distribution)),
  length(reference_risks) == 4L,
  all(is.finite(reference_risks)),
  all(reference_risks > 0 & reference_risks < 1)
)

for (cohort_name in names(curves)) {

  curve <- curves[[cohort_name]]

  stopifnot(
    is.data.frame(curve),
    nrow(curve) > 0,
    all(c("volume", "risk", "lower", "upper") %in% names(curve)),
    all(is.finite(as.matrix(
      curve[, c("volume", "risk", "lower", "upper")]
    ))),
    !anyDuplicated(curve$volume),
    all(curve$lower <= curve$risk),
    all(curve$risk <= curve$upper),
    all(curve$lower >= 0 & curve$upper <= 1)
  )

  curves[[cohort_name]] <- curve[order(curve$volume), ]
}

# Create one cohort panel
# Axis ranges vary between cohorts; the two plots within each cohort share
# exactly the same horizontal scale.

maximum_upper_ci <- max(
  vapply(curves, function(x) max(100 * x$upper), numeric(1))
)

mortality_y_max <- max(8, ceiling(maximum_upper_ci / 2) * 2)
mortality_y_breaks <- pretty(c(0, mortality_y_max), n = 5)
distribution_y_max <- max(110, ceiling(max(hospital_volume_distribution$hospital_years) / 10) * 10)
distribution_y_breaks <- if (distribution_y_max == 110) c(0, 50, 100) else
  pretty(c(0, distribution_y_max), n = 3)

make_panel <- function(
    cohort_name,
    title,
    hsm = NULL,
    benchmark_label = NULL,
    show_x_title = TRUE,
    show_y_title = TRUE
) {

  curve <- curves[[cohort_name]]
  reference <- unname(reference_risks[cohort_name])

  distribution <- hospital_volume_distribution[
    hospital_volume_distribution$cohort == cohort_name,
    c("volume", "hospital_years")
  ]

  distribution <- distribution[order(distribution$volume), ]

  stopifnot(
    nrow(distribution) > 0,
    all(is.finite(distribution$volume)),
    all(is.finite(distribution$hospital_years)),
    all(distribution$volume > 0),
    all(distribution$hospital_years > 0),
    !anyDuplicated(distribution$volume)
  )

  search_upper <- max(curve$volume)
  x_max <- max(distribution$volume, curve$volume) + 2

  x_breaks <- pretty(c(0, x_max), n = 5)
  x_breaks <- x_breaks[x_breaks >= 0 & x_breaks <= x_max]

  y_max <- mortality_y_max

  common_x <- function() {
    scale_x_continuous(
      limits = c(0, x_max),
      breaks = x_breaks,
      expand = expansion(mult = c(0, 0))
    )
  }

  p_risk <- ggplot(
    curve,
    aes(x = volume, y = 100 * risk)
  ) +
    geom_ribbon(
      aes(ymin = 100 * lower, ymax = 100 * upper),
      fill = "#2166AC",
      alpha = 0.18
    ) +
    geom_line(
      colour = "#2166AC",
      linewidth = 0.8
    ) +
    geom_hline(
      yintercept = 100 * reference,
      linetype = "dashed",
      colour = "grey50",
      linewidth = 0.45
    ) +
    geom_vline(
      xintercept = search_upper,
      linetype = "dotted",
      colour = "grey55",
      linewidth = 0.45
    ) +
    common_x() +
    scale_y_continuous(
      breaks = mortality_y_breaks,
      expand = expansion(mult = c(0, 0))
    ) +
    coord_cartesian(ylim = c(0, mortality_y_max)) +
    labs(
      title = title,
      x = NULL,
      y = if (show_y_title) "Adjusted\nmortality (%)" else NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(size = 11, face = "bold"),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      plot.margin = margin(6, 10, 5, 6),
      axis.title.x = element_text(size = 10),
      axis.title.y = element_text(size = 10),
      axis.text.y = element_text(size = 9),
      axis.line = element_line(colour = "grey45", linewidth = 0.3),
      axis.ticks = element_line(colour = "grey45", linewidth = 0.3)
    )

  p_distribution <- ggplot(
    distribution,
    aes(x = volume, y = hospital_years)
  ) +
    geom_col(
      width = 0.9,
      fill = "grey65"
    ) +
    geom_vline(
      xintercept = search_upper,
      linetype = "dotted",
      colour = "grey55",
      linewidth = 0.45
    ) +
    common_x() +
    scale_y_continuous(
      breaks = distribution_y_breaks,
      expand = expansion(mult = c(0, 0))
    ) +
    coord_cartesian(ylim = c(0, distribution_y_max)) +
    labs(
      x = if (show_x_title) "Annual hospital volume" else NULL,
      y = if (show_y_title) "Hospital-\nyears" else NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.margin = margin(5, 10, 6, 6),
      axis.title.x = element_text(size = 10),
      axis.title.y = element_text(size = 10),
      axis.text.y = element_text(size = 9),
      axis.text.x = element_text(size = 9),
      axis.line = element_line(colour = "grey45", linewidth = 0.3),
      axis.ticks = element_line(colour = "grey45", linewidth = 0.3),
    )

  p_risk <- p_risk +
    annotate(
      "text",
      x = x_max * 0.98,
      y = 100 * reference,
      label = sprintf("%.2f%%", 100 * reference),
      hjust = 1,
      vjust = 1.4,
      size = 3,
      colour = "grey40"
    )

  if (cohort_name == "colon") {
    p_risk <- p_risk +
      annotate(
        "text",
        x = x_max * 0.98,
        y = 100 * reference,
        label = "Reference risk",
        hjust = 1,
        vjust = -0.6,
        size = 3,
        colour = "grey40"
      )
  }

  if (!is.null(hsm)) {

    benchmark_colour <- if (cohort_name == "lung") {
      "grey40"
    } else {
      "#D55E00"
    }

    label_text <- if (is.null(benchmark_label)) {
      paste0("HSM benchmark: ", hsm)
    } else {
      benchmark_label
    }

    p_risk <- p_risk +
      geom_vline(
        xintercept = hsm,
        colour = benchmark_colour,
        linetype = "dotdash",
        linewidth = 0.55
      ) +
      annotate(
        "label",
        x = hsm + 0.02 * x_max,
        y = y_max * 0.96,
        label = label_text,
        colour = benchmark_colour,
        fill = "white",
        size = 3,
        hjust = 0,
        vjust = 1
      )

    p_distribution <- p_distribution +
      geom_vline(
        xintercept = hsm,
        colour = benchmark_colour,
        linetype = "dotdash",
        linewidth = 0.55
      )
  }

  if (
    cohort_name == "cystectomy" &&
    !any(distribution$volume >= gap_lower & distribution$volume <= gap_upper)
    ) {

    p_distribution <- p_distribution +
      annotate(
        "text",
        x = mean(c(gap_lower, gap_upper)),
        y = max(distribution$hospital_years) * 0.65,
        label = paste0("No observed volumes\n", gap_label),
        size = 3,
        colour = "grey40"
      )
  }

  (p_risk / p_distribution) +
    plot_layout(heights = c(3.4, 1))
}

panel_colon <- make_panel(
  "colon",
  "A  Colon cancer resection",
  show_x_title = FALSE,
  show_y_title = TRUE
)

panel_rectal <- make_panel(
  "rectal",
  "B  Rectal cancer resection",
  hsm = 20,
  show_x_title = FALSE,
  show_y_title = FALSE
)

panel_lung <- make_panel(
  "lung",
  "C  Lung cancer resection",
  hsm = 30,
  benchmark_label = "Zurich SPLG: 30",
  show_x_title = TRUE,
  show_y_title = TRUE
)

panel_cystectomy <- make_panel(
  "cystectomy",
  "D  Cystectomy for bladder cancer",
  hsm = 10,
  show_x_title = TRUE,
  show_y_title = FALSE
)

figure1 <- (
  (panel_colon | panel_rectal) /
    (panel_lung | panel_cystectomy)
)

print(figure1)

ggsave(
  filename = file.path(output_dir, "Figure1_four_cohorts_HSM.pdf"),
  plot = figure1,
  width = 12,
  height = 10,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(output_dir, "Figure1.svg"),
  plot = figure1,
  device = svglite::svglite,
  width = 17,
  height = 16,
  units = "cm",
  bg = "white"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

load_contrasts <- function(filename, object_name) {

  candidates <- file.path(c(data_dir, output_dir), filename)
  existing <- candidates[file.exists(candidates)]

  if (length(existing) == 0L) {
    stop(
      "File not found in the results directory: ",
      filename,
      call. = FALSE
    )
  }

  message("Reading: ", existing[1])

  saved <- new.env(parent = emptyenv())
  load(existing[1], envir = saved)

  if (!exists(object_name, envir = saved, inherits = FALSE)) {
    stop(
      "Object '", object_name, "' not found in ", filename,
      ". Available objects: ",
      paste(ls(saved), collapse = ", "),
      call. = FALSE
    )
  }

  x <- get(object_name, envir = saved, inherits = FALSE)

  required <- c(
    "volume", "volume_plus_10",
    "reduction_pp", "lower_pp", "upper_pp"
  )

  stopifnot(
    is.data.frame(x),
    nrow(x) > 0L,
    all(required %in% names(x))
  )

  stopifnot(
    all(vapply(x[required], is.numeric, logical(1))),
    all(is.finite(as.matrix(x[required]))),
    all(abs(x$volume_plus_10 - x$volume - 10) < 1e-8),
    all(x$lower_pp <= x$reduction_pp),
    all(x$upper_pp >= x$reduction_pp),
    !anyDuplicated(x$volume)
  )

  x[order(x$volume), required]
}

# Use final joint-uncertainty results for all cohorts
contrasts <- list(
  colon = load_contrasts(
    "colon_joint_uncertainty.RData",
    "colon_contrasts_joint"
  ),
  rectal = load_contrasts(
    "rectal_curves_and_thresholds.RData",
    "rectal_contrasts"
  ),
  lung = load_contrasts(
    "lung_curves_and_thresholds.RData",
    "lung_contrasts"
  ),
  cystectomy = load_contrasts(
    "cystectomy_curves_and_thresholds.RData",
    "cystectomy_contrasts"
  )
)

# Optional: use an identical y-axis range across all panels
# FALSE retains cohort-specific ranges and displays all intervals.
common_y_axis <- FALSE

all_y <- unlist(
  lapply(contrasts, function(x) c(x$lower_pp, x$upper_pp)),
  use.names = FALSE
)

shared_y_limits <- range(c(0, all_y))

make_contrast_panel <- function(
    cohort,
    panel_title,
    show_x_title = TRUE,
    show_y_title = TRUE
) {

  x <- contrasts[[cohort]]

  x_max <- ceiling(max(x$volume) / 10) * 10
  x_step <- if (x_max <= 60) 10 else 20

  y_limits <- if (common_y_axis) {
    shared_y_limits
  } else {
    range(c(0, x$lower_pp, x$upper_pp))
  }

  ggplot(x, aes(x = volume, y = reduction_pp)) +
    geom_ribbon(
      aes(ymin = lower_pp, ymax = upper_pp),
      fill = "#2166AC",
      alpha = 0.18
    ) +
    geom_hline(
      yintercept = 0,
      colour = "grey45",
      linetype = "dashed",
      linewidth = 0.45
    ) +
    geom_line(
      colour = "#2166AC",
      linewidth = 0.8
    ) +
    scale_x_continuous(
      limits = c(0, x_max),
      breaks = seq(0, x_max, by = x_step),
      expand = expansion(mult = c(0, 0.02))
    ) +
    scale_y_continuous(
      limits = y_limits,
      breaks = function(limits) pretty(limits, n = 5),
      expand = expansion(mult = c(0.06, 0.06))
    ) +
    labs(
      title = panel_title,
      x = if (show_x_title) {
        "Starting annual hospital volume"
      } else {
        NULL
      },
      y = if (show_y_title) {
        "Mortality reduction\n(percentage points)"
      } else {
        NULL
      }
    ) +
    theme_classic(base_size = 11, base_family = "sans") +
    theme(
      plot.title = element_text(
        size = 11,
        face = "bold",
        margin = margin(b = 8)
      ),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 9, colour = "black"),
      axis.line = element_line(
        colour = "grey45",
        linewidth = 0.3
      ),
      axis.ticks = element_line(
        colour = "grey45",
        linewidth = 0.3
      ),
      plot.margin = margin(8, 10, 8, 6)
    )
}

panel_colon <- make_contrast_panel(
  "colon",
  "A  Colon cancer resection",
  show_x_title = FALSE,
  show_y_title = TRUE
)

panel_rectal <- make_contrast_panel(
  "rectal",
  "B  Rectal cancer resection",
  show_x_title = FALSE,
  show_y_title = FALSE
)

panel_lung <- make_contrast_panel(
  "lung",
  "C  Lung cancer resection",
  show_x_title = TRUE,
  show_y_title = TRUE
)

panel_cystectomy <- make_contrast_panel(
  "cystectomy",
  "D  Cystectomy for bladder cancer",
  show_x_title = TRUE,
  show_y_title = FALSE
)

figure_s4 <- (
  (panel_colon | panel_rectal) /
    (panel_lung | panel_cystectomy)
)

print(figure_s4)

ggsave(
  filename = file.path(
    output_dir,
    "Figure_S4_Ten_case_mortality_contrasts.svg"
  ),
  plot = figure_s4,
  device = svglite::svglite,
  width = 18,
  height = 15,
  units = "cm",
  bg = "white"
)
