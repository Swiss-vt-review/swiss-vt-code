# Defining minimum hospital volumes for cancer surgery: a comparison of
# mortality-based threshold criteria in a nationwide Swiss cohort
# 01 Data cleaning
# - Select surgical cohorts and index admissions.
# - Derive hospital volumes, outcomes and index-admission Elixhauser scores.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(comorbidity)
})

first_study_year <- 2010L
last_study_year <- 2019L
cohorts <- c("colon", "rectal", "lung", "cystectomy")
age_midpoints <- c(
  "20-24" = 22, "25-29" = 27, "30-34" = 32,
  "35-39" = 37, "40-44" = 42, "45-49" = 47,
  "50-54" = 52, "55-59" = 57, "60-64" = 62,
  "65-69" = 67, "70-74" = 72, "75-79" = 77,
  "80-84" = 82, "85-89" = 87, "90-94" = 92, "95+" = 97
)
young_age_bands <- c("0-4", "5-9", "10-14", "15-19")

# Local paths; environment variables override the existing project directories.

env_or <- function(name, fallback) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else fallback
}
raw_data_dir <- env_or("VOLUME_RAW_DATA_DIR", "data")
output_dir <- env_or("VOLUME_OUTPUT_DIR", "results")
diagnoses_object_name <- "data_long"
procedures_object_name <- "data_long"
procedure_code_column <- "beh"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

load_named_object <- function(file, object_name) {
  if (!file.exists(file)) stop("Input file not found: ", file)
  input_environment <- new.env(parent = emptyenv())
  loaded_objects <- load(file, envir = input_environment)
  if (!object_name %in% loaded_objects) {
    stop(basename(file), " must contain `", object_name,
         "`. Available objects: ", paste(loaded_objects, collapse = ", "))
  }
  input_environment[[object_name]]
}

require_columns <- function(x, columns, name) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop("Missing columns in ", name, ": ", paste(missing, collapse = ", "))
}

numeric_column <- function(x, name, integer = FALSE, allow_na = TRUE) {
  y <- suppressWarnings(as.numeric(as.character(x)))
  if (any(!is.na(x) & is.na(y)) || any(!is.na(y) & !is.finite(y)) ||
      (!allow_na && anyNA(y))) stop("Invalid or missing numeric values in ", name, ".")
  if (integer && any(!is.na(y) & y != trunc(y))) {
    stop("Non-integer values in ", name, ".")
  }
  y
}

require_keys <- function(x, columns, name) {
  for (column in columns) {
    value <- as.character(x[[column]])
    if (anyNA(value) || any(!nzchar(trimws(value)))) {
      stop("Missing or blank ", column, " in ", name, ".")
    }
  }
}

normalise_code <- function(x) {
  gsub("[^A-Z0-9]", "", toupper(trimws(as.character(x))))
}

annual_counts <- function(x) {
  x %>%
    distinct(case_id, year, cohort) %>%
    count(year, cohort, name = "n") %>%
    complete(year = seq.int(first_study_year, last_study_year),
             cohort = cohorts, fill = list(n = 0L)) %>%
    pivot_wider(names_from = cohort, values_from = n, values_fill = 0L) %>%
    arrange(year) %>%
    select(year, all_of(cohorts))
}

# Diagnosis and admission data

diagnoses <- load_named_object(file.path(raw_data_dir, "dia_long.RData"), diagnoses_object_name)
diagnosis_columns <- c("fall_id", "id_jahr", "patient_id", "dia", "rank")
require_columns(diagnoses, diagnosis_columns, "diagnoses")
diagnoses <- diagnoses %>%
  select(all_of(diagnosis_columns)) %>%
  rename(case_id = fall_id, year = id_jahr) %>%
  mutate(
    case_id = as.character(case_id),
    patient_id = as.character(patient_id),
    year = numeric_column(year, "id_jahr", integer = TRUE, allow_na = FALSE),
    dia = as.character(dia),
    rank = trimws(as.character(rank))
  ) %>%
  filter(year >= first_study_year, year <= last_study_year)
require_keys(diagnoses, c("case_id", "patient_id", "year"), "diagnoses")

minimum_data <- load_named_object(file.path(raw_data_dir, "min.RData"), "min")
minimum_columns <- c(
  "fall_id",
  "id_jahr",
  "sequenz_num",
  "bur",
  "patient_id",
  "Geschlecht",
  "alter_5",
  "Eintrittsart",
  "entscheidfuerAustritt",
  "tage_bis_tod"
)

require_columns(minimum_data, minimum_columns, "min")

min2 <- minimum_data %>%
  select(all_of(minimum_columns)) %>%
  rename(
    case_id = fall_id,
    year = id_jahr,
    sequence_number = sequenz_num,
    hospital_id = bur,
    sex = Geschlecht,
    age = alter_5,
    admission_type = Eintrittsart,
    discharge_decision = entscheidfuerAustritt,
    days_to_death = tage_bis_tod
  ) %>%
  mutate(
    case_id = as.character(case_id),
    patient_id = as.character(patient_id),
    year = numeric_column(year, "id_jahr", integer = TRUE, allow_na = FALSE)
  ) %>%
  filter(year >= first_study_year, year <= last_study_year)

min2 <- min2 %>% mutate(age = trimws(as.character(age)))
require_keys(min2, c("case_id", "patient_id", "year"), "min")
if (anyDuplicated(min2[c("case_id", "year")])) {
  stop("The minimum dataset contains duplicate case_id-year records.")
}

# Cohorts require a matching cancer diagnosis and procedure in the same admission.

diagnosis_keys <- diagnoses %>%
  mutate(
    diagnosis_code = normalise_code(dia),
    cohort = case_when(
      startsWith(diagnosis_code, "C18") ~ "colon",
      startsWith(diagnosis_code, "C20") ~ "rectal",
      startsWith(diagnosis_code, "C34") ~ "lung",
      startsWith(diagnosis_code, "C67") ~ "cystectomy",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(cohort)) %>%
  distinct(case_id, patient_id, year, cohort)

unmatched_diagnoses <- diagnosis_keys %>%
  anti_join(min2, by = c("case_id", "patient_id", "year"))
if (nrow(unmatched_diagnoses)) {
  warning(nrow(unmatched_diagnoses),
          " cancer admission-cohort records could not be linked to the minimum dataset.")
}

flow_linked <- diagnosis_keys %>%
  inner_join(min2 %>% select(case_id, patient_id, year, age, admission_type),
             by = c("case_id", "patient_id", "year"))
if (anyNA(flow_linked$age) ||
    any(!flow_linked$age %in% c(young_age_bands, names(age_midpoints)))) {
  stop("Missing or unrecognised age bands in cancer admissions; check before selecting adults.")
}

min_2_adult <- min2 %>%
  filter(age %in% names(age_midpoints), as.character(admission_type) != "3")
eligible_by_year <- min_2_adult %>%
  distinct(case_id, year) %>% count(year, name = "n_all_eligible")
n_all_eligible <- sum(eligible_by_year$n_all_eligible)
min_diagnosis <- min_2_adult %>%
  semi_join(diagnosis_keys, by = c("case_id", "patient_id", "year"))
eligible_diagnosis_keys <- diagnosis_keys %>%
  semi_join(min_diagnosis, by = c("case_id", "patient_id", "year"))
diagnosis_counts_by_year <- annual_counts(eligible_diagnosis_keys)

procedures <- load_named_object(file.path(raw_data_dir, "beh_long.RData"), procedures_object_name)
require_columns(procedures, c("fall_id", "id_jahr", procedure_code_column), "procedures")
procedures <- procedures %>%
  select(all_of(c("fall_id", "id_jahr", procedure_code_column))) %>%
  rename(case_id = fall_id, year = id_jahr,
         procedure_code = all_of(procedure_code_column)) %>%
  mutate(
    case_id = as.character(case_id),
    year = numeric_column(year, "procedure year", integer = TRUE, allow_na = FALSE),
    procedure_code = normalise_code(procedure_code)
  ) %>%
  filter(year >= first_study_year, year <= last_study_year,
         !is.na(procedure_code), nzchar(procedure_code)) %>%
  semi_join(eligible_diagnosis_keys %>% distinct(case_id, year),
            by = c("case_id", "year"))
require_keys(procedures, c("case_id", "year"), "procedures")

# CHOP prefix definitions follow Table S2; terminal-code validity is not checked.
procedure_candidates <- procedures %>%
  mutate(
    cohort = case_when(
      grepl("^(457|458)", procedure_code) ~ "colon",

      year >= 2010L & year <= 2015L &
        grepl("^(485|4862|4863)", procedure_code) ~ "rectal",

      year >= 2016L &
        grepl(
          "^(4851|4852|4853|4854|4859|48663[1-5])",
          procedure_code
        ) ~ "rectal",

      grepl("^(324|325)", procedure_code) ~ "lung",

      grepl("^(5771|5779)", procedure_code) ~ "cystectomy",

      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(cohort))


eligible_procedures <- procedure_candidates %>%
  semi_join(eligible_diagnosis_keys, by = c("case_id", "year", "cohort"))
procedure_keys <- eligible_procedures %>% distinct(case_id, year, cohort)
procedure_keys <- procedure_keys %>%
  inner_join(eligible_diagnosis_keys, by = c("case_id", "year", "cohort")) %>%
  select(case_id, patient_id, year, cohort)
volume_cases <- min_diagnosis %>%
  inner_join(procedure_keys, by = c("case_id", "patient_id", "year"))
if (anyDuplicated(volume_cases[c("case_id", "year", "cohort")])) {
  stop("Duplicate admission-cohort records were created.")
}
procedure_counts_by_year <- annual_counts(volume_cases)

# Annual volume uses all eligible elective admissions, before index selection.

volume_elective <- volume_cases %>%
  filter(as.character(admission_type) == "2") %>%
  mutate(sequence_number = numeric_column(sequence_number, "sequence_number"))
require_keys(volume_elective, c("hospital_id", "patient_id", "case_id"), "elective admissions")
if (!setequal(unique(volume_elective$cohort), cohorts)) {
  stop("At least one of the four cohorts has no eligible elective admissions.")
}
hospital_volume <- volume_elective %>%
  count(hospital_id, year, cohort, name = "volume")
volume_elective <- volume_elective %>%
  left_join(hospital_volume, by = c("hospital_id", "year", "cohort"))

index_candidates <- volume_elective %>%
  group_by(patient_id, cohort) %>%
  filter(year == min(year)) %>%
  ungroup()
ambiguous_index <- index_candidates %>%
  group_by(patient_id, cohort) %>%
  summarise(
    ambiguous = if (n() == 1L) FALSE else if (anyNA(sequence_number)) TRUE else
      sum(sequence_number == min(sequence_number)) > 1L,
    .groups = "drop"
  ) %>% filter(ambiguous)
if (nrow(ambiguous_index)) {
  stop(nrow(ambiguous_index), " patient-cohort groups have an ambiguous first admission. ",
       "Inspect `ambiguous_index`; do not resolve these by row order.")
}
volume_index <- index_candidates %>%
  arrange(year, sequence_number) %>%
  group_by(patient_id, cohort) %>% slice_head(n = 1L) %>% ungroup()

# Mortality and adjustment variables

require_keys(volume_index, "discharge_decision", "index admissions")
volume_index <- volume_index %>%
  mutate(
    days_to_death = numeric_column(days_to_death, "days_to_death"),
    death_in_hospital = as.integer(as.character(discharge_decision) == "5"),
    death_30 = as.integer(death_in_hospital == 1L |
      (!is.na(days_to_death) & days_to_death <= 30)),
    death_90 = as.integer(death_in_hospital == 1L |
      (!is.na(days_to_death) & days_to_death <= 90)),
    age_mid = unname(age_midpoints[as.character(age)]),
    gender = factor(as.character(sex), levels = c("1", "2"), labels = c("Male", "Female"))
  )
# Missing days_to_death denotes no registered post-discharge death, as in the source data.
if (any(volume_index$death_in_hospital == 0L &
        !is.na(volume_index$days_to_death) & volume_index$days_to_death < 0)) {
  stop("Negative death intervals for patients not recorded as in-hospital deaths; check coding.")
}

# Elixhauser score from secondary diagnoses of the index admission

index_keys <- volume_index %>%
  distinct(case_id, patient_id, year) %>% mutate(eci_case_id = row_number())
index_diagnoses <- diagnoses %>%
  inner_join(index_keys, by = c("case_id", "patient_id", "year")) %>%
  transmute(eci_case_id, diagnosis_code = trimws(as.character(dia)),
            diagnosis_rank = trimws(as.character(rank))) %>%
  filter(!is.na(diagnosis_code), nzchar(diagnosis_code)) %>% distinct()
stopifnot(
  n_distinct(index_diagnoses$eci_case_id) == nrow(index_keys),
  !anyNA(index_diagnoses$diagnosis_rank),
  all(nzchar(index_diagnoses$diagnosis_rank))
)
eci_input <- index_diagnoses %>% filter(diagnosis_rank != "H") %>%
  distinct(eci_case_id, diagnosis_code)
eci_scores <- tibble(eci_case_id = integer(), eci_index = integer())
if (nrow(eci_input)) {
  eci_domains <- comorbidity::comorbidity(
    x = eci_input, id = "eci_case_id", code = "diagnosis_code",
    map = "elixhauser_icd10_quan", assign0 = FALSE, labelled = FALSE, tidy.codes = TRUE
  )
  eci_scores <- tibble(
    eci_case_id = eci_domains$eci_case_id,
    eci_index = as.integer(comorbidity::score(eci_domains, weights = "swiss", assign0 = FALSE))
  )
}
stopifnot(nrow(eci_scores) == n_distinct(eci_input$eci_case_id),
          !anyDuplicated(eci_scores$eci_case_id), !anyNA(eci_scores$eci_index))
eci_case <- index_keys %>%
  left_join(eci_scores, by = "eci_case_id") %>%
  mutate(eci = coalesce(eci_index, 0L)) %>% select(case_id, patient_id, year, eci)
n_before <- nrow(volume_index)
volume_index <- volume_index %>%
  left_join(eci_case, by = c("case_id", "patient_id", "year"))
model_variables <- c("hospital_id", "year", "age_mid", "gender", "eci", "volume", "death_30", "death_90")
stopifnot(
  nrow(volume_index) == n_before,
  !anyDuplicated(volume_index[c("patient_id", "cohort")]),
  all(complete.cases(volume_index[, model_variables])),
  setequal(unique(volume_index$cohort), cohorts),
  all(volume_index$volume > 0),
  all(volume_index$death_in_hospital <= volume_index$death_30),
  all(volume_index$death_30 <= volume_index$death_90)
)

# Cohort summaries and selection counts

cohort_summary <- volume_index %>% group_by(cohort) %>%
  summarise(n = n(), deaths_in_hospital = sum(death_in_hospital),
            deaths_30 = sum(death_30), mortality_30_pct = round(100 * mean(death_30), 2),
            deaths_90 = sum(death_90), mortality_90_pct = round(100 * mean(death_90), 2),
            .groups = "drop")
format_median_iqr <- function(x) {
  sprintf(
    "%.1f (%.1f–%.1f)",
    median(x),
    quantile(x, 0.25, names = FALSE),
    quantile(x, 0.75, names = FALSE)
  )
}

format_n_pct <- function(x) {
  sprintf("%d (%.1f%%)", sum(x), 100 * mean(x))
}

descriptive_table <- volume_index %>%
  group_by(cohort) %>%
  summarise(
    `Patients, n` = as.character(n()),

    `Hospitals, n` = as.character(n_distinct(hospital_id)),

    `Age in years, median (IQR)` =
      format_median_iqr(age_mid),

    `Female, n (%)` =
      format_n_pct(gender == "Female"),

    `Elixhauser score, median (IQR)` =
      format_median_iqr(eci),

    `Annual hospital volume, median (IQR)` =
      format_median_iqr(volume),

    `In-hospital deaths, n (%)` =
      format_n_pct(death_in_hospital == 1L),

    `In-hospital or ≤30 days after discharge deaths, n (%)` =
      format_n_pct(death_30 == 1L),

    `In-hospital or ≤90 days after discharge deaths, n (%)` =
      format_n_pct(death_90 == 1L),

    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(
    cols = -cohort,
    names_to = "Characteristic",
    values_to = "Value"
  ) %>%
  tidyr::pivot_wider(
    names_from = cohort,
    values_from = Value
  ) %>%
  select(Characteristic, colon, rectal, lung, cystectomy) %>%
  rename(
    Colon = colon,
    Rectal = rectal,
    Lung = lung,
    Cystectomy = cystectomy
  )

row_order <- c(
  "Patients, n",
  "Hospitals, n",
  "Age in years, median (IQR)",
  "Female, n (%)",
  "Elixhauser score, median (IQR)",
  "Annual hospital volume, patient-weighted, median (IQR)",
  "Death in hospital or within 90 days after discharge, n (%)",
  "Death in hospital or within 30 days after discharge, n (%)",
  "In-hospital deaths, n (%)"
)

descriptive_table <- descriptive_table %>%
  mutate(
    Characteristic = recode(
      Characteristic,
      "Annual hospital volume, median (IQR)" =
        "Annual hospital volume, patient-weighted, median (IQR)",
      "In-hospital or ≤90 days after discharge deaths, n (%)" =
        "Death in hospital or within 90 days after discharge, n (%)",
      "In-hospital or ≤30 days after discharge deaths, n (%)" =
        "Death in hospital or within 30 days after discharge, n (%)"
    )
  ) %>%
  arrange(match(Characteristic, row_order))


count_stage <- function(x, stage) {
  x %>% distinct(case_id, year, cohort) %>% count(cohort, name = "n") %>%
    complete(cohort = cohorts, fill = list(n = 0L)) %>% mutate(stage = stage)
}
flow_counts <- bind_rows(
  count_stage(diagnosis_keys, "Cancer diagnosis"),
  count_stage(flow_linked, "Linked admissions"),
  count_stage(unmatched_diagnoses, "Excluded: unlinked cancer admissions"),
  count_stage(flow_linked %>% filter(age %in% young_age_bands), "Excluded: age below 20"),
  count_stage(flow_linked %>% filter(age %in% names(age_midpoints),
    is.na(admission_type) | as.character(admission_type) == "3"), "Excluded: admission type 3 or missing"),
  count_stage(eligible_diagnosis_keys, "After initial exclusions"),
  count_stage(volume_cases, "Matching ICD and CHOP"),
  count_stage(volume_cases %>% filter(is.na(admission_type) |
    as.character(admission_type) != "2"), "Excluded: non-elective"),
  count_stage(volume_elective, "Elective admissions"),
  count_stage(volume_elective %>% anti_join(volume_index,
    by = c("case_id", "patient_id", "year", "cohort")), "Additional non-index admissions"),
  count_stage(volume_index, "Index patients")
) %>% select(stage, cohort, n)
source_counts <- tibble(source = c("Diagnosis records", "Minimum-data admissions"),
                       n = c(nrow(diagnoses), nrow(min2)))
hospital_volume_summary <- hospital_volume %>% group_by(cohort) %>%
  summarise(n_hospitals = n_distinct(hospital_id), n_hospital_years = n(),
            min_volume = min(volume), median_volume = median(volume), max_volume = max(volume),
            .groups = "drop")
hospital_volume_distribution <- hospital_volume %>%
  count(cohort, volume, name = "hospital_years")

save(volume_cases, file = file.path(output_dir, "volume_cases.RData"))
save(volume_index, hospital_volume, cohort_summary, descriptive_table,
     file = file.path(output_dir, "volume_index.RData"))
save(source_counts, flow_counts, eligible_by_year, n_all_eligible,
     diagnosis_counts_by_year, procedure_counts_by_year, cohort_summary,
     hospital_volume_summary, file = file.path(output_dir, "cohort_checks.RData"))
saveRDS(hospital_volume_distribution, file.path(output_dir, "hospital_volume_distribution.rds"))
write.csv(descriptive_table, file.path(output_dir, "Table1_cohort_characteristics.csv"), row.names = FALSE)
print(cohort_summary, width = Inf)
print(hospital_volume_summary, width = Inf)

if (requireNamespace("flextable", quietly = TRUE)) {
  ft_descriptive <- flextable::flextable(descriptive_table) %>%
    flextable::theme_booktabs() %>%
    flextable::bold(part = "header") %>%
    flextable::align(j = 1, align = "left", part = "all") %>%
    flextable::align(j = 2:5, align = "center", part = "all") %>%
    flextable::fontsize(size = 10, part = "all") %>%
    flextable::add_footer_lines(
      values = c(
        "Values are n, n (%) or median (IQR). IQR: interquartile range.",
        "Age was approximated using age-group midpoints; 95+ was assigned 97 years.",
        "Annual hospital volume includes all qualifying elective admissions before index-admission selection. Its distribution is patient-weighted: each index patient contributes the annual volume of their treating hospital.",
        "The Swiss-weighted Elixhauser score was calculated from secondary diagnoses of the index admission. Present-on-admission information was unavailable.",
        "The primary outcome was death in hospital or within 90 days after discharge; the corresponding 30-day outcome was secondary."
      )
    ) %>%
    flextable::fontsize(size = 9, part = "footer") %>%
    flextable::align(align = "left", part = "footer") %>%
    flextable::autofit() %>%
    flextable::set_table_properties(layout = "autofit", width = 1)
  flextable::save_as_docx(
    `Table 1. Cohort characteristics` = ft_descriptive,
    path = file.path(output_dir, "Table1_cohort_characteristics.docx")
  )
} else {
  message("Table 1 saved as CSV. Install flextable for the additional Word export.")
}
