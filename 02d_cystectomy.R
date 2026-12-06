# Defining minimum hospital volumes for cancer surgery: a comparison of
# mortality-based threshold criteria in a nationwide Swiss cohort
# 02d Cystectomy analysis
# - Fit mortality models and estimate volume thresholds.
# - Bootstrap uncertainty; assess 30-day outcomes, increments and spline flexibility.

suppressPackageStartupMessages({
  library(dplyr)
  library(lme4)
  library(splines)
  library(ggplot2)
})

output_dir <- Sys.getenv("VOLUME_OUTPUT_DIR", unset = "results")
if (!nzchar(output_dir)) {
  output_dir <- "results"
  Sys.setenv(VOLUME_OUTPUT_DIR = output_dir)
}

required_files <- c("volume_index.RData", "volume_cases.RData")
missing_files <- required_files[!file.exists(file.path(output_dir, required_files))]
if (length(missing_files)) {
  stop("Missing input files: ", paste(missing_files, collapse = ", "))
}
if (!file.exists("analysis_helpers.R")) {
  stop("Run this script from the repository root containing analysis_helpers.R.")
}

# Load index admissions and all qualifying admissions

load(file.path(output_dir, "volume_index.RData"))
load(file.path(output_dir, "volume_cases.RData"))

hospital_volume <- volume_cases %>%
  filter(as.character(admission_type) == "2") %>%
  count(hospital_id, year, cohort, name = "volume")

cystectomy_data <- volume_index %>%
  filter(cohort == "cystectomy") %>%
  mutate(
    hospital_id = factor(as.character(hospital_id)),
    year_factor = factor(year),
    gender = droplevels(factor(gender)),
    log_volume = log(volume)
  )

model_variables <- c(
  "death_90", "volume", "log_volume",
  "age_mid", "gender", "eci",
  "year_factor", "hospital_id"
)

stopifnot(
  nrow(cystectomy_data) > 0L,
  all(model_variables %in% names(cystectomy_data)),
  all(complete.cases(cystectomy_data[, model_variables])),
  all(cystectomy_data$volume > 0),
  all(cystectomy_data$death_90 %in% c(0L, 1L))
)

cystectomy_data %>%
  summarise(
    n_patients = n(),
    n_hospitals = n_distinct(hospital_id),
    deaths_90 = sum(death_90),
    mortality_90_pct = round(100 * mean(death_90), 2)
  ) %>%
  print()

# Search range from hospital-year volumes before index selection

cystectomy_hospital_volume <- hospital_volume %>%
  filter(cohort == "cystectomy")

cystectomy_hospital_volume %>%
  summarise(
    n_hospitals = n_distinct(hospital_id),
    n_hospital_years = n(),
    minimum = min(volume),
    p01 = quantile(volume, 0.01),
    median = median(volume),
    p99 = quantile(volume, 0.99),
    maximum = max(volume)
  ) %>%
  print()

cystectomy_search_range <- c(
  lower = as.integer(ceiling(
    quantile(cystectomy_hospital_volume$volume, 0.01)
  )),
  upper = as.integer(floor(
    quantile(cystectomy_hospital_volume$volume, 0.99)
  ))
)

print(cystectomy_search_range)

stopifnot(
  identical(cystectomy_search_range, c(lower = 1L, upper = 58L)),
  !anyNA(cystectomy_hospital_volume$hospital_id),
  !anyNA(cystectomy_hospital_volume$year),
  !anyDuplicated(cystectomy_hospital_volume[c("hospital_id", "year")])
)

volume_check <- cystectomy_data %>%
  select(hospital_id, year, volume) %>%
  mutate(hospital_id = as.character(hospital_id)) %>%
  left_join(
    cystectomy_hospital_volume %>%
      transmute(hospital_id = as.character(hospital_id), year,
                reconstructed_volume = volume),
    by = c("hospital_id", "year")
  )

stopifnot(
  nrow(volume_check) == nrow(cystectomy_data),
  !anyNA(volume_check$reconstructed_volume),
  all(volume_check$volume == volume_check$reconstructed_volume)
)
rm(volume_check)

# Fit using all cystectomy index admissions

cystectomy_model <- glmer(
  death_90 ~
    splines::ns(log_volume, df = 3) +
    splines::ns(age_mid, df = 3) +
    splines::ns(eci, df = 3) +
    gender +
    year_factor +
    (1 | hospital_id),
  data = cystectomy_data,
  family = binomial("logit"),
  nAGQ = 1L,
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000),
    check.rankX = "stop.deficient"
  )
)

print(summary(cystectomy_model))

stopifnot(
  length(cystectomy_model@optinfo$conv$lme4$messages) == 0L,
  all(cystectomy_model@optinfo$conv$opt == 0),
  !isSingular(cystectomy_model, tol = 1e-4)
)

save(
  cystectomy_data,
  cystectomy_hospital_volume,
  cystectomy_search_range,
  cystectomy_model,
  file = file.path(output_dir, "cystectomy_model.RData")
)

# Adjusted risks and thresholds

cystectomy_grid <- seq.int(
  cystectomy_search_range[["lower"]],
  cystectomy_search_range[["upper"]]
)

beta <- fixef(cystectomy_model)
hospital_sd <- unname(getME(cystectomy_model, "theta"))

stopifnot(
  length(hospital_sd) == 1L,
  !isSingular(cystectomy_model, tol = 1e-4)
)

fixed_terms <- delete.response(
  terms(cystectomy_model, fixed.only = TRUE)
)

model_contrasts <- attr(
  getME(cystectomy_model, "X"), "contrasts"
)

# Joint covariance: hospital SD and fixed effects

H <- cystectomy_model@optinfo$derivs$Hessian

stopifnot(
  is.matrix(H),
  all(dim(H) == length(beta) + 1L),
  all(is.finite(H))
)

H <- (H + t(H)) / 2
V_joint <- 2 * chol2inv(chol(H))

stopifnot(isTRUE(all.equal(
  unname(V_joint[-1L, -1L, drop = FALSE]),
  unname(as.matrix(vcov(cystectomy_model, use.hessian = TRUE))),
  tolerance = 1e-5
)))

n_quad <- 30L
J <- matrix(0, n_quad, n_quad)

J[cbind(seq_len(n_quad - 1L), 2:n_quad)] <-
  sqrt(seq_len(n_quad - 1L))

quadrature <- eigen(J + t(J), symmetric = TRUE)
quad_nodes <- quadrature$values
quad_weights <- quadrature$vectors[1L, ]^2

cystectomy_risk_component <- function(v) {

  newdata <- cystectomy_data
  newdata$volume <- v
  newdata$log_volume <- log(v)

  X <- model.matrix(
    fixed_terms,
    data = newdata,
    contrasts.arg = model_contrasts
  )[, names(beta), drop = FALSE]

  eta <- as.vector(X %*% beta)

  marginal_p <- numeric(nrow(X))
  marginal_derivative <- numeric(nrow(X))
  sd_derivative <- 0

  for (k in seq_along(quad_nodes)) {

    p <- plogis(eta + hospital_sd * quad_nodes[k])
    derivative <- p * (1 - p)

    marginal_p <- marginal_p + quad_weights[k] * p

    marginal_derivative <- marginal_derivative +
      quad_weights[k] * derivative

    sd_derivative <- sd_derivative +
      quad_weights[k] * quad_nodes[k] * mean(derivative)
  }

  list(
    risk = mean(marginal_p),
    gradient = c(
      sd_derivative,
      as.vector(crossprod(X, marginal_derivative) / nrow(X))
    )
  )
}

# All observed volumes contribute to the reference benchmark.
evaluation_grid <- sort(unique(c(
  cystectomy_grid,
  cystectomy_data$volume
)))

cystectomy_components <- lapply(
  evaluation_grid,
  cystectomy_risk_component
)

names(cystectomy_components) <- as.character(evaluation_grid)

joint_se <- function(gradient) {

  variance <- as.numeric(
    crossprod(gradient, V_joint %*% gradient)
  )

  stopifnot(is.finite(variance), variance >= -1e-12)

  sqrt(max(variance, 0))
}

cystectomy_curve <- bind_rows(
  lapply(cystectomy_grid, function(v) {

    component <- cystectomy_components[[as.character(v)]]
    risk <- component$risk

    se_logit <- joint_se(component$gradient) / (risk * (1 - risk))

    tibble(
      volume = v,
      risk = risk,
      lower = plogis(qlogis(risk) - qnorm(0.975) * se_logit),
      upper = plogis(qlogis(risk) + qnorm(0.975) * se_logit)
    )
  })
)

# Ten-case contrasts

increment <- 10L

contrast_grid <- cystectomy_grid[
  (cystectomy_grid + increment) %in% cystectomy_grid
]

cystectomy_contrasts <- bind_rows(
  lapply(contrast_grid, function(v) {

    from <- cystectomy_components[[as.character(v)]]
    to <- cystectomy_components[[as.character(v + increment)]]

    difference <- from$risk - to$risk
    se <- joint_se(from$gradient - to$gradient)

    tibble(
      volume = v,
      volume_plus_10 = v + increment,
      reduction_pp = 100 * difference,
      lower_pp = 100 * (difference - qnorm(0.975) * se),
      upper_pp = 100 * (difference + qnorm(0.975) * se)
    )
  })
) %>%
  mutate(
    ci_includes_zero = lower_pp <= 0 & upper_pp >= 0,
    detectable_reduction = lower_pp > 0
  )

# Statistical plateau
# Require an earlier detectable reduction and all subsequent evaluable
# contrasts to include zero.

cystectomy_contrasts$plateau_candidate <- vapply(
  seq_len(nrow(cystectomy_contrasts)),
  function(i) {
    any(
      cystectomy_contrasts$detectable_reduction[seq_len(i - 1L)]
    ) &&
      all(
        cystectomy_contrasts$ci_includes_zero[
          i:nrow(cystectomy_contrasts)
        ]
      )
  },
  logical(1)
)

cystectomy_plateau_threshold <- if (
  any(cystectomy_contrasts$plateau_candidate)
) {
  min(
    cystectomy_contrasts$volume[
      cystectomy_contrasts$plateau_candidate
    ]
  )
} else {
  NA_integer_
}

# Patient-weighted reference risk

observed_risks <- vapply(
  cystectomy_components[as.character(cystectomy_data$volume)],
  function(x) x$risk,
  numeric(1)
)

cystectomy_reference_risk <- mean(observed_risks)

cystectomy_curve <- cystectomy_curve %>%
  mutate(
    below_reference = risk < cystectomy_reference_risk,
    sustained_below = rev(
      cumprod(as.integer(rev(below_reference)))
    ) == 1L
  )

cystectomy_reference_threshold <- if (
  any(cystectomy_curve$sustained_below)
) {
  min(
    cystectomy_curve$volume[cystectomy_curve$sustained_below]
  )
} else {
  NA_integer_
}

stopifnot(
  isTRUE(cystectomy_reference_threshold == 18L),
  is.na(cystectomy_plateau_threshold)
)

cystectomy_threshold_summary <- tibble(
  method = c("Statistical plateau", "Reference risk"),
  threshold = c(
    cystectomy_plateau_threshold,
    cystectomy_reference_threshold
  ),
  identifiable = !is.na(threshold)
)

# Plots

cystectomy_risk_plot <- ggplot(
  cystectomy_curve,
  aes(x = volume, y = 100 * risk)
) +
  geom_ribbon(
    aes(ymin = 100 * lower, ymax = 100 * upper),
    fill = "#2864B4", alpha = 0.18
  ) +
  geom_hline(
    yintercept = 100 * cystectomy_reference_risk,
    linetype = "dashed", colour = "grey45"
  ) +
  geom_line(colour = "#2864B4", linewidth = 0.9) +
  labs(
    title = "Cystectomy for bladder cancer",
    subtitle = "Death in hospital or within 90 days after discharge",
    x = "Annual hospital volume",
    y = "Adjusted mortality (%)",
    caption = paste(
      "Shading: approximate pointwise 95% CI.",
      "Dashed line: patient-weighted reference risk.",
      sep = "\n"
    )
  ) +
  theme_classic(base_size = 12)

cystectomy_contrast_plot <- ggplot(
  cystectomy_contrasts,
  aes(x = volume, y = reduction_pp)
) +
  geom_ribbon(
    aes(ymin = lower_pp, ymax = upper_pp),
    fill = "#2864B4", alpha = 0.18
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed", colour = "grey45"
  ) +
  geom_line(colour = "#2864B4", linewidth = 0.9) +
  labs(
    title = "Cystectomy: risk at volume v minus risk at volume v + 10",
    x = "Annual hospital volume before the increase",
    y = "Absolute mortality reduction (percentage points)",
    caption = "Shading: approximate pointwise 95% CI."
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(output_dir, "Cystectomy_adjusted_risk.png"),
  plot = cystectomy_risk_plot,
  width = 8, height = 5, dpi = 300
)

ggsave(
  file.path(output_dir, "Cystectomy_10_case_contrasts.png"),
  plot = cystectomy_contrast_plot,
  width = 8, height = 5, dpi = 300
)

save(
  cystectomy_curve,
  cystectomy_components,
  cystectomy_contrasts,
  cystectomy_reference_risk,
  cystectomy_threshold_summary,
  cystectomy_search_range,
  cystectomy_risk_plot,
  cystectomy_contrast_plot,
  V_joint,
  file = file.path(
    output_dir, "cystectomy_curves_and_thresholds.RData"
  )
)

tibble(
  reference_risk_pct = 100 * cystectomy_reference_risk
) %>%
  print()

print(cystectomy_threshold_summary)

cystectomy_contrasts %>%
  filter(
    volume %in% c(1, 5, 10, 15, 20, 25, 30, 35, 40, 45, 48)
  ) %>%
  mutate(across(where(is.double), ~ round(.x, 3))) %>%
  print(n = Inf, width = 120)

cystectomy_low_volume_check <- cystectomy_data %>%
  mutate(
    volume_band = cut(
      volume,
      breaks = c(0, 1, 3, 5, 10, 20, 40, Inf),
      labels = c("1", "2–3", "4–5", "6–10",
                 "11–20", "21–40", "41+")
    )
  ) %>%
  group_by(volume_band, .drop = FALSE) %>%
  summarise(
    n_patients = n(),
    n_hospitals = n_distinct(hospital_id),
    n_hospital_years = n_distinct(hospital_id, year),
    deaths_90 = sum(death_90),
    mortality_90_pct = if_else(
      n_patients > 0L,
      round(100 * deaths_90 / n_patients, 2),
      NA_real_
    ),
    .groups = "drop"
  )

print(cystectomy_low_volume_check, n = Inf, width = 120)

# 1,000 hospital-cluster bootstrap replicates

run_cystectomy_bootstrap <- function(
    data,
    model,
    search_range,
    output_dir,
    B = 1000L,
    seed = 20260923L
) {

  checkpoint_file <- file.path(
    output_dir, "cystectomy_bootstrap_1000.rds"
  )

  search_grid <- seq.int(
    search_range[["lower"]],
    search_range[["upper"]]
  )

  increment <- 10L
  contrast_grid <- search_grid[
    (search_grid + increment) %in% search_grid
  ]

  # Freeze original spline bases and factor coding.
  X_original <- as.matrix(getME(model, "X"))
  beta_names <- names(fixef(model))

  stopifnot(
    nrow(X_original) == nrow(data),
    identical(colnames(X_original), beta_names),
    beta_names[1L] == "(Intercept)",
    length(contrast_grid) > 0L,
    isTRUE(all.equal(
      unname(as.numeric(model.response(model.frame(model)))),
      unname(as.numeric(data$death_90))
    ))
  )

  fixed_terms <- delete.response(
    terms(model, fixed.only = TRUE)
  )

  original_contrasts <- attr(getME(model, "X"), "contrasts")
  volume_columns <- grep("log_volume", beta_names, fixed = TRUE)

  stopifnot(length(volume_columns) == 3L)

  evaluation_grid <- sort(unique(c(search_grid, data$volume)))

  prediction_rows <- data[
    rep(1L, length(evaluation_grid)), ,
    drop = FALSE
  ]

  prediction_rows$volume <- evaluation_grid
  prediction_rows$log_volume <- log(evaluation_grid)

  X_prediction <- model.matrix(
    fixed_terms,
    data = prediction_rows,
    contrasts.arg = original_contrasts
  )[, beta_names, drop = FALSE]

  volume_basis <- X_prediction[, volume_columns, drop = FALSE]

  n_quad <- 30L
  J <- matrix(0, n_quad, n_quad)
  J[cbind(seq_len(n_quad - 1L), 2:n_quad)] <-
    sqrt(seq_len(n_quad - 1L))

  quadrature <- eigen(J + t(J), symmetric = TRUE)
  quad_nodes <- quadrature$values
  quad_weights <- quadrature$vectors[1L, ]^2

  predictor_names <- sprintf(
    "x%02d", seq_len(ncol(X_original) - 1L)
  )

  bootstrap_formula <- reformulate(
    c(predictor_names, "(1 | bootstrap_hospital)"),
    response = "death_90"
  )

  hospital_rows <- split(
    seq_len(nrow(data)),
    as.character(data$hospital_id)
  )

  n_hospitals <- length(hospital_rows)

  evaluate_thresholds <- function(fit, X, observed_volume) {

    beta <- unname(fixef(fit))
    hospital_sd <- unname(getME(fit, "theta"))

    stopifnot(
      length(beta) == ncol(X),
      length(hospital_sd) == 1L,
      all(is.finite(beta))
    )

    eta_without_volume <- as.vector(
      X %*% beta -
        X[, volume_columns, drop = FALSE] %*% beta[volume_columns]
    )

    risks <- numeric(length(evaluation_grid))
    gradients <- matrix(
      NA_real_,
      nrow = length(evaluation_grid),
      ncol = length(beta) + 1L
    )

    for (j in seq_along(evaluation_grid)) {

      eta <- eta_without_volume +
        sum(volume_basis[j, ] * beta[volume_columns])

      marginal_p <- numeric(nrow(X))
      marginal_derivative <- numeric(nrow(X))
      sd_derivative <- 0

      for (k in seq_along(quad_nodes)) {

        p <- plogis(eta + hospital_sd * quad_nodes[k])
        derivative <- p * (1 - p)

        marginal_p <- marginal_p + quad_weights[k] * p
        marginal_derivative <- marginal_derivative +
          quad_weights[k] * derivative

        sd_derivative <- sd_derivative +
          quad_weights[k] * quad_nodes[k] * mean(derivative)
      }

      risks[j] <- mean(marginal_p)

      beta_gradient <- as.vector(
        crossprod(X, marginal_derivative) / nrow(X)
      )

      beta_gradient[volume_columns] <-
        volume_basis[j, ] * mean(marginal_derivative)

      gradients[j, ] <- c(sd_derivative, beta_gradient)
    }

    stopifnot(all(is.finite(risks)))

    # Standardisation and benchmark are recalculated in each sample.
    reference_risk <- mean(
      risks[match(observed_volume, evaluation_grid)]
    )

    below_reference <- risks[
      match(search_grid, evaluation_grid)
    ] < reference_risk

    sustained_below <- rev(
      cumprod(as.integer(rev(below_reference)))
    ) == 1L

    result <- list(
      reference_risk_pct = 100 * reference_risk,
      reference_threshold = if (any(sustained_below)) {
        min(search_grid[sustained_below])
      } else {
        NA_integer_
      },
      plateau_threshold = NA_integer_,
      plateau_status = "not_evaluated",
      diagnostic = ""
    )

    # Boundary fits are distinct from "no plateau identified".
    if (isSingular(fit, tol = 1e-4)) {
      result$plateau_status <- "variance_boundary"
      return(result)
    }

    covariance <- tryCatch({

      H <- fit@optinfo$derivs$Hessian

      stopifnot(
        is.matrix(H),
        all(dim(H) == length(beta) + 1L),
        all(is.finite(H))
      )

      H <- (H + t(H)) / 2
      V <- 2 * chol2inv(chol(H))

      stopifnot(isTRUE(all.equal(
        unname(V[-1L, -1L, drop = FALSE]),
        unname(as.matrix(vcov(fit, use.hessian = TRUE))),
        tolerance = 1e-5
      )))

      V

    }, error = function(e) e)

    if (inherits(covariance, "error")) {
      result$plateau_status <- "covariance_failure"
      result$diagnostic <- conditionMessage(covariance)
      return(result)
    }

    i_from <- match(contrast_grid, evaluation_grid)
    i_to <- match(contrast_grid + increment, evaluation_grid)

    difference <- risks[i_from] - risks[i_to]

    gradient_difference <- gradients[i_from, , drop = FALSE] -
      gradients[i_to, , drop = FALSE]

    variance <- rowSums(
      (gradient_difference %*% covariance) * gradient_difference
    )

    if (any(!is.finite(variance) | variance < -1e-12)) {
      result$plateau_status <- "covariance_failure"
      result$diagnostic <- "Invalid contrast variance."
      return(result)
    }

    se <- sqrt(pmax(variance, 0))
    lower <- difference - qnorm(0.975) * se
    upper <- difference + qnorm(0.975) * se

    includes_zero <- lower <= 0 & upper >= 0
    detectable_reduction <- lower > 0

    candidates <- vapply(
      seq_along(contrast_grid),
      function(i) {
        any(detectable_reduction[seq_len(i - 1L)]) &&
          all(includes_zero[i:length(contrast_grid)])
      },
      logical(1)
    )

    result$plateau_status <- if (any(candidates)) {
      "identified"
    } else {
      "not_identified"
    }

    if (any(candidates)) {
      result$plateau_threshold <- min(contrast_grid[candidates])
    }

    result
  }

  original_check <- evaluate_thresholds(
    model, X_original, data$volume
  )

  print(as_tibble(original_check), width = 120)

  stopifnot(
    isTRUE(original_check$reference_threshold == cystectomy_reference_threshold),
    original_check$plateau_status == "not_identified"
  )

  run_one <- function(b) {

    started <- proc.time()[["elapsed"]]
    warnings_seen <- character()

    result <- list(
      replicate = b,
      fit_status = "error",
      n_admissions = NA_integer_,
      n_distinct_source_hospitals = NA_integer_,
      min_observed_volume = NA_real_,
      max_observed_volume = NA_real_,
      search_range_within_sample = NA,
      reference_risk_pct = NA_real_,
      reference_threshold = NA_integer_,
      plateau_threshold = NA_integer_,
      plateau_status = "not_evaluated",
      diagnostic = ""
    )

    tryCatch(
      withCallingHandlers({

        sampled_hospitals <- sample.int(
          n_hospitals, n_hospitals, replace = TRUE
        )

        sampled_rows <- hospital_rows[sampled_hospitals]
        row_index <- unlist(sampled_rows, use.names = FALSE)

        X_boot <- X_original[row_index, , drop = FALSE]
        observed_volume <- data$volume[row_index]

        boot_data <- as.data.frame(X_boot[, -1L, drop = FALSE])
        names(boot_data) <- predictor_names

        boot_data$death_90 <- data$death_90[row_index]

        # Duplicate hospital draws receive separate cluster IDs.
        boot_data$bootstrap_hospital <- factor(
          rep(seq_len(n_hospitals), lengths(sampled_rows))
        )

        result$n_admissions <- length(row_index)
        result$n_distinct_source_hospitals <-
          length(unique(sampled_hospitals))

        result$min_observed_volume <- min(observed_volume)
        result$max_observed_volume <- max(observed_volume)

        result$search_range_within_sample <-
          min(search_grid) >= min(observed_volume) &&
          max(search_grid) <= max(observed_volume)

        fit <- glmer(
          bootstrap_formula,
          data = boot_data,
          family = binomial("logit"),
          nAGQ = 1L,
          na.action = na.fail,
          control = glmerControl(
            optimizer = "bobyqa",
            optCtrl = list(maxfun = 200000),
            check.rankX = "stop.deficient"
          )
        )

        convergence_messages <- unlist(
          fit@optinfo$conv$lme4$messages,
          use.names = FALSE
        )

        other_messages <- convergence_messages[
          !grepl(
            "boundary.*singular",
            convergence_messages,
            ignore.case = TRUE
          )
        ]

        if (any(fit@optinfo$conv$opt != 0) ||
            length(other_messages) > 0L) {
          stop(paste(
            c("Convergence problem.", other_messages),
            collapse = " "
          ))
        }

        estimates <- evaluate_thresholds(
          fit, X_boot, observed_volume
        )

        result[names(estimates)] <- estimates
        result$fit_status <- "ok"

      }, warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) {
        result$diagnostic <<- conditionMessage(e)
      }
    )

    result$warnings <- paste(unique(warnings_seen), collapse = " | ")
    result$elapsed_seconds <- proc.time()[["elapsed"]] - started

    as_tibble(result)
  }

  # Prevent resuming with different data or settings.
  specification <- list(
    version = "cystectomy_bootstrap_v1",
    seed = seed,
    search_grid = search_grid,
    increment = increment,
    X = X_original,
    volume = data$volume,
    death_90 = data$death_90,
    hospital_id = as.character(data$hospital_id),
    volume_basis = volume_basis
  )

  if (file.exists(checkpoint_file)) {

    checkpoint <- readRDS(checkpoint_file)

    if (!identical(checkpoint$specification, specification)) {
      stop("Cystectomy bootstrap checkpoint does not match the current analysis. ",
           "Archive it before starting a new bootstrap.")
    }

    stopifnot(
      is.data.frame(checkpoint$results),
      !is.null(checkpoint$rng_state),
      is.numeric(checkpoint$rng_state),
      length(checkpoint$rng_state) > 1L
    )

    results <- checkpoint$results %>% arrange(replicate)

    software_versions <- function(info) {
      packages <- c(info$otherPkgs, info$loadedOnly)
      relevant <- intersect(c("lme4", "Matrix", "minqa", "nloptr"), names(packages))
      c(R = info$R.version$version.string,
        vapply(packages[sort(relevant)], function(p) p$Version, character(1)))
    }

    if (!identical(software_versions(checkpoint$session_info),
                   software_versions(sessionInfo()))) {
      if (nrow(results) < B) {
        stop("Software versions differ from the incomplete cystectomy checkpoint. ",
             "Use the original environment or archive the checkpoint.")
      }
      warning("Using a completed cystectomy bootstrap from a different software environment.")
    }

    assign(
      ".Random.seed",
      checkpoint$rng_state,
      envir = .GlobalEnv
    )

  } else {

    set.seed(seed)
    results <- tibble()

    checkpoint <- list(
      specification = specification,
      original_check = original_check,
      session_info = sessionInfo()
    )
  }

  n_completed <- nrow(results)

  stopifnot(n_completed <= B)

  if (n_completed > 0L) {
    stopifnot(identical(
      as.integer(results$replicate),
      seq_len(n_completed)
    ))
  }

  message(sprintf(
    "Cystectomy: %d completed; %d remaining.",
    n_completed, B - n_completed
  ))

  if (n_completed < B) {

    for (b in seq.int(n_completed + 1L, B)) {

      new_result <- run_one(b)
      results <- bind_rows(results, new_result)

      checkpoint$results <- results
      checkpoint$target_replicates <- B
      checkpoint$rng_state <- get(
        ".Random.seed", envir = .GlobalEnv
      )

      temporary_file <- paste0(checkpoint_file, ".tmp")
      saveRDS(checkpoint, temporary_file)

      if (!file.rename(temporary_file, checkpoint_file)) {
        stop("Could not replace the cystectomy bootstrap checkpoint.")
      }

      message(sprintf(
        "Cystectomy %d/%d: fit=%s; plateau=%s; %.1f seconds",
        b, B,
        new_result$fit_status,
        new_result$plateau_status,
        new_result$elapsed_seconds
      ))
    }
  }

  results
}

cystectomy_bootstrap <- run_cystectomy_bootstrap(
  data = cystectomy_data,
  model = cystectomy_model,
  search_range = cystectomy_search_range,
  output_dir = output_dir,
  B = 1000L
)

cystectomy_bootstrap_status <- cystectomy_bootstrap %>%
  count(fit_status, plateau_status, name = "n_replicates")

cystectomy_bootstrap_summary <- cystectomy_bootstrap %>%
  summarise(
    n_attempted = n(),
    n_fit_ok = sum(fit_status == "ok"),
    n_reference_identified = sum(
      fit_status == "ok" & !is.na(reference_threshold)
    ),
    n_plateau_evaluable = sum(
      plateau_status %in% c("identified", "not_identified")
    ),
    n_plateau_identified = sum(plateau_status == "identified"),
    n_search_outside_sample = sum(
      !search_range_within_sample, na.rm = TRUE
    ),
    total_hours = sum(elapsed_seconds) / 3600
  ) %>%
  mutate(
    reference_identified_pct = if_else(
      n_fit_ok > 0L,
      100 * n_reference_identified / n_fit_ok,
      NA_real_
    ),
    plateau_identified_pct = if_else(
      n_plateau_evaluable > 0L,
      100 * n_plateau_identified / n_plateau_evaluable,
      NA_real_
    )
  )

cystectomy_bootstrap_issues <- cystectomy_bootstrap %>%
  filter(
    fit_status != "ok" |
      plateau_status %in% c("variance_boundary", "covariance_failure") |
      nzchar(warnings)
  ) %>%
  select(
    replicate, fit_status, plateau_status,
    diagnostic, warnings
  )

cystectomy_bootstrap_support <- cystectomy_bootstrap %>%
  count(
    search_range_within_sample,
    fit_status,
    plateau_status,
    name = "n_replicates"
  )

print(cystectomy_bootstrap_status)
print(cystectomy_bootstrap_summary, width = 120)
print(cystectomy_bootstrap_issues, n = 30, width = 120)

# Inspect bootstrap coverage and diagnostics

cystectomy_bootstrap_checkpoint <- readRDS(
  file.path(output_dir, "cystectomy_bootstrap_1000.rds")
)

cystectomy_bootstrap_results <-
  cystectomy_bootstrap_checkpoint$results

stopifnot(
  nrow(cystectomy_bootstrap_results) == 1000L,
  !anyDuplicated(cystectomy_bootstrap_results$replicate)
)

print(
  as.data.frame(cystectomy_bootstrap_summary),
  row.names = FALSE
)

print(names(cystectomy_bootstrap_results))

coverage_columns <- c(
  "min_observed_volume", "max_observed_volume", "search_range_within_sample"
)
stopifnot(all(coverage_columns %in% names(cystectomy_bootstrap_results)))

if (length(coverage_columns) > 0L) {
  cystectomy_bootstrap_results %>%
    select(
      replicate,
      fit_status,
      plateau_status,
      reference_threshold,
      plateau_threshold,
      all_of(coverage_columns)
    ) %>%
    head(20) %>%
    as.data.frame() %>%
    print(row.names = FALSE)
}

cystectomy_fit_errors <- cystectomy_bootstrap_results %>%
  filter(!fit_status %in% "ok") %>%
  select(replicate, diagnostic, warnings)

for (i in seq_len(nrow(cystectomy_fit_errors))) {
  cat(
    "\nReplicate:", cystectomy_fit_errors$replicate[i],
    "\nDiagnostic:", cystectomy_fit_errors$diagnostic[i],
    "\nWarnings:", cystectomy_fit_errors$warnings[i],
    "\n"
  )
}

if (length(coverage_columns) > 0L) {
  coverage_overview <- cystectomy_bootstrap_results %>%
    group_by(across(all_of(coverage_columns))) %>%
    summarise(
      n_replicates = n(),
      n_fit_ok = sum(fit_status %in% "ok"),
      n_reference_identified = sum(
        fit_status %in% "ok" & is.finite(reference_threshold)
      ),
      n_plateau_evaluable = sum(
        fit_status %in% "ok" &
          plateau_status %in% c("identified", "not_identified")
      ),
      n_plateau_identified = sum(
        fit_status %in% "ok" & plateau_status %in% "identified"
      ),
      .groups = "drop"
    )

  print(as.data.frame(coverage_overview), row.names = FALSE)
}

# Threshold uncertainty and coverage diagnostics

summarise_cystectomy_thresholds <- function(data, coverage_group) {

  summarise_one <- function(method, column, evaluable, original) {

    values <- data[[column]][
      evaluable & is.finite(data[[column]])
    ]

    q <- if (length(values) > 0L) {
      unname(quantile(
        values,
        probs = c(0.025, 0.50, 0.975),
        type = 7
      ))
    } else {
      rep(NA_real_, 3L)
    }

    tibble(
      coverage_group = coverage_group,
      method = method,
      original_threshold = original,
      n_attempted = nrow(data),
      n_evaluable = sum(evaluable),
      n_identified = length(values),
      identified_pct = if (sum(evaluable) > 0L) {
        100 * length(values) / sum(evaluable)
      } else {
        NA_real_
      },
      lower_95 = q[1],
      median_threshold = q[2],
      upper_95 = q[3]
    )
  }

  bind_rows(
    summarise_one(
      method = "Reference risk",
      column = "reference_threshold",
      evaluable = data$fit_status %in% "ok",
      original = cystectomy_reference_threshold
    ),
    summarise_one(
      method = "Statistical plateau",
      column = "plateau_threshold",
      evaluable =
        data$fit_status %in% "ok" &
        data$plateau_status %in% c("identified", "not_identified"),
      original = cystectomy_plateau_threshold
    )
  )
}

stopifnot(
  nrow(cystectomy_bootstrap_results) == 1000L,
  !anyNA(cystectomy_bootstrap_results$search_range_within_sample)
)

cystectomy_threshold_uncertainty <-
  summarise_cystectomy_thresholds(
    cystectomy_bootstrap_results,
    coverage_group = "All replicates"
  )

# Additional diagnostic: min–max range coverage, not support at every interior volume.
cystectomy_threshold_coverage <- bind_rows(
  summarise_cystectomy_thresholds(
    cystectomy_bootstrap_results %>%
      filter(search_range_within_sample),
    coverage_group = "Search range within sample"
  ),
  summarise_cystectomy_thresholds(
    cystectomy_bootstrap_results %>%
      filter(!search_range_within_sample),
    coverage_group = "Search range outside sample"
  )
)

print(cystectomy_threshold_uncertainty, width = 180)
print(cystectomy_threshold_coverage, width = 180)

saveRDS(
  cystectomy_threshold_uncertainty,
  file = file.path(output_dir, "cystectomy_threshold_uncertainty_summary.rds")
)

saveRDS(
  cystectomy_threshold_coverage,
  file = file.path(output_dir, "cystectomy_threshold_coverage_diagnostic.rds")
)

# Classification uncertainty

# Annual volumes before index selection.
cystectomy_hospital_years <- hospital_volume %>%
  filter(cohort == "cystectomy") %>%
  select(hospital_id, year, volume)

stopifnot(
  nrow(cystectomy_bootstrap_results) == 1000L,
  !anyDuplicated(cystectomy_bootstrap_results$replicate),
  nrow(cystectomy_hospital_years) == 475L,
  nrow(cystectomy_data) == 3771L,
  !anyDuplicated(cystectomy_hospital_years[c("hospital_id", "year")]),
  !anyNA(cystectomy_hospital_years$volume),
  !anyNA(cystectomy_data$volume)
)

cystectomy_reference_draws <- cystectomy_bootstrap_results %>%
  filter(
    fit_status == "ok",
    is.finite(reference_threshold)
  ) %>%
  select(
    replicate,
    reference_threshold,
    search_range_within_sample
  )

stopifnot(nrow(cystectomy_reference_draws) > 0L)
if (nrow(cystectomy_reference_draws) != 915L) {
  warning("The number of identified reference thresholds differs from the manuscript analysis (915).")
}

# Below threshold means volume strictly less than the threshold.
cystectomy_classification_draws <- cystectomy_reference_draws %>%
  mutate(
    n_hospital_years_below = vapply(
      reference_threshold,
      function(threshold) {
        sum(cystectomy_hospital_years$volume < threshold)
      },
      integer(1)
    ),
    n_patients_below = vapply(
      reference_threshold,
      function(threshold) {
        sum(cystectomy_data$volume < threshold)
      },
      integer(1)
    ),
    pct_hospital_years_below =
      100 * n_hospital_years_below / nrow(cystectomy_hospital_years),
    pct_patients_below =
      100 * n_patients_below / nrow(cystectomy_data)
  )

summarise_classification <- function(
    label, volumes, bootstrap_counts, original_threshold
) {

  q <- unname(quantile(
    bootstrap_counts,
    probs = c(0.025, 0.50, 0.975),
    type = 7
  ))

  tibble(
    population = label,
    n_total = length(volumes),
    original_n_below = sum(volumes < original_threshold),
    original_pct_below =
      100 * original_n_below / n_total,
    bootstrap_median_n = q[2],
    lower_95_n = q[1],
    upper_95_n = q[3],
    bootstrap_median_pct = 100 * q[2] / n_total,
    lower_95_pct = 100 * q[1] / n_total,
    upper_95_pct = 100 * q[3] / n_total
  )
}

cystectomy_classification_summary <- bind_rows(
  summarise_classification(
    label = "Hospital-years",
    volumes = cystectomy_hospital_years$volume,
    bootstrap_counts =
      cystectomy_classification_draws$n_hospital_years_below,
    original_threshold = cystectomy_reference_threshold
  ),
  summarise_classification(
    label = "Index patients",
    volumes = cystectomy_data$volume,
    bootstrap_counts =
      cystectomy_classification_draws$n_patients_below,
    original_threshold = cystectomy_reference_threshold
  )
)

# Classification frequency for each hospital-year,
# conditional on an identifiable reference threshold.
cystectomy_hospital_year_classification <-
  cystectomy_hospital_years %>%
  mutate(
    below_original_threshold = volume < cystectomy_reference_threshold,
    n_reference_identified = nrow(cystectomy_reference_draws),
    pct_bootstrap_below = vapply(
      volume,
      function(v) {
        100 * mean(
          cystectomy_reference_draws$reference_threshold > v
        )
      },
      numeric(1)
    )
  )

print(
  cystectomy_classification_summary %>%
    mutate(across(where(is.double), ~ round(.x, 2))),
  width = 160
)

saveRDS(
  list(
    original_threshold = cystectomy_reference_threshold,
    n_attempted = nrow(cystectomy_bootstrap_results),
    n_fit_ok = sum(
      cystectomy_bootstrap_results$fit_status %in% "ok"
    ),
    n_reference_identified = nrow(cystectomy_reference_draws),
    summary = cystectomy_classification_summary,
    bootstrap_classifications = cystectomy_classification_draws,
    hospital_year_classification =
      cystectomy_hospital_year_classification
  ),
  file = file.path(output_dir, "cystectomy_classification_uncertainty.rds")
)

# Locate thresholds relative to bootstrap volume coverage

stopifnot(
  all(c(
    "fit_status", "reference_threshold", "plateau_threshold",
    "plateau_status", "min_observed_volume", "max_observed_volume",
    "search_range_within_sample"
  ) %in% names(cystectomy_bootstrap_results))
)

cystectomy_coverage_detail <- cystectomy_bootstrap_results %>%
  mutate(
    reference_identified =
      fit_status %in% "ok" & is.finite(reference_threshold),

    plateau_identified =
      fit_status %in% "ok" &
      plateau_status %in% "identified" &
      is.finite(plateau_threshold),

    reference_location = case_when(
      !reference_identified ~ "Not identified / fit failed",
      is.na(min_observed_volume) |
        is.na(max_observed_volume) ~ "Coverage missing",
      reference_threshold < min_observed_volume ~
        "Threshold below observed range",
      reference_threshold > max_observed_volume ~
        "Threshold above observed range",
      TRUE ~ "Threshold within observed range"
    ),

    plateau_contrast_location = case_when(
      !plateau_identified ~ "Not identified / not evaluable",
      is.na(min_observed_volume) |
        is.na(max_observed_volume) ~ "Coverage missing",
      plateau_threshold < min_observed_volume |
        plateau_threshold + increment > max_observed_volume ~
        "Threshold contrast extends outside observed range",
      TRUE ~ "Threshold contrast within observed range"
    )
  )

# Reference thresholds: location and coverage of the full search range.
cystectomy_reference_coverage_check <- cystectomy_coverage_detail %>%
  filter(reference_identified) %>%
  count(
    search_range_within_sample,
    reference_location,
    name = "n_replicates"
  ) %>%
  mutate(
    pct_of_identified = 100 * n_replicates / sum(n_replicates)
  )

# Plateaus: location of the threshold contrast and full search coverage.
cystectomy_plateau_coverage_check <- cystectomy_coverage_detail %>%
  filter(plateau_identified) %>%
  count(
    search_range_within_sample,
    plateau_contrast_location,
    name = "n_replicates"
  ) %>%
  mutate(
    pct_of_identified = 100 * n_replicates / sum(n_replicates)
  )

cystectomy_sample_range_check <- cystectomy_coverage_detail %>%
  filter(search_range_within_sample %in% FALSE) %>%
  count(
    min_observed_volume,
    max_observed_volume,
    name = "n_replicates"
  ) %>%
  arrange(desc(n_replicates))

print(
  as.data.frame(cystectomy_reference_coverage_check),
  row.names = FALSE
)

print(
  as.data.frame(cystectomy_plateau_coverage_check),
  row.names = FALSE
)

print(
  as.data.frame(cystectomy_sample_range_check),
  row.names = FALSE
)

saveRDS(
  list(
    reference = cystectomy_reference_coverage_check,
    plateau = cystectomy_plateau_coverage_check,
    observed_ranges = cystectomy_sample_range_check,
    replicate_details = cystectomy_coverage_detail
  ),
  file = file.path(output_dir, "cystectomy_threshold_location_diagnostic.rds")
)

# Sensitivity analysis: 30-day outcome

source("analysis_helpers.R", local = TRUE)

stopifnot(
  exists("evaluate_thresholds", mode = "function"),
  !anyNA(cystectomy_data$death_30),
  !anyNA(cystectomy_data$death_90),
  all(cystectomy_data$death_30 %in% c(0, 1)),
  all(cystectomy_data$death_30 <= cystectomy_data$death_90)
)

cystectomy_30_outcome_summary <- cystectomy_data %>%
  summarise(
    n_patients = n(),
    deaths_30 = sum(death_30),
    mortality_30_pct = 100 * mean(death_30),
    deaths_90 = sum(death_90),
    mortality_90_pct = 100 * mean(death_90)
  )

print(cystectomy_30_outcome_summary)

cystectomy_30_model <- update(
  cystectomy_model,
  formula. = death_30 ~ .,
  data = cystectomy_data,
  na.action = na.fail
)

stopifnot(
  nobs(cystectomy_30_model) == nobs(cystectomy_model),
  nobs(cystectomy_30_model) == nrow(cystectomy_data)
)

print(summary(cystectomy_30_model))

convergence_messages <- unlist(
  cystectomy_30_model@optinfo$conv$lme4$messages, use.names = FALSE
)
other_messages <- convergence_messages[
  !grepl("boundary.*singular", convergence_messages, ignore.case = TRUE)
]

stopifnot(
  length(other_messages) == 0L,
  all(cystectomy_30_model@optinfo$conv$opt == 0)
)

save(
  cystectomy_30_model,
  cystectomy_30_outcome_summary,
  file = file.path(output_dir, "cystectomy_30_model.RData")
)

cystectomy_30_results <- local({

  X <- as.matrix(getME(cystectomy_30_model, "X"))
  beta_names <- names(fixef(cystectomy_30_model))

  stopifnot(
    identical(colnames(X), beta_names),
    isTRUE(all.equal(
      unname(X),
      unname(as.matrix(getME(cystectomy_model, "X"))),
      check.attributes = FALSE
    ))
  )

  search_grid <- cystectomy_grid
  increment <- 10L
  contrast_grid <- search_grid[
    search_grid + increment <= max(search_grid)
  ]

  # All observed volumes contribute to the reference risk.
  evaluation_grid <- sort(unique(c(
    search_grid,
    cystectomy_data$volume
  )))

  volume_columns <- grep(
    "log_volume", beta_names, fixed = TRUE
  )

  fixed_terms <- delete.response(
    terms(cystectomy_30_model, fixed.only = TRUE)
  )

  prediction_rows <- cystectomy_data[
    rep(1L, length(evaluation_grid)), ,
    drop = FALSE
  ]

  prediction_rows$volume <- evaluation_grid
  prediction_rows$log_volume <- log(evaluation_grid)

  X_prediction <- model.matrix(
    fixed_terms,
    data = prediction_rows,
    contrasts.arg = attr(X, "contrasts")
  )[, beta_names, drop = FALSE]

  volume_basis <- X_prediction[, volume_columns, drop = FALSE]

  n_quad <- 30L
  J <- matrix(0, n_quad, n_quad)
  J[cbind(1:(n_quad - 1L), 2:n_quad)] <-
    sqrt(1:(n_quad - 1L))

  quadrature <- eigen(J + t(J), symmetric = TRUE)
  quad_nodes <- quadrature$values
  quad_weights <- quadrature$vectors[1L, ]^2

  evaluate_30 <- evaluate_thresholds
  environment(evaluate_30) <- environment()

  check_90 <- evaluate_30(
    cystectomy_model, X, cystectomy_data$volume
  )

  stopifnot(
    isTRUE(check_90$reference_threshold == cystectomy_reference_threshold),
    identical(check_90$plateau_status, "not_identified")
  )

  evaluate_30(
    cystectomy_30_model, X, cystectomy_data$volume
  )
})

print(tibble::as_tibble(cystectomy_30_results), width = Inf)

saveRDS(
  cystectomy_30_results,
  file.path(output_dir, "cystectomy_30_threshold_results.rds")
)

# Sensitivity analysis: plateau increments of 5, 10 and 20 cases

cystectomy_increment_sensitivity <- evaluate_increment_sensitivity(
  fit = cystectomy_model,
  data = cystectomy_data,
  search_upper = unname(cystectomy_search_range[["upper"]]),
  expected_reference = cystectomy_reference_threshold
) %>%
  mutate(cohort = "cystectomy", .before = 1)

print(cystectomy_increment_sensitivity, width = Inf)

saveRDS(
  cystectomy_increment_sensitivity,
  file.path(output_dir, "cystectomy_increment_sensitivity.rds")
)

# Below the volume threshold and below the reference risk
# Cohort-standardised curve values, NOT individual patient risks.

stopifnot(
  exists("cystectomy_data"),
  exists("cystectomy_curve"),
  exists("cystectomy_reference_risk"),
  exists("cystectomy_threshold_summary")
)

cyst_g_threshold <- cystectomy_threshold_summary %>%
  filter(method == "Reference risk") %>%
  pull(threshold)

stopifnot(
  length(cyst_g_threshold) == 1L,
  is.finite(cyst_g_threshold),
  length(cystectomy_reference_risk) == 1L,
  is.finite(cystectomy_reference_risk),
  !anyNA(cystectomy_data$volume)
)

cyst_g_counts <- cystectomy_data %>%
  filter(volume < cyst_g_threshold) %>%
  count(volume, name = "n_index_patients") %>%
  arrange(volume)

stopifnot(
  nrow(cyst_g_counts) > 0L,
  sum(cyst_g_counts$n_index_patients) == 2701L
)

cyst_g_curve <- cystectomy_curve %>%
  select(volume, standardised_risk = risk)

stopifnot(!anyDuplicated(cyst_g_curve$volume))

cyst_g_by_volume <- cyst_g_counts %>%
  left_join(cyst_g_curve, by = "volume")

cyst_g_missing <- which(
  !is.finite(cyst_g_by_volume$standardised_risk)
)

if (length(cyst_g_missing)) {

  if (!exists("cystectomy_components")) {
    stop(
      "Some required volumes are absent from cystectomy_curve, ",
      "and cystectomy_components is unavailable."
    )
  }

  for (i in cyst_g_missing) {

    v <- cyst_g_by_volume$volume[i]
    component <- cystectomy_components[[as.character(v)]]

    if (
      is.null(component) ||
      length(component$risk) != 1L ||
      !is.finite(component$risk)
    ) {
      stop("No stored standardised risk available for volume ", v, ".")
    }

    cyst_g_by_volume$standardised_risk[i] <- component$risk
  }
}

stopifnot(
  all(is.finite(cyst_g_by_volume$standardised_risk)),
  all(cyst_g_by_volume$standardised_risk >= 0),
  all(cyst_g_by_volume$standardised_risk <= 1)
)

# Compare unrounded probabilities with the reference risk.

cyst_g_by_volume <- cyst_g_by_volume %>%
  mutate(
    standardised_mortality_pct = 100 * standardised_risk,
    reference_risk_pct = 100 * cystectomy_reference_risk,
    below_reference_risk =
      standardised_risk < cystectomy_reference_risk
  )

cyst_g_summary <- cyst_g_by_volume %>%
  summarise(
    reference_volume_threshold = cyst_g_threshold,
    reference_risk_pct = 100 * cystectomy_reference_risk,

    patients_below_volume_threshold = sum(n_index_patients),

    patients_also_below_reference_risk =
      sum(n_index_patients[below_reference_risk]),

    percentage_of_below_threshold_patients =
      100 * patients_also_below_reference_risk /
      patients_below_volume_threshold
  )

print(cyst_g_summary, width = Inf)

saveRDS(
  cyst_g_summary,
  file.path(output_dir, "cystectomy_below_threshold_and_reference_risk_summary.rds")
)

cyst_g_by_volume %>%
  filter(below_reference_risk) %>%
  select(
    volume,
    n_index_patients,
    standardised_mortality_pct,
    reference_risk_pct
  ) %>%
  print(n = Inf, width = Inf)

# Sensitivity analysis: flexibility of the volume spline

cystectomy_spline_sensitivity <- run_spline_sensitivity(
  main_model = cystectomy_model,
  data = cystectomy_data,
  cohort_name = "cystectomy",
  search_upper = unname(cystectomy_search_range[["upper"]])
)

print(cystectomy_spline_sensitivity, width = Inf)
