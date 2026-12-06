# Defining minimum hospital volumes for cancer surgery: a comparison of
# mortality-based threshold criteria in a nationwide Swiss cohort
# 02c Lung analysis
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

lung_data <- volume_index %>%
  filter(cohort == "lung") %>%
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
  nrow(lung_data) > 0L,
  all(model_variables %in% names(lung_data)),
  all(complete.cases(lung_data[, model_variables])),
  all(lung_data$volume > 0),
  all(lung_data$death_90 %in% c(0L, 1L))
)

lung_data %>%
  summarise(
    n_patients = n(),
    n_hospitals = n_distinct(hospital_id),
    deaths_90 = sum(death_90),
    mortality_90_pct = round(100 * mean(death_90), 2)
  ) %>%
  print()

# Search range from hospital-year volumes before index selection

lung_hospital_volume <- hospital_volume %>%
  filter(cohort == "lung")

lung_hospital_volume %>%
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

lung_search_range <- c(
  lower = as.integer(ceiling(
    quantile(lung_hospital_volume$volume, 0.01)
  )),
  upper = as.integer(floor(
    quantile(lung_hospital_volume$volume, 0.99)
  ))
)

print(lung_search_range)

stopifnot(
  identical(lung_search_range, c(lower = 1L, upper = 113L)),
  !anyNA(lung_hospital_volume$hospital_id),
  !anyNA(lung_hospital_volume$year),
  !anyDuplicated(lung_hospital_volume[c("hospital_id", "year")])
)

volume_check <- lung_data %>%
  select(hospital_id, year, volume) %>%
  mutate(hospital_id = as.character(hospital_id)) %>%
  left_join(
    lung_hospital_volume %>%
      transmute(hospital_id = as.character(hospital_id), year,
                reconstructed_volume = volume),
    by = c("hospital_id", "year")
  )

stopifnot(
  nrow(volume_check) == nrow(lung_data),
  !anyNA(volume_check$reconstructed_volume),
  all(volume_check$volume == volume_check$reconstructed_volume)
)
rm(volume_check)

# Fit using all lung index admissions

lung_model <- glmer(
  death_90 ~
    splines::ns(log_volume, df = 3) +
    splines::ns(age_mid, df = 3) +
    splines::ns(eci, df = 3) +
    gender +
    year_factor +
    (1 | hospital_id),
  data = lung_data,
  family = binomial("logit"),
  nAGQ = 1L,
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000),
    check.rankX = "stop.deficient"
  )
)

print(summary(lung_model))

stopifnot(
  length(lung_model@optinfo$conv$lme4$messages) == 0L,
  all(lung_model@optinfo$conv$opt == 0),
  !isSingular(lung_model, tol = 1e-4)
)

save(
  lung_data,
  lung_hospital_volume,
  lung_search_range,
  lung_model,
  file = file.path(output_dir, "lung_model.RData")
)

# Adjusted risks and thresholds

lung_grid <- seq.int(
  lung_search_range[["lower"]],
  lung_search_range[["upper"]]
)

beta <- fixef(lung_model)
hospital_sd <- unname(getME(lung_model, "theta"))

stopifnot(
  length(hospital_sd) == 1L,
  !isSingular(lung_model, tol = 1e-4)
)

fixed_terms <- delete.response(
  terms(lung_model, fixed.only = TRUE)
)

model_contrasts <- attr(getME(lung_model, "X"), "contrasts")

# Joint covariance: hospital SD and fixed effects

H <- lung_model@optinfo$derivs$Hessian

stopifnot(
  is.matrix(H),
  all(dim(H) == length(beta) + 1L),
  all(is.finite(H))
)

H <- (H + t(H)) / 2
V_joint <- 2 * chol2inv(chol(H))

stopifnot(isTRUE(all.equal(
  unname(V_joint[-1L, -1L, drop = FALSE]),
  unname(as.matrix(vcov(lung_model, use.hessian = TRUE))),
  tolerance = 1e-5
)))

n_quad <- 30L
J <- matrix(0, n_quad, n_quad)

J[cbind(seq_len(n_quad - 1L), 2:n_quad)] <-
  sqrt(seq_len(n_quad - 1L))

quadrature <- eigen(J + t(J), symmetric = TRUE)
quad_nodes <- quadrature$values
quad_weights <- quadrature$vectors[1L, ]^2

lung_risk_component <- function(v) {

  newdata <- lung_data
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
  lung_grid,
  lung_data$volume
)))

lung_components <- lapply(
  evaluation_grid,
  lung_risk_component
)

names(lung_components) <- as.character(evaluation_grid)

joint_se <- function(gradient) {

  variance <- as.numeric(
    crossprod(gradient, V_joint %*% gradient)
  )

  stopifnot(is.finite(variance), variance >= -1e-12)

  sqrt(max(variance, 0))
}

lung_curve <- bind_rows(lapply(lung_grid, function(v) {

  component <- lung_components[[as.character(v)]]
  risk <- component$risk

  se_logit <- joint_se(component$gradient) / (risk * (1 - risk))

  tibble(
    volume = v,
    risk = risk,
    lower = plogis(qlogis(risk) - qnorm(0.975) * se_logit),
    upper = plogis(qlogis(risk) + qnorm(0.975) * se_logit)
  )
}))

# Ten-case contrasts

increment <- 10L

contrast_grid <- lung_grid[
  (lung_grid + increment) %in% lung_grid
]

lung_contrasts <- bind_rows(lapply(contrast_grid, function(v) {

  from <- lung_components[[as.character(v)]]
  to <- lung_components[[as.character(v + increment)]]

  difference <- from$risk - to$risk
  se <- joint_se(from$gradient - to$gradient)

  tibble(
    volume = v,
    volume_plus_10 = v + increment,
    reduction_pp = 100 * difference,
    lower_pp = 100 * (difference - qnorm(0.975) * se),
    upper_pp = 100 * (difference + qnorm(0.975) * se)
  )
})) %>%
  mutate(
    ci_includes_zero = lower_pp <= 0 & upper_pp >= 0,
    detectable_reduction = lower_pp > 0
  )

# Statistical plateau
# Require an earlier detectable reduction and all subsequent evaluable
# contrasts to include zero.

lung_contrasts$plateau_candidate <- vapply(
  seq_len(nrow(lung_contrasts)),
  function(i) {
    any(lung_contrasts$detectable_reduction[seq_len(i - 1L)]) &&
      all(lung_contrasts$ci_includes_zero[
        i:nrow(lung_contrasts)
      ])
  },
  logical(1)
)

lung_plateau_threshold <- if (
  any(lung_contrasts$plateau_candidate)
) {
  min(lung_contrasts$volume[lung_contrasts$plateau_candidate])
} else {
  NA_integer_
}

# Patient-weighted reference risk

observed_risks <- vapply(
  lung_components[as.character(lung_data$volume)],
  function(x) x$risk,
  numeric(1)
)

lung_reference_risk <- mean(observed_risks)

lung_curve <- lung_curve %>%
  mutate(
    below_reference = risk < lung_reference_risk,
    sustained_below = rev(
      cumprod(as.integer(rev(below_reference)))
    ) == 1L
  )

lung_reference_threshold <- if (
  any(lung_curve$sustained_below)
) {
  min(lung_curve$volume[lung_curve$sustained_below])
} else {
  NA_integer_
}

stopifnot(
  isTRUE(lung_reference_threshold == 85L),
  is.na(lung_plateau_threshold)
)

lung_threshold_summary <- tibble(
  method = c("Statistical plateau", "Reference risk"),
  threshold = c(
    lung_plateau_threshold,
    lung_reference_threshold
  ),
  identifiable = !is.na(threshold)
)

# Plots

lung_risk_plot <- ggplot(
  lung_curve,
  aes(x = volume, y = 100 * risk)
) +
  geom_ribbon(
    aes(ymin = 100 * lower, ymax = 100 * upper),
    fill = "#2864B4", alpha = 0.18
  ) +
  geom_hline(
    yintercept = 100 * lung_reference_risk,
    linetype = "dashed", colour = "grey45"
  ) +
  geom_line(colour = "#2864B4", linewidth = 0.9) +
  labs(
    title = "Lung cancer resection",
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

lung_contrast_plot <- ggplot(
  lung_contrasts,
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
    title = "Lung: risk at volume v minus risk at volume v + 10",
    x = "Annual hospital volume before the increase",
    y = "Absolute mortality reduction (percentage points)",
    caption = "Shading: approximate pointwise 95% CI."
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(output_dir, "Lung_adjusted_risk.png"),
  plot = lung_risk_plot,
  width = 8, height = 5, dpi = 300
)

ggsave(
  file.path(output_dir, "Lung_10_case_contrasts.png"),
  plot = lung_contrast_plot,
  width = 8, height = 5, dpi = 300
)

save(
  lung_curve,
  lung_components,
  lung_contrasts,
  lung_reference_risk,
  lung_threshold_summary,
  lung_search_range,
  lung_risk_plot,
  lung_contrast_plot,
  V_joint,
  file = file.path(output_dir, "lung_curves_and_thresholds.RData")
)

tibble(
  reference_risk_pct = 100 * lung_reference_risk
) %>%
  print()

print(lung_threshold_summary)

lung_contrasts %>%
  filter(
    volume %in% c(1, 5, 10, 20, 30, 40, 50, 60, 80, 100, 103)
  ) %>%
  mutate(across(where(is.double), ~ round(.x, 3))) %>%
  print(n = Inf, width = 120)

# 1,000 hospital-cluster bootstrap replicates

run_lung_bootstrap <- function(
    data,
    model,
    search_range,
    output_dir,
    B = 1000L,
    seed = 20260922L
) {

  checkpoint_file <- file.path(
    output_dir, "lung_bootstrap_1000.rds"
  )

  search_grid <- seq.int(
    search_range[["lower"]],
    search_range[["upper"]]
  )

  increment <- 10L
  contrast_grid <- search_grid[
    (search_grid + increment) %in% search_grid
  ]

  # Freeze the original spline bases and factor coding.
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

    # Recalculate standardisation and benchmark in each bootstrap sample.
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

    # A variance boundary is not classified as absence of a plateau.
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
    isTRUE(original_check$reference_threshold == lung_reference_threshold),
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

        boot_data <- as.data.frame(X_boot[, -1L, drop = FALSE])
        names(boot_data) <- predictor_names

        boot_data$death_90 <- data$death_90[row_index]

        # Duplicate hospital draws are separate bootstrap clusters.
        boot_data$bootstrap_hospital <- factor(
          rep(seq_len(n_hospitals), lengths(sampled_rows))
        )

        result$n_admissions <- length(row_index)
        result$n_distinct_source_hospitals <-
          length(unique(sampled_hospitals))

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
          fit, X_boot, data$volume[row_index]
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
    version = "lung_bootstrap_v1",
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
      stop("Lung bootstrap checkpoint does not match the current analysis. ",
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
        stop("Software versions differ from the incomplete lung checkpoint. ",
             "Use the original environment or archive the checkpoint.")
      }
      warning("Using a completed lung bootstrap from a different software environment.")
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
    "Lung: %d completed; %d remaining.",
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
        stop("Could not replace the lung bootstrap checkpoint.")
      }

      message(sprintf(
        "Lung %d/%d: fit=%s; plateau=%s; %.1f seconds",
        b, B,
        new_result$fit_status,
        new_result$plateau_status,
        new_result$elapsed_seconds
      ))
    }
  }

  results
}

lung_bootstrap <- run_lung_bootstrap(
  data = lung_data,
  model = lung_model,
  search_range = lung_search_range,
  output_dir = output_dir,
  B = 1000L
)

lung_bootstrap_status <- lung_bootstrap %>%
  count(fit_status, plateau_status, name = "n_replicates")

lung_bootstrap_summary <- lung_bootstrap %>%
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

lung_bootstrap_issues <- lung_bootstrap %>%
  filter(
    fit_status != "ok" |
      plateau_status %in% c("variance_boundary", "covariance_failure") |
      nzchar(warnings)
  ) %>%
  select(
    replicate, fit_status, plateau_status,
    diagnostic, warnings
  )

print(lung_bootstrap_status)
print(lung_bootstrap_summary, width = 120)
print(lung_bootstrap_issues, n = 30, width = 120)

# Bootstrap threshold distributions

lung_bootstrap_file <- file.path(output_dir, "lung_bootstrap_1000.rds")

lung_bootstrap_results <- readRDS(lung_bootstrap_file)$results

stopifnot(
  nrow(lung_bootstrap_results) == 1000L,
  !anyDuplicated(lung_bootstrap_results$replicate)
)

summarise_threshold <- function(
    data, method, threshold_column, evaluable
) {

  threshold <- data[[threshold_column]]

  identified <- evaluable & is.finite(threshold)
  values <- threshold[identified]

  percentiles <- if (length(values) > 0L) {
    unname(quantile(
      values,
      probs = c(0.025, 0.50, 0.975),
      type = 7
    ))
  } else {
    rep(NA_real_, 3L)
  }

  tibble(
    method = method,
    n_attempted = nrow(data),
    n_evaluable = sum(evaluable),
    n_identified = length(values),
    identified_pct = if (sum(evaluable) > 0L) {
      100 * length(values) / sum(evaluable)
    } else {
      NA_real_
    },
    lower_95 = percentiles[1],
    median_threshold = percentiles[2],
    upper_95 = percentiles[3]
  )
}

lung_threshold_uncertainty <- bind_rows(

  summarise_threshold(
    data = lung_bootstrap_results,
    method = "Reference risk",
    threshold_column = "reference_threshold",
    evaluable = lung_bootstrap_results$fit_status %in% "ok"
  ),

  summarise_threshold(
    data = lung_bootstrap_results,
    method = "Statistical plateau",
    threshold_column = "plateau_threshold",
    evaluable =
      lung_bootstrap_results$fit_status %in% "ok" &
      lung_bootstrap_results$plateau_status %in%
      c("identified", "not_identified")
  )

) %>%
  mutate(
    original_threshold = c(lung_reference_threshold, lung_plateau_threshold),
    .after = method
  )

print(lung_threshold_uncertainty, width = 120)

saveRDS(
  lung_threshold_uncertainty,
  file = file.path(
    dirname(lung_bootstrap_file),
    "lung_threshold_uncertainty_summary.rds"
  )
)

# Classification uncertainty

# Use all qualifying elective admissions before index selection.
lung_hospital_years <- hospital_volume %>%
  filter(cohort == "lung") %>%
  select(hospital_id, year, volume)

stopifnot(
  nrow(lung_bootstrap_results) == 1000L,
  !anyDuplicated(lung_bootstrap_results$replicate),
  nrow(lung_hospital_years) == 409L,
  nrow(lung_data) == 9973L,
  !anyDuplicated(lung_hospital_years[c("hospital_id", "year")]),
  !anyNA(lung_hospital_years$volume),
  !anyNA(lung_data$volume)
)

lung_reference_draws <- lung_bootstrap_results %>%
  filter(
    fit_status == "ok",
    is.finite(reference_threshold)
  ) %>%
  select(replicate, reference_threshold)

stopifnot(nrow(lung_reference_draws) > 0L)
if (nrow(lung_reference_draws) != 878L) {
  warning("The number of identified reference thresholds differs from the published analysis (878).")
}

lung_classification_draws <- lung_reference_draws %>%
  mutate(
    n_hospital_years_below = vapply(
      reference_threshold,
      function(threshold) {
        sum(lung_hospital_years$volume < threshold)
      },
      integer(1)
    ),
    n_patients_below = vapply(
      reference_threshold,
      function(threshold) {
        sum(lung_data$volume < threshold)
      },
      integer(1)
    ),
    pct_hospital_years_below =
      100 * n_hospital_years_below / nrow(lung_hospital_years),
    pct_patients_below =
      100 * n_patients_below / nrow(lung_data)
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
      100 * mean(volumes < original_threshold),
    bootstrap_median_n = q[2],
    lower_95_n = q[1],
    upper_95_n = q[3],
    bootstrap_median_pct = 100 * q[2] / length(volumes),
    lower_95_pct = 100 * q[1] / length(volumes),
    upper_95_pct = 100 * q[3] / length(volumes)
  )
}

lung_classification_summary <- bind_rows(
  summarise_classification(
    label = "Hospital-years",
    volumes = lung_hospital_years$volume,
    bootstrap_counts =
      lung_classification_draws$n_hospital_years_below,
    original_threshold = lung_reference_threshold
  ),
  summarise_classification(
    label = "Index patients",
    volumes = lung_data$volume,
    bootstrap_counts =
      lung_classification_draws$n_patients_below,
    original_threshold = lung_reference_threshold
  )
)

lung_hospital_year_classification <- lung_hospital_years %>%
  mutate(
    below_original_threshold = volume < lung_reference_threshold,
    n_reference_identified = nrow(lung_reference_draws),
    pct_bootstrap_below = vapply(
      volume,
      function(v) {
        100 * mean(lung_reference_draws$reference_threshold > v)
      },
      numeric(1)
    )
  )

print(
  lung_classification_summary %>%
    mutate(across(where(is.double), ~ round(.x, 2))),
  width = 160
)

saveRDS(
  list(
    original_threshold = lung_reference_threshold,
    n_attempted = nrow(lung_bootstrap_results),
    n_fit_ok = sum(lung_bootstrap_results$fit_status %in% "ok"),
    n_reference_identified = nrow(lung_reference_draws),
    summary = lung_classification_summary,
    bootstrap_classifications = lung_classification_draws,
    hospital_year_classification = lung_hospital_year_classification
  ),
  file = file.path(output_dir, "lung_classification_uncertainty.rds")
)

# Sensitivity analysis: 30-day outcome — Lung

source("analysis_helpers.R", local = TRUE)

stopifnot(
  exists("evaluate_thresholds", mode = "function"),
  !anyNA(lung_data$death_30),
  !anyNA(lung_data$death_90),
  all(lung_data$death_30 %in% c(0, 1)),
  all(lung_data$death_30 <= lung_data$death_90)
)

lung_30_outcome_summary <- lung_data %>%
  summarise(
    n_patients = n(),
    deaths_30 = sum(death_30),
    mortality_30_pct = 100 * mean(death_30),
    deaths_90 = sum(death_90),
    mortality_90_pct = 100 * mean(death_90)
  )

print(lung_30_outcome_summary)

lung_30_model <- update(
  lung_model,
  formula. = death_30 ~ .,
  data = lung_data,
  na.action = na.fail
)

stopifnot(
  nobs(lung_30_model) == nobs(lung_model),
  nobs(lung_30_model) == nrow(lung_data)
)

print(summary(lung_30_model))

convergence_messages <- unlist(
  lung_30_model@optinfo$conv$lme4$messages, use.names = FALSE
)
other_messages <- convergence_messages[
  !grepl("boundary.*singular", convergence_messages, ignore.case = TRUE)
]

stopifnot(
  length(other_messages) == 0L,
  all(lung_30_model@optinfo$conv$opt == 0)
)

save(
  lung_30_model,
  lung_30_outcome_summary,
  file = file.path(output_dir, "lung_30_model.RData")
)

lung_30_results <- local({

  X <- as.matrix(getME(lung_30_model, "X"))
  beta_names <- names(fixef(lung_30_model))

  stopifnot(
    identical(colnames(X), beta_names),
    isTRUE(all.equal(
      unname(X),
      unname(as.matrix(getME(lung_model, "X"))),
      check.attributes = FALSE
    ))
  )

  search_grid <- lung_grid
  increment <- 10L
  contrast_grid <- search_grid[
    search_grid + increment <= max(search_grid)
  ]

  # All observed volumes contribute to the reference risk.
  evaluation_grid <- sort(unique(c(
    search_grid,
    lung_data$volume
  )))

  volume_columns <- grep(
    "log_volume", beta_names, fixed = TRUE
  )

  fixed_terms <- delete.response(
    terms(lung_30_model, fixed.only = TRUE)
  )

  prediction_rows <- lung_data[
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
    lung_model, X, lung_data$volume
  )

  stopifnot(
    isTRUE(check_90$reference_threshold == lung_reference_threshold),
    identical(check_90$plateau_status, "not_identified")
  )

  evaluate_30(
    lung_30_model, X, lung_data$volume
  )
})

print(tibble::as_tibble(lung_30_results), width = Inf)

saveRDS(
  lung_30_results,
  file.path(output_dir, "lung_30_threshold_results.rds")
)

# Sensitivity analysis: plateau increments of 5, 10 and 20 cases

lung_increment_sensitivity <- evaluate_increment_sensitivity(
  fit = lung_model,
  data = lung_data,
  search_upper = unname(lung_search_range[["upper"]]),
  expected_reference = lung_reference_threshold
) %>%
  mutate(cohort = "lung", .before = 1)

print(lung_increment_sensitivity, width = Inf)

saveRDS(
  lung_increment_sensitivity,
  file.path(output_dir, "lung_increment_sensitivity.rds")
)

# Comparison with the Zurich SPLG benchmark
# External numerical comparator: THO1.1, 30 cases per hospital per year.
# Applied to the NATIONAL study cohort, not a Zurich-only subgroup.
# This comparison does not assess regulatory compliance.

lung_zh_required <- c(
  "lung_curve",
  "lung_contrasts",
  "lung_threshold_summary",
  "lung_data",
  "lung_hospital_years"
)

lung_zh_missing <- lung_zh_required[
  !vapply(lung_zh_required, exists, logical(1), inherits = TRUE)
]

if (length(lung_zh_missing)) {
  stop(
    "Required objects are missing: ",
    paste(lung_zh_missing, collapse = ", "),
    ". Run/load the primary lung analysis and classification objects first."
  )
}

lung_zh_benchmark <- 30L
lung_zh_comparison_volume <- lung_zh_benchmark + 10L

lung_zh_reference <- lung_threshold_summary %>%
  filter(method == "Reference risk") %>%
  pull(threshold)

stopifnot(
  length(lung_zh_reference) == 1L,
  is.finite(lung_zh_reference),
  !anyNA(lung_data$volume),
  !anyNA(lung_hospital_years$volume),
  !anyDuplicated(lung_hospital_years[c("hospital_id", "year")])
)

lung_zh_risks <- lung_curve %>%
  filter(volume %in% c(
    lung_zh_benchmark,
    lung_zh_comparison_volume
  )) %>%
  arrange(volume) %>%
  transmute(
    volume,
    mortality_pct = 100 * risk,
    lower_95_pct = 100 * lower,
    upper_95_pct = 100 * upper
  )

stopifnot(
  nrow(lung_zh_risks) == 2L,
  identical(
    as.numeric(lung_zh_risks$volume),
    as.numeric(c(lung_zh_benchmark, lung_zh_comparison_volume))
  )
)

# Uses the existing joint-covariance contrast CI.
# Do NOT obtain this CI by subtracting the individual risk CI endpoints.
# Positive values indicate lower predicted mortality at volume 40.

lung_zh_contrast <- lung_contrasts %>%
  filter(
    volume == lung_zh_benchmark,
    volume_plus_10 == lung_zh_comparison_volume
  ) %>%
  transmute(
    volume_from = volume,
    volume_to = volume_plus_10,
    reduction_pp,
    lower_95_pp = lower_pp,
    upper_95_pp = upper_pp,
    ci_includes_zero
  )

stopifnot(nrow(lung_zh_contrast) == 1L)

# Hospital-years: qualifying admissions before index selection.
# Patients: index-admission outcome cohort.
# Below threshold means strictly lower volume.

lung_zh_boundaries <- tibble(
  boundary = c(
    "Zurich SPLG numerical benchmark",
    "Reference-risk threshold"
  ),
  threshold = c(
    lung_zh_benchmark,
    lung_zh_reference
  )
)

lung_zh_classifications <- lung_zh_boundaries %>%
  mutate(
    hospital_years_total = nrow(lung_hospital_years),

    hospital_years_below = vapply(
      threshold,
      function(t) sum(lung_hospital_years$volume < t),
      numeric(1)
    ),

    hospital_years_below_pct =
      100 * hospital_years_below / hospital_years_total,

    index_patients_total = nrow(lung_data),

    index_patients_below = vapply(
      threshold,
      function(t) sum(lung_data$volume < t),
      numeric(1)
    ),

    index_patients_below_pct =
      100 * index_patients_below / index_patients_total
  )

lung_zh_benchmark_row <- lung_zh_classifications %>%
  filter(boundary == "Zurich SPLG numerical benchmark")

lung_zh_reference_row <- lung_zh_classifications %>%
  filter(boundary == "Reference-risk threshold")

lung_zh_classification_difference <- tibble(
  comparison = "Reference threshold minus Zurich SPLG benchmark",
  benchmark = lung_zh_benchmark,
  reference_threshold = lung_zh_reference,

  additional_hospital_years_below =
    lung_zh_reference_row$hospital_years_below -
    lung_zh_benchmark_row$hospital_years_below,

  hospital_year_difference_pp =
    lung_zh_reference_row$hospital_years_below_pct -
    lung_zh_benchmark_row$hospital_years_below_pct,

  additional_index_patients_below =
    lung_zh_reference_row$index_patients_below -
    lung_zh_benchmark_row$index_patients_below,

  patient_difference_pp =
    lung_zh_reference_row$index_patients_below_pct -
    lung_zh_benchmark_row$index_patients_below_pct
)

print(lung_zh_risks, width = Inf)
print(lung_zh_contrast, width = Inf)
print(lung_zh_classifications, width = Inf)
print(lung_zh_classification_difference, width = Inf)

lung_zh_output_dir <- Sys.getenv("VOLUME_OUTPUT_DIR", unset = "results")

if (!dir.exists(lung_zh_output_dir)) {
  dir.create(lung_zh_output_dir, recursive = TRUE)
}

saveRDS(
  list(
    cohort = "lung",
    population = "National study cohort",
    outcome = "In-hospital death or death within 90 days after discharge",
    benchmark_source = "Zurich SPLG THO1.1",
    benchmark = lung_zh_benchmark,
    reference_threshold = lung_zh_reference,
    risks = lung_zh_risks,
    contrast = lung_zh_contrast,
    classifications = lung_zh_classifications,
    classification_difference = lung_zh_classification_difference
  ),
  file.path(lung_zh_output_dir, "lung_zurich_benchmark_comparison.rds")
)

# Below the volume threshold and below the reference risk
# Risks are cohort-standardised curve values, NOT individual patient risks.

stopifnot(
  exists("lung_data"),
  exists("lung_curve"),
  exists("lung_reference_risk"),
  exists("lung_threshold_summary")
)

lung_g_threshold <- lung_threshold_summary %>%
  filter(method == "Reference risk") %>%
  pull(threshold)

stopifnot(
  length(lung_g_threshold) == 1L,
  is.finite(lung_g_threshold),
  length(lung_reference_risk) == 1L,
  is.finite(lung_reference_risk),
  !anyNA(lung_data$volume)
)

lung_g_counts <- lung_data %>%
  filter(volume < lung_g_threshold) %>%
  count(volume, name = "n_index_patients") %>%
  arrange(volume)

stopifnot(
  nrow(lung_g_counts) > 0L,
  sum(lung_g_counts$n_index_patients) == 7844L
)

lung_g_curve <- lung_curve %>%
  select(volume, standardised_risk = risk)

stopifnot(!anyDuplicated(lung_g_curve$volume))

lung_g_by_volume <- lung_g_counts %>%
  left_join(lung_g_curve, by = "volume")

lung_g_missing <- which(
  !is.finite(lung_g_by_volume$standardised_risk)
)

if (length(lung_g_missing)) {

  if (!exists("lung_components")) {
    stop(
      "Some required volumes are absent from lung_curve, ",
      "and lung_components is unavailable. ",
      "Do not calculate the percentage until these risks are available."
    )
  }

  for (i in lung_g_missing) {

    v <- lung_g_by_volume$volume[i]
    component <- lung_components[[as.character(v)]]

    if (
      is.null(component) ||
      length(component$risk) != 1L ||
      !is.finite(component$risk)
    ) {
      stop("No stored standardised risk available for volume ", v, ".")
    }

    lung_g_by_volume$standardised_risk[i] <- component$risk
  }
}

stopifnot(
  all(is.finite(lung_g_by_volume$standardised_risk)),
  all(lung_g_by_volume$standardised_risk >= 0),
  all(lung_g_by_volume$standardised_risk <= 1)
)

# Apply the reference-risk condition using unrounded probabilities.

lung_g_by_volume <- lung_g_by_volume %>%
  mutate(
    standardised_mortality_pct = 100 * standardised_risk,
    reference_risk_pct = 100 * lung_reference_risk,
    below_reference_risk = standardised_risk < lung_reference_risk
  )

lung_g_summary <- lung_g_by_volume %>%
  summarise(
    reference_volume_threshold = lung_g_threshold,
    reference_risk_pct = 100 * lung_reference_risk,

    patients_below_volume_threshold = sum(n_index_patients),

    patients_also_below_reference_risk =
      sum(n_index_patients[below_reference_risk]),

    percentage_of_below_threshold_patients =
      100 * patients_also_below_reference_risk /
      patients_below_volume_threshold
  )

print(lung_g_summary, width = Inf)

saveRDS(
  lung_g_summary,
  file.path(output_dir, "lung_below_threshold_and_reference_risk_summary.rds")
)

lung_g_by_volume %>%
  filter(below_reference_risk) %>%
  select(
    volume,
    n_index_patients,
    standardised_mortality_pct,
    reference_risk_pct
  ) %>%
  print(n = Inf, width = Inf)

# Sensitivity analysis: flexibility of the volume spline

lung_spline_sensitivity <- run_spline_sensitivity(
  main_model = lung_model,
  data = lung_data,
  cohort_name = "lung",
  search_upper = unname(lung_search_range[["upper"]])
)

print(lung_spline_sensitivity, width = Inf)
