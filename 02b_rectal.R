# Defining minimum hospital volumes for cancer surgery: a comparison of
# mortality-based threshold criteria in a nationwide Swiss cohort
# 02b Rectal analysis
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

load(file.path(output_dir, "volume_index.RData"))

# Prepare index admissions

rectal_data <- volume_index %>%
  filter(cohort == "rectal") %>%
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
  nrow(rectal_data) > 0L,
  all(model_variables %in% names(rectal_data)),
  all(complete.cases(rectal_data[, model_variables])),
  all(rectal_data$volume > 0),
  all(rectal_data$death_90 %in% c(0L, 1L))
)

rectal_data %>%
  summarise(
    n_patients = n(),
    n_hospitals = n_distinct(hospital_id),
    deaths_90 = sum(death_90),
    mortality_90_pct = round(100 * mean(death_90), 2)
  ) %>%
  print()

# Search range: hospital-year volume before index selection
load(file.path(output_dir, "volume_cases.RData"))

hospital_volume <- volume_cases %>%
  filter(as.character(admission_type) == "2") %>%
  count(hospital_id, year, cohort, name = "volume")

rectal_hospital_volume <- hospital_volume %>%
  filter(cohort == "rectal")

rectal_hospital_volume %>%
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

rectal_search_range <- c(
  lower = as.integer(ceiling(
    quantile(rectal_hospital_volume$volume, 0.01)
  )),
  upper = as.integer(floor(
    quantile(rectal_hospital_volume$volume, 0.99)
  ))
)

print(rectal_search_range)

stopifnot(
  identical(rectal_search_range, c(lower = 1L, upper = 45L)),
  !anyNA(rectal_hospital_volume$hospital_id),
  !anyNA(rectal_hospital_volume$year),
  !anyDuplicated(rectal_hospital_volume[c("hospital_id", "year")])
)

volume_check <- rectal_data %>%
  select(hospital_id, year, volume) %>%
  mutate(hospital_id = as.character(hospital_id)) %>%
  left_join(
    rectal_hospital_volume %>%
      transmute(hospital_id = as.character(hospital_id), year,
                reconstructed_volume = volume),
    by = c("hospital_id", "year")
  )

stopifnot(
  nrow(volume_check) == nrow(rectal_data),
  !anyNA(volume_check$reconstructed_volume),
  all(volume_check$volume == volume_check$reconstructed_volume)
)
rm(volume_check)

# Fit the model using all rectal index admissions

rectal_model <- glmer(
  death_90 ~
    splines::ns(log_volume, df = 3) +
    splines::ns(age_mid, df = 3) +
    splines::ns(eci, df = 3) +
    gender +
    year_factor +
    (1 | hospital_id),
  data = rectal_data,
  family = binomial("logit"),
  nAGQ = 1L,
  na.action = na.fail,
  control = glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000),
    check.rankX = "stop.deficient"
  )
)

print(summary(rectal_model))

stopifnot(
  length(rectal_model@optinfo$conv$lme4$messages) == 0L,
  all(rectal_model@optinfo$conv$opt == 0),
  !isSingular(rectal_model, tol = 1e-4)
)

save(
  rectal_data,
  rectal_hospital_volume,
  rectal_search_range,
  rectal_model,
  file = file.path(output_dir, "rectal_model.RData")
)

# Adjusted risks and thresholds

rectal_grid <- seq.int(
  rectal_search_range[["lower"]],
  rectal_search_range[["upper"]]
)

beta <- fixef(rectal_model)
hospital_sd <- unname(getME(rectal_model, "theta"))

stopifnot(
  length(hospital_sd) == 1L,
  !isSingular(rectal_model, tol = 1e-4)
)

fixed_terms <- delete.response(
  terms(rectal_model, fixed.only = TRUE)
)

model_contrasts <- attr(getME(rectal_model, "X"), "contrasts")

# Joint covariance: hospital SD and fixed effects

H <- rectal_model@optinfo$derivs$Hessian

stopifnot(
  is.matrix(H),
  all(dim(H) == length(beta) + 1L),
  all(is.finite(H))
)

H <- (H + t(H)) / 2
V_joint <- 2 * chol2inv(chol(H))

stopifnot(isTRUE(all.equal(
  unname(V_joint[-1L, -1L, drop = FALSE]),
  unname(as.matrix(vcov(rectal_model, use.hessian = TRUE))),
  tolerance = 1e-5
)))

n_quad <- 30L
J <- matrix(0, n_quad, n_quad)

J[cbind(seq_len(n_quad - 1L), 2:n_quad)] <-
  sqrt(seq_len(n_quad - 1L))

quadrature <- eigen(J + t(J), symmetric = TRUE)
quad_nodes <- quadrature$values
quad_weights <- quadrature$vectors[1L, ]^2

rectal_risk_component <- function(v) {

  newdata <- rectal_data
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

# Observed volumes above 45 also contribute to the reference benchmark.
evaluation_grid <- sort(unique(c(
  rectal_grid,
  rectal_data$volume
)))

rectal_components <- lapply(
  evaluation_grid,
  rectal_risk_component
)

names(rectal_components) <- as.character(evaluation_grid)

joint_se <- function(gradient) {

  variance <- as.numeric(
    crossprod(gradient, V_joint %*% gradient)
  )

  stopifnot(is.finite(variance), variance >= -1e-12)

  sqrt(max(variance, 0))
}

rectal_curve <- bind_rows(lapply(rectal_grid, function(v) {

  component <- rectal_components[[as.character(v)]]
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

contrast_grid <- rectal_grid[
  (rectal_grid + increment) %in% rectal_grid
]

rectal_contrasts <- bind_rows(lapply(contrast_grid, function(v) {

  from <- rectal_components[[as.character(v)]]
  to <- rectal_components[[as.character(v + increment)]]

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

rectal_contrasts$plateau_candidate <- vapply(
  seq_len(nrow(rectal_contrasts)),
  function(i) {
    any(rectal_contrasts$detectable_reduction[seq_len(i - 1L)]) &&
      all(rectal_contrasts$ci_includes_zero[
        i:nrow(rectal_contrasts)
      ])
  },
  logical(1)
)

rectal_plateau_threshold <- if (
  any(rectal_contrasts$plateau_candidate)
) {
  min(rectal_contrasts$volume[rectal_contrasts$plateau_candidate])
} else {
  NA_integer_
}

# Patient-weighted reference risk

observed_risks <- vapply(
  rectal_components[as.character(rectal_data$volume)],
  function(x) x$risk,
  numeric(1)
)

rectal_reference_risk <- mean(observed_risks)

rectal_curve <- rectal_curve %>%
  mutate(
    below_reference = risk < rectal_reference_risk,
    sustained_below = rev(
      cumprod(as.integer(rev(below_reference)))
    ) == 1L
  )

rectal_reference_threshold <- if (
  any(rectal_curve$sustained_below)
) {
  min(rectal_curve$volume[rectal_curve$sustained_below])
} else {
  NA_integer_
}

stopifnot(
  isTRUE(rectal_reference_threshold == 24L),
  is.na(rectal_plateau_threshold)
)

rectal_threshold_summary <- tibble(
  method = c("Statistical plateau", "Reference risk"),
  threshold = c(
    rectal_plateau_threshold,
    rectal_reference_threshold
  ),
  identifiable = !is.na(threshold)
)

# Plots

rectal_risk_plot <- ggplot(
  rectal_curve,
  aes(x = volume, y = 100 * risk)
) +
  geom_ribbon(
    aes(ymin = 100 * lower, ymax = 100 * upper),
    fill = "#2864B4", alpha = 0.18
  ) +
  geom_hline(
    yintercept = 100 * rectal_reference_risk,
    linetype = "dashed", colour = "grey45"
  ) +
  geom_line(colour = "#2864B4", linewidth = 0.9) +
  labs(
    title = "Rectal cancer resection",
    subtitle = "Death in hospital or within 90 days after discharge",
    x = "Annual hospital volume",
    y = "Adjusted mortality (%)",
    caption = paste(
      "Shading: approximate pointwise 95% CI.",
      "Dashed line: patient-weighted reference risk."
    )
  ) +
  theme_classic(base_size = 12)

rectal_contrast_plot <- ggplot(
  rectal_contrasts,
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
    title = "Rectal: risk at volume v minus risk at volume v + 10",
    x = "Annual hospital volume before the increase",
    y = "Absolute mortality reduction (percentage points)",
    caption = "Shading: approximate pointwise 95% CI."
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(output_dir, "Rectal_adjusted_risk.png"),
  plot = rectal_risk_plot,
  width = 8, height = 5, dpi = 300
)

ggsave(
  file.path(output_dir, "Rectal_10_case_contrasts.png"),
  plot = rectal_contrast_plot,
  width = 8, height = 5, dpi = 300
)

save(
  rectal_curve,
  rectal_components,
  rectal_contrasts,
  rectal_reference_risk,
  rectal_threshold_summary,
  rectal_search_range,
  rectal_risk_plot,
  rectal_contrast_plot,
  V_joint,
  file = file.path(output_dir, "rectal_curves_and_thresholds.RData")
)

tibble(
  reference_risk_pct = 100 * rectal_reference_risk
) %>%
  print()

print(rectal_threshold_summary)

rectal_contrasts %>%
  filter(volume %in% c(1, 5, 10, 15, 20, 25, 30, 35)) %>%
  mutate(across(where(is.double), ~ round(.x, 3))) %>%
  print(width = 120)

# 1,000 hospital-cluster bootstrap replicates


run_rectal_bootstrap <- function(
    data,
    model,
    search_range,
    output_dir,
    B = 1000L,
    seed = 20260921L
) {

  checkpoint_file <- file.path(
    output_dir, "rectal_bootstrap_1000.rds"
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
    isTRUE(original_check$reference_threshold == rectal_reference_threshold),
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

  # Store input information to prevent resuming with different data.
  specification <- list(
    version = "rectal_bootstrap_v1",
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
      stop("Rectal bootstrap checkpoint does not match the current analysis. ",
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
        stop("Software versions differ from the incomplete rectal checkpoint. ",
             "Use the original environment or archive the checkpoint.")
      }
      warning("Using a completed rectal bootstrap from a different software environment.")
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
    "Rectal: %d completed; %d remaining.",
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
        stop("Could not replace the rectal bootstrap checkpoint.")
      }

      message(sprintf(
        "Rectal %d/%d: fit=%s; plateau=%s; %.1f seconds",
        b, B,
        new_result$fit_status,
        new_result$plateau_status,
        new_result$elapsed_seconds
      ))
    }
  }

  results
}

rectal_bootstrap <- run_rectal_bootstrap(
  data = rectal_data,
  model = rectal_model,
  search_range = rectal_search_range,
  output_dir = output_dir,
  B = 1000L
)

rectal_bootstrap_status <- rectal_bootstrap %>%
  count(fit_status, plateau_status, name = "n_replicates")

rectal_bootstrap_summary <- rectal_bootstrap %>%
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

rectal_bootstrap_issues <- rectal_bootstrap %>%
  filter(
    fit_status != "ok" |
      plateau_status %in% c("variance_boundary", "covariance_failure") |
      nzchar(warnings)
  ) %>%
  select(
    replicate, fit_status, plateau_status,
    diagnostic, warnings
  )

print(rectal_bootstrap_status)
print(rectal_bootstrap_summary, width = 120)
print(rectal_bootstrap_issues, n = 30, width = 120)

# Bootstrap threshold distributions


rectal_bootstrap_file <- file.path(output_dir, "rectal_bootstrap_1000.rds")

rectal_bootstrap_results <- readRDS(rectal_bootstrap_file)$results

stopifnot(
  nrow(rectal_bootstrap_results) == 1000L,
  !anyDuplicated(rectal_bootstrap_results$replicate)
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

rectal_threshold_uncertainty <- bind_rows(

  summarise_threshold(
    data = rectal_bootstrap_results,
    method = "Reference risk",
    threshold_column = "reference_threshold",
    evaluable = rectal_bootstrap_results$fit_status %in% "ok"
  ),

  summarise_threshold(
    data = rectal_bootstrap_results,
    method = "Statistical plateau",
    threshold_column = "plateau_threshold",
    evaluable =
      rectal_bootstrap_results$fit_status %in% "ok" &
      rectal_bootstrap_results$plateau_status %in%
      c("identified", "not_identified")
  )

) %>%
  mutate(
    original_threshold = c(rectal_reference_threshold, rectal_plateau_threshold),
    .after = method
  )

print(rectal_threshold_uncertainty, width = 120)

rectal_fit_errors <- rectal_bootstrap_results %>%
  filter(!fit_status %in% "ok") %>%
  select(
    replicate, fit_status, plateau_status,
    diagnostic, warnings
  )

for (i in seq_len(nrow(rectal_fit_errors))) {
  cat(
    "\nReplicate:", rectal_fit_errors$replicate[i],
    "\nDiagnostic:", rectal_fit_errors$diagnostic[i],
    "\nWarnings:", rectal_fit_errors$warnings[i],
    "\n"
  )
}

saveRDS(
  rectal_threshold_uncertainty,
  file = file.path(
    dirname(rectal_bootstrap_file),
    "rectal_threshold_uncertainty_summary.rds"
  )
)

# Classification uncertainty


# Use all qualifying elective admissions before index selection.
rectal_hospital_years <- hospital_volume %>%
  filter(cohort == "rectal") %>%
  select(hospital_id, year, volume)

stopifnot(
  nrow(rectal_bootstrap_results) == 1000L,
  !anyDuplicated(rectal_bootstrap_results$replicate),
  nrow(rectal_hospital_years) == 687L,
  nrow(rectal_data) == 6970L,
  !anyDuplicated(rectal_hospital_years[c("hospital_id", "year")]),
  !anyNA(rectal_hospital_years$volume),
  !anyNA(rectal_data$volume)
)

rectal_reference_draws <- rectal_bootstrap_results %>%
  filter(
    fit_status == "ok",
    is.finite(reference_threshold)
  ) %>%
  select(replicate, reference_threshold)

stopifnot(nrow(rectal_reference_draws) > 0L)
if (nrow(rectal_reference_draws) != 965L) {
  warning("The number of identified reference thresholds differs from the published analysis (965).")
}

# Apply each threshold to the ORIGINAL population.
# Below threshold means volume strictly less than the threshold.
rectal_classification_draws <- rectal_reference_draws %>%
  mutate(
    n_hospital_years_below = vapply(
      reference_threshold,
      function(threshold) {
        sum(rectal_hospital_years$volume < threshold)
      },
      integer(1)
    ),
    n_patients_below = vapply(
      reference_threshold,
      function(threshold) {
        sum(rectal_data$volume < threshold)
      },
      integer(1)
    ),
    pct_hospital_years_below =
      100 * n_hospital_years_below / nrow(rectal_hospital_years),
    pct_patients_below =
      100 * n_patients_below / nrow(rectal_data)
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

rectal_classification_summary <- bind_rows(
  summarise_classification(
    label = "Hospital-years",
    volumes = rectal_hospital_years$volume,
    bootstrap_counts =
      rectal_classification_draws$n_hospital_years_below,
    original_threshold = rectal_reference_threshold
  ),
  summarise_classification(
    label = "Index patients",
    volumes = rectal_data$volume,
    bootstrap_counts =
      rectal_classification_draws$n_patients_below,
    original_threshold = rectal_reference_threshold
  )
)

# Classification frequency for each hospital-year,
# conditional on an identifiable reference threshold.
rectal_hospital_year_classification <- rectal_hospital_years %>%
  mutate(
    below_original_threshold = volume < rectal_reference_threshold,
    n_reference_identified = nrow(rectal_reference_draws),
    pct_bootstrap_below = vapply(
      volume,
      function(v) {
        100 * mean(rectal_reference_draws$reference_threshold > v)
      },
      numeric(1)
    )
  )

print(
  rectal_classification_summary %>%
    mutate(across(where(is.double), ~ round(.x, 2))),
  width = 160
)

saveRDS(
  list(
    original_threshold = rectal_reference_threshold,
    n_attempted = nrow(rectal_bootstrap_results),
    n_fit_ok = sum(rectal_bootstrap_results$fit_status %in% "ok"),
    n_reference_identified = nrow(rectal_reference_draws),
    summary = rectal_classification_summary,
    bootstrap_classifications = rectal_classification_draws,
    hospital_year_classification = rectal_hospital_year_classification
  ),
  file = file.path(output_dir, "rectal_classification_uncertainty.rds")
)

# Sensitivity analysis: 30-day outcome — Rectal

evaluate_thresholds <- function(fit, X, observed_volume) {

  beta <- unname(lme4::fixef(fit))
  hospital_sd <- unname(lme4::getME(fit, "theta"))

  stopifnot(
    length(beta) == ncol(X),
    length(hospital_sd) == 1L,
    all(is.finite(beta)),
    all(observed_volume %in% evaluation_grid)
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

  reference_risk <- mean(
    risks[match(observed_volume, evaluation_grid)]
  )

  search_risks <- risks[match(search_grid, evaluation_grid)]
  below_reference <- search_risks < reference_risk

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
    plateau_status = NA_character_,
    diagnostic = ""
  )

  # Boundary fits do not support the joint Wald calculation used here.
  if (lme4::isSingular(fit, tol = 1e-4)) {
    result$plateau_status <- "variance_boundary"
    return(result)
  }

  covariance <- tryCatch({

    H <- fit@optinfo$derivs$Hessian

    stopifnot(
      is.matrix(H),
      nrow(H) == length(beta) + 1L,
      ncol(H) == length(beta) + 1L,
      all(is.finite(H))
    )

    H <- (H + t(H)) / 2
    V <- 2 * chol2inv(chol(H))

    V_beta <- as.matrix(vcov(fit, use.hessian = TRUE))

    stopifnot(isTRUE(all.equal(
      unname(V[-1L, -1L, drop = FALSE]),
      unname(V_beta),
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

  plateau_candidate <- vapply(
    seq_along(contrast_grid),
    function(i) {
      any(detectable_reduction[seq_len(i - 1L)]) &&
        all(includes_zero[i:length(contrast_grid)])
    },
    logical(1)
  )

  if (any(plateau_candidate)) {
    result$plateau_threshold <- min(
      contrast_grid[plateau_candidate]
    )
    result$plateau_status <- "identified"
  } else {
    result$plateau_status <- "not_identified"
  }

  result
}


stopifnot(
  exists("evaluate_thresholds", mode = "function"),
  !anyNA(rectal_data$death_30),
  !anyNA(rectal_data$death_90),
  all(rectal_data$death_30 %in% c(0, 1)),
  all(rectal_data$death_30 <= rectal_data$death_90)
)

rectal_30_outcome_summary <- rectal_data %>%
  summarise(
    n_patients = n(),
    deaths_30 = sum(death_30),
    mortality_30_pct = 100 * mean(death_30),
    deaths_90 = sum(death_90),
    mortality_90_pct = 100 * mean(death_90)
  )

print(rectal_30_outcome_summary)

rectal_30_model <- update(
  rectal_model,
  formula. = death_30 ~ .,
  data = rectal_data,
  na.action = na.fail
)

stopifnot(
  nobs(rectal_30_model) == nobs(rectal_model),
  nobs(rectal_30_model) == nrow(rectal_data)
)

print(summary(rectal_30_model))

convergence_messages <- unlist(
  rectal_30_model@optinfo$conv$lme4$messages, use.names = FALSE
)
other_messages <- convergence_messages[
  !grepl("boundary.*singular", convergence_messages, ignore.case = TRUE)
]

stopifnot(
  length(other_messages) == 0L,
  all(rectal_30_model@optinfo$conv$opt == 0)
)

rectal_30_results <- local({

  X <- as.matrix(getME(rectal_30_model, "X"))
  beta_names <- names(fixef(rectal_30_model))

  stopifnot(
    identical(colnames(X), beta_names),
    isTRUE(all.equal(
      unname(X),
      unname(as.matrix(getME(rectal_model, "X"))),
      check.attributes = FALSE
    ))
  )

  search_grid <- rectal_grid
  increment <- 10L
  contrast_grid <- search_grid[
    search_grid + increment <= max(search_grid)
  ]

  # Include observed volumes beyond the search limit in the reference risk.
  evaluation_grid <- sort(unique(c(
    search_grid,
    rectal_data$volume
  )))

  volume_columns <- grep(
    "log_volume", beta_names, fixed = TRUE
  )

  fixed_terms <- delete.response(
    terms(rectal_30_model, fixed.only = TRUE)
  )

  prediction_rows <- rectal_data[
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
    rectal_model, X, rectal_data$volume
  )

  stopifnot(
    isTRUE(check_90$reference_threshold == rectal_reference_threshold),
    identical(check_90$plateau_status, "not_identified")
  )

  evaluate_30(
    rectal_30_model, X, rectal_data$volume
  )
})

print(tibble::as_tibble(rectal_30_results), width = Inf)

save(
  rectal_30_model,
  rectal_30_outcome_summary,
  file = file.path(output_dir, "rectal_30_model.RData")
)

saveRDS(
  rectal_30_results,
  file.path(output_dir, "rectal_30_threshold_results.rds")
)


# Sensitivity analysis: plateau increments of 5, 10 and 20 cases

source("analysis_helpers.R", local = TRUE)

rectal_increment_sensitivity <- evaluate_increment_sensitivity(
  fit = rectal_model,
  data = rectal_data,
  search_upper = unname(rectal_search_range[["upper"]]),
  expected_reference = rectal_reference_threshold
) %>%
  mutate(cohort = "rectal", .before = 1)

print(rectal_increment_sensitivity, width = Inf)

saveRDS(
  rectal_increment_sensitivity,
  file.path(output_dir, "rectal_increment_sensitivity.rds")
)

# Sensitivity analysis: flexibility of the volume spline

rectal_spline_sensitivity <- run_spline_sensitivity(
  main_model = rectal_model,
  data = rectal_data,
  cohort_name = "rectal",
  search_upper = unname(rectal_search_range[["upper"]])
)

print(rectal_spline_sensitivity, width = Inf)
