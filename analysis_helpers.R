# Defining minimum hospital volumes for cancer surgery: a comparison of
# mortality-based threshold criteria in a nationwide Swiss cohort
# Analysis helpers
# - Evaluate thresholds and increment sensitivity.
# - Fit the existing volume-spline sensitivity specifications.

# The cohort scripts also call this function with a local evaluation environment.
evaluate_thresholds <- function(fit, X, observed_volume, context = NULL) {

  if (is.null(context)) context <- parent.env(environment())
  volume_columns <- context$volume_columns
  evaluation_grid <- context$evaluation_grid
  volume_basis <- context$volume_basis
  search_grid <- context$search_grid
  contrast_grid <- context$contrast_grid
  increment <- context$increment
  quad_nodes <- context$quad_nodes
  quad_weights <- context$quad_weights

  beta <- unname(lme4::fixef(fit))
  hospital_sd <- unname(lme4::getME(fit, "theta"))

  stopifnot(
    nrow(X) > 0L,
    length(observed_volume) == nrow(X),
    length(beta) == ncol(X),
    all(is.finite(X)),
    length(hospital_sd) == 1L,
    is.finite(hospital_sd), hospital_sd >= 0,
    all(is.finite(beta)),
    length(volume_columns) > 0L,
    !anyDuplicated(volume_columns),
    all(volume_columns %in% seq_len(ncol(X))),
    length(evaluation_grid) > 0L,
    !anyDuplicated(evaluation_grid),
    all(is.finite(evaluation_grid) & evaluation_grid > 0),
    is.matrix(volume_basis),
    nrow(volume_basis) == length(evaluation_grid),
    ncol(volume_basis) == length(volume_columns),
    all(is.finite(volume_basis)),
    all(observed_volume %in% evaluation_grid),
    length(search_grid) > 0L,
    !is.unsorted(search_grid, strictly = TRUE),
    all(search_grid %in% evaluation_grid),
    length(increment) == 1L, is.finite(increment), increment > 0,
    length(contrast_grid) > 0L,
    !is.unsorted(contrast_grid, strictly = TRUE),
    all(contrast_grid %in% search_grid),
    all((contrast_grid + increment) %in% search_grid),
    length(quad_nodes) > 0L,
    length(quad_nodes) == length(quad_weights),
    all(is.finite(quad_nodes)),
    all(is.finite(quad_weights) & quad_weights >= 0),
    abs(sum(quad_weights) - 1) < 1e-10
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

  # Patient-weighted benchmark over all observed volumes.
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
  if (lme4::isSingular(fit, tol = 1e-4)) {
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

evaluate_increment_sensitivity <- function(
    fit, data, search_upper, expected_reference, search_lower = 1L
) {

  X <- as.matrix(lme4::getME(fit, "X"))
  beta_names <- names(lme4::fixef(fit))

  stopifnot(
    nrow(X) == nrow(data),
    nrow(data) > 0L,
    identical(colnames(X), beta_names),
    all(is.finite(data$volume) & data$volume > 0),
    isTRUE(all.equal(
      unname(as.numeric(model.response(model.frame(fit)))),
      unname(as.numeric(data$death_90))
    )),
    identical(as.character(lme4::getME(fit, "flist")$hospital_id),
              as.character(data$hospital_id))
  )

  stopifnot(
    length(search_lower) == 1L, length(search_upper) == 1L,
    is.finite(search_lower), is.finite(search_upper),
    search_lower == trunc(search_lower), search_upper == trunc(search_upper),
    search_lower >= 1L, search_upper >= search_lower
  )
  search_grid <- seq.int(search_lower, search_upper)

  evaluation_grid <- sort(unique(c(
    search_grid,
    data$volume
  )))

  volume_columns <- grep(
    "log_volume", beta_names, fixed = TRUE
  )

  fixed_terms <- delete.response(
    terms(fit, fixed.only = TRUE)
  )

  prediction_rows <- data[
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

  stopifnot(length(volume_columns) == 3L)
  results <- list()

  for (increment in c(10L, 5L, 20L)) {

    contrast_grid <- search_grid[
      search_grid + increment <= max(search_grid)
    ]

    stopifnot(length(contrast_grid) > 0L)

    result <- evaluate_thresholds(
      fit, X, data$volume, context = environment()
    )

    if (increment == 10L) {
      stopifnot(
        isTRUE(result$reference_threshold == expected_reference),
        identical(result$plateau_status, "not_identified")
      )
    }

    stopifnot(isTRUE(result$reference_threshold == expected_reference))

    results[[as.character(increment)]] <- tibble::tibble(
      increment = increment,
      search_lower = min(search_grid),
      search_upper = max(search_grid),
      contrast_start_lower = min(contrast_grid),
      contrast_start_upper = max(contrast_grid),
      n_evaluable_contrasts = length(contrast_grid),
      reference_threshold = result$reference_threshold,
      plateau_threshold = result$plateau_threshold,
      plateau_status = result$plateau_status,
      diagnostic = result$diagnostic
    )
  }

  dplyr::arrange(dplyr::bind_rows(results), increment)
}

run_spline_sensitivity <- function(
    main_model, data, cohort_name, search_upper, search_lower = 1L
) {

  output_dir <- Sys.getenv("VOLUME_OUTPUT_DIR", unset = "results")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  stopifnot(
    length(search_lower) == 1L, length(search_upper) == 1L,
    is.finite(search_lower), is.finite(search_upper),
    search_lower == trunc(search_lower), search_upper == trunc(search_upper),
    search_lower >= 1L, search_upper >= search_lower
  )

  evaluate_spline_fit <- function(fit, volume_df) {

    X <- as.matrix(lme4::getME(fit, "X"))
    beta_names <- names(lme4::fixef(fit))

    stopifnot(
      nrow(X) == nrow(data),
      nrow(data) > 0L,
      identical(colnames(X), beta_names),
      all(is.finite(data$volume) & data$volume > 0),
      isTRUE(all.equal(
        unname(as.numeric(model.response(model.frame(fit)))),
        unname(as.numeric(data$death_90))
      )),
      identical(as.character(lme4::getME(fit, "flist")$hospital_id),
                as.character(data$hospital_id))
    )

    search_grid <- seq.int(search_lower, search_upper)
    increment <- 10L
    contrast_grid <- search_grid[
      search_grid + increment <= max(search_grid)
    ]

    evaluation_grid <- sort(unique(c(
      search_grid,
      data$volume
    )))

    volume_columns <- grep(
      "log_volume", beta_names, fixed = TRUE
    )

    stopifnot(length(volume_columns) == volume_df,
              length(contrast_grid) > 0L)

    fixed_terms <- delete.response(
      terms(fit, fixed.only = TRUE)
    )

    prediction_rows <- data[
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

    evaluate_thresholds(fit, X, data$volume, context = environment())
  }

  fits <- list()
  rows <- list()

  for (volume_df in c(3L, 2L, 4L)) {

    message(cohort_name, ": volume spline df = ", volume_df)

    fit_warnings <- character()
    fit_error <- ""

    fit <- tryCatch(
      withCallingHandlers({

        if (volume_df == 3L) {
          main_model
        } else {
          revised_formula <- as.formula(
            sprintf(
              paste(
                ". ~ . - splines::ns(log_volume, df = 3)",
                "+ splines::ns(log_volume, df = %d)"
              ),
              volume_df
            ),
            env = environment(formula(main_model))
          )

          update(
            main_model,
            formula. = revised_formula,
            data = data,
            na.action = na.fail
          )
        }

      }, warning = function(w) {
        fit_warnings <<- c(fit_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) {
        fit_error <<- conditionMessage(e)
        NULL
      }
    )

    result <- list(
      reference_risk_pct = NA_real_,
      reference_threshold = NA_integer_,
      plateau_threshold = NA_integer_,
      plateau_status = "not_evaluated",
      diagnostic = ""
    )

    fit_status <- "error"
    singular <- NA
    convergence <- ""

    if (!is.null(fit)) {

      stopifnot(
        nobs(fit) == nobs(main_model),
        nobs(fit) == nrow(data)
      )

      fits[[paste0("df", volume_df)]] <- fit

      convergence <- paste(
        fit@optinfo$conv$lme4$messages,
        collapse = " | "
      )

      singular <- lme4::isSingular(fit, tol = 1e-4)

      convergence_messages <- as.character(unlist(
        fit@optinfo$conv$lme4$messages, use.names = FALSE
      ))
      other_messages <- convergence_messages[
        !grepl("boundary.*singular", convergence_messages, ignore.case = TRUE)
      ]

      fit_status <- if (
        length(other_messages) == 0L &&
        all(fit@optinfo$conv$opt == 0)
      ) "ok" else "convergence_problem"

      if (fit_status == "ok") {
        result <- evaluate_spline_fit(fit, volume_df)
      }
    }

    rows[[paste0("df", volume_df)]] <- tibble::tibble(
      cohort = cohort_name,
      volume_df = volume_df,
      fit_status = fit_status,
      singular = singular,
      reference_risk_pct = result$reference_risk_pct,
      reference_threshold = result$reference_threshold,
      plateau_threshold = result$plateau_threshold,
      plateau_status = result$plateau_status,
      diagnostic = paste(
        c(fit_error, convergence, result$diagnostic)[
          nzchar(c(fit_error, convergence, result$diagnostic))
        ],
        collapse = " | "
      ),
      warnings = paste(unique(fit_warnings), collapse = " | ")
    )

    saveRDS(
      list(
        summary = dplyr::arrange(dplyr::bind_rows(rows), volume_df),
        models = fits,
        search_range = c(lower = search_lower, upper = search_upper),
        increment = 10L,
        outcome = "death_90"
      ),
      file.path(
        output_dir,
        paste0(cohort_name, "_spline_sensitivity.rds")
      )
    )
  }

  dplyr::arrange(dplyr::bind_rows(rows), volume_df)
}
