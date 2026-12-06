# Defining minimum hospital volumes for cancer surgery: a comparison of
# mortality-based threshold criteria in a nationwide Swiss cohort
# 02a Colon analysis
# - Fit mortality models and estimate volume thresholds.
# - Bootstrap uncertainty; assess 30-day outcomes, increments and spline flexibility.

library(dplyr)
library(ggplot2)
library(lme4)
library(splines)
library(patchwork)

# Paths

output_dir <- Sys.getenv("VOLUME_OUTPUT_DIR", unset = "results")
if (!nzchar(output_dir)) {
  output_dir <- "results"
  Sys.setenv(VOLUME_OUTPUT_DIR = output_dir)
}

analysis_file <- file.path(output_dir, "volume_index.RData")
helpers_file <- "analysis_helpers.R"

if (!file.exists(helpers_file)) {
  stop("Run this script from the repository root containing analysis_helpers.R.")
}

if (!file.exists(analysis_file)) {
  stop("Analysis dataset not found: ", analysis_file)
}

analysis_objects <- load(analysis_file)
stopifnot(all(c("volume_index", "hospital_volume") %in% analysis_objects))

# Prepare colon cohort

colon_data <- volume_index %>%
  filter(cohort == "colon") %>%
  mutate(
    hospital_id = factor(hospital_id),
    year_factor = factor(year),
    gender = droplevels(gender),
    log_volume = log(volume)
  )

model_variables <- c(
  "death_90", "volume", "log_volume",
  "age_mid", "gender", "eci",
  "year_factor", "hospital_id"
)

stopifnot(
  nrow(colon_data) > 0L,
  all(model_variables %in% names(colon_data)),
  all(complete.cases(colon_data[, model_variables])),
  all(colon_data$volume > 0),
  all(colon_data$death_90 %in% c(0L, 1L))
)

colon_data %>%
  summarise(
    n_patients = n(),
    n_hospitals = n_distinct(hospital_id),
    deaths_90 = sum(death_90),
    mortality_90_pct = round(100 * mean(death_90), 2)
  )

hospital_volume %>%
  filter(cohort == "colon") %>%
  transmute(hospital_id = as.character(hospital_id)) %>%
  distinct() %>%
  anti_join(
    colon_data %>%
      transmute(hospital_id = as.character(hospital_id)) %>%
      distinct(),
    by = "hospital_id"
  ) %>%
  summarise(n_hospitals_without_index_patients = n()) %>%
  print()

colon_volume_distribution <- colon_data %>%
  mutate(
    volume_band = cut(
      volume,
      breaks = c(0, 10, 20, 30, 40, 50, 60, 70, 80, 90, Inf),
      labels = c(
        "1–10", "11–20", "21–30", "31–40", "41–50",
        "51–60", "61–70", "71–80", "81–90", "91+"
      ),
      right = TRUE
    )
  ) %>%
  group_by(volume_band, .drop = FALSE) %>%
  summarise(
    n_index_hospital_years = n_distinct(hospital_id, year),
    n_patients = n(),
    deaths_90 = sum(death_90),
    .groups = "drop"
  )

print(colon_volume_distribution, n = Inf)

hospital_volume %>%
  filter(cohort == "colon") %>%
  summarise(
    minimum = min(volume),
    p01 = quantile(volume, 0.01, names = FALSE),
    p05 = quantile(volume, 0.05, names = FALSE),
    median = median(volume),
    p95 = quantile(volume, 0.95, names = FALSE),
    p99 = quantile(volume, 0.99, names = FALSE),
    maximum = max(volume)
  )

colon_hospital_volumes <- hospital_volume %>%
  filter(cohort == "colon")

colon_search_range <- c(
  lower = as.integer(ceiling(quantile(colon_hospital_volumes$volume, 0.01))),
  upper = as.integer(floor(quantile(colon_hospital_volumes$volume, 0.99)))
)

stopifnot(identical(colon_search_range, c(lower = 1L, upper = 67L)))

# Adjusted volume–mortality model

colon_model <- lme4::glmer(
  death_90 ~
    splines::ns(log_volume, df = 3) +
    splines::ns(age_mid, df = 3) +
    splines::ns(eci, df = 3) +
    gender +
    year_factor +
    (1 | hospital_id),
  data = colon_data,
  family = binomial(link = "logit"),
  nAGQ = 1L,
  na.action = na.fail,
  control = lme4::glmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000),
    check.rankX = "stop.deficient"
  )
)

summary(colon_model)

colon_model@optinfo$conv$lme4$messages

stopifnot(
  !lme4::isSingular(colon_model, tol = 1e-4),
  all(colon_model@optinfo$conv$opt == 0),
  length(colon_model@optinfo$conv$lme4$messages) == 0L
)

# Marginally standardised mortality curve

hospital_sd <- sqrt(
  as.numeric(lme4::VarCorr(colon_model)$hospital_id[1, 1])
)

volume_grid <- seq.int(
  colon_search_range["lower"],
  colon_search_range["upper"]
)

standardised_risk <- function(v) {

  newdata <- colon_data
  newdata$volume <- v
  newdata$log_volume <- log(v)

  eta <- predict(
    colon_model,
    newdata = newdata,
    type = "link",
    re.form = NA
  )

  if (hospital_sd == 0) {
    return(mean(plogis(eta)))
  }

  integrand <- function(z) {
    vapply(
      z,
      function(z_value) {
        mean(plogis(eta + hospital_sd * z_value)) *
          dnorm(z_value)
      },
      numeric(1)
    )
  }

  integrate(
    integrand,
    lower = -Inf,
    upper = Inf,
    rel.tol = 1e-7
  )$value
}

colon_risk_curve <- tibble(
  volume = volume_grid,
  risk = vapply(volume_grid, standardised_risk, numeric(1))
)

colon_risk_plot <- ggplot(
  colon_risk_curve,
  aes(x = volume, y = 100 * risk)
) +
  geom_line(linewidth = 1, colour = "#2166AC") +
  labs(
    x = "Annual hospital volume",
    y = "Adjusted mortality (%)",
    subtitle = "Death in hospital or within 90 days after discharge"
  ) +
  theme_classic(base_size = 12)

colon_risk_plot

ggsave(
  filename = file.path(output_dir, "Colon_adjusted_mortality_curve.pdf"),
  plot = colon_risk_plot,
  width = 7,
  height = 5,
  units = "in"
)

# Intermediate validation: fixed-effect-only pointwise confidence intervals.
# Not used for the final manuscript intervals; see joint parameter uncertainty.
# Standardisation population and fitted spline knots remain unchanged.

beta <- lme4::fixef(colon_model)
V_beta <- as.matrix(vcov(colon_model))
V_beta <- V_beta[names(beta), names(beta), drop = FALSE]

fixed_terms <- delete.response(
  terms(colon_model, fixed.only = TRUE)
)

model_contrasts <- attr(lme4::getME(colon_model, "X"), "contrasts")

hospital_sd <- sqrt(
  as.numeric(lme4::VarCorr(colon_model)$hospital_id[1, 1])
)

n_quad <- 30L
J <- matrix(0, n_quad, n_quad)
J[cbind(1:(n_quad - 1L), 2:n_quad)] <- sqrt(1:(n_quad - 1L))
J <- J + t(J)

quad <- eigen(J, symmetric = TRUE)
quad_nodes <- quad$values
quad_weights <- quad$vectors[1, ]^2

risk_with_ci <- function(v) {

  newdata <- colon_data
  newdata$volume <- v
  newdata$log_volume <- log(v)

  X <- model.matrix(
    fixed_terms,
    data = newdata,
    contrasts.arg = model_contrasts
  )
  X <- X[, names(beta), drop = FALSE]

  eta <- as.vector(X %*% beta)

  p_marginal <- numeric(length(eta))
  dp_marginal <- numeric(length(eta))

  for (k in seq_along(quad_nodes)) {
    p <- plogis(eta + hospital_sd * quad_nodes[k])

    p_marginal <- p_marginal + quad_weights[k] * p
    dp_marginal <- dp_marginal + quad_weights[k] * p * (1 - p)
  }

  risk <- mean(p_marginal)

  gradient <- as.vector(
    crossprod(X, dp_marginal) / nrow(X)
  )

  variance <- as.numeric(
    crossprod(gradient, V_beta %*% gradient)
  )

  se_logit <- sqrt(max(variance, 0)) / (risk * (1 - risk))

  tibble(
    volume = v,
    risk = risk,
    lower = plogis(qlogis(risk) - qnorm(0.975) * se_logit),
    upper = plogis(qlogis(risk) + qnorm(0.975) * se_logit)
  )
}

colon_curve_ci <- bind_rows(
  lapply(volume_grid, risk_with_ci)
)

stopifnot(
  identical(colon_curve_ci$volume, colon_risk_curve$volume),
  max(abs(colon_curve_ci$risk - colon_risk_curve$risk)) < 1e-5
)

x_limits <- c(0, max(colon_hospital_volumes$volume) + 1)
search_upper <- unname(colon_search_range["upper"])

p_risk <- ggplot(
  colon_curve_ci,
  aes(x = volume, y = 100 * risk)
) +
  geom_ribbon(
    aes(ymin = 100 * lower, ymax = 100 * upper),
    fill = "#2166AC", alpha = 0.18
  ) +
  geom_line(linewidth = 1, colour = "#2166AC") +
  geom_vline(
    xintercept = search_upper,
    linetype = "dashed", colour = "grey50"
  ) +
  coord_cartesian(xlim = x_limits) +
  labs(
    x = NULL,
    y = "Adjusted mortality (%)",
    subtitle = "Death in hospital or within 90 days after discharge"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

p_distribution <- ggplot(
  colon_hospital_volumes,
  aes(x = volume)
) +
  geom_histogram(
    binwidth = 5,
    boundary = 0.5,
    fill = "grey65",
    colour = "white"
  ) +
  geom_vline(
    xintercept = search_upper,
    linetype = "dashed", colour = "grey50"
  ) +
  coord_cartesian(xlim = x_limits) +
  labs(
    x = "Annual hospital volume",
    y = "Hospital-years"
  ) +
  theme_classic(base_size = 12)

colon_plot_ci <- (p_risk / p_distribution) +
  plot_layout(heights = c(3, 1)) +
  plot_annotation(
    caption = paste(
      "Intermediate validation only: fixed-effect-only pointwise 95% CI.",
      "Dashed line: upper threshold-search limit (67 procedures/year).",
      "Histogram: hospital-years based on elective admissions, before index selection.",
      sep = "\n"
    )
  )

colon_plot_ci

ggsave(
  file.path(output_dir, "Colon_mortality_curve_CI.png"),
  plot = colon_plot_ci,
  width = 8, height = 7, units = "in",
  dpi = 300, bg = "white"
)

ggsave(
  file.path(output_dir, "Colon_mortality_curve_CI.pdf"),
  plot = colon_plot_ci,
  width = 8, height = 7, units = "in"
)

save(
  colon_model, colon_curve_ci, colon_plot_ci, colon_search_range,
  file = file.path(output_dir, "colon_curve_with_approximate_CI.RData")
)

risk_and_gradient <- function(v) {

  newdata <- colon_data
  newdata$volume <- v
  newdata$log_volume <- log(v)

  X <- model.matrix(
    fixed_terms,
    data = newdata,
    contrasts.arg = model_contrasts
  )
  X <- X[, names(beta), drop = FALSE]

  eta <- as.vector(X %*% beta)

  p_marginal <- numeric(length(eta))
  dp_marginal <- numeric(length(eta))

  for (k in seq_along(quad_nodes)) {
    p <- plogis(eta + hospital_sd * quad_nodes[k])

    p_marginal <- p_marginal + quad_weights[k] * p
    dp_marginal <- dp_marginal +
      quad_weights[k] * p * (1 - p)
  }

  list(
    risk = mean(p_marginal),
    gradient = as.vector(
      crossprod(X, dp_marginal) / nrow(X)
    )
  )
}

colon_risk_components <- lapply(volume_grid, risk_and_gradient)
names(colon_risk_components) <- as.character(volume_grid)

# Intermediate contrasts: risk(v) minus risk(v + 10), SD held fixed.

volume_increment <- 10L

contrast_grid <- volume_grid[
  (volume_grid + volume_increment) %in% volume_grid
]

colon_contrasts <- bind_rows(
  lapply(contrast_grid, function(v) {

    current <- colon_risk_components[[as.character(v)]]
    higher <- colon_risk_components[[
      as.character(v + volume_increment)
    ]]

    difference <- current$risk - higher$risk
    gradient_difference <- current$gradient - higher$gradient

    variance_difference <- as.numeric(
      crossprod(
        gradient_difference,
        V_beta %*% gradient_difference
      )
    )

    se_difference <- sqrt(max(variance_difference, 0))

    tibble(
      volume = v,
      volume_plus_10 = v + volume_increment,
      reduction_pp = 100 * difference,
      lower_pp = 100 * (
        difference - qnorm(0.975) * se_difference
      ),
      upper_pp = 100 * (
        difference + qnorm(0.975) * se_difference
      )
    )
  })
) %>%
  mutate(
    ci_includes_zero = lower_pp <= 0 & upper_pp >= 0,
    detectable_reduction = lower_pp > 0
  )

colon_contrasts %>%
  filter(volume %in% c(1, 5, 10, 20, 30, 40, 50, 57)) %>%
  mutate(
    across(c(reduction_pp, lower_pp, upper_pp), ~ round(.x, 3))
  ) %>%
  print(n = Inf, width = Inf)

colon_contrast_plot <- ggplot(
  colon_contrasts,
  aes(x = volume, y = reduction_pp)
) +
  geom_ribbon(
    aes(ymin = lower_pp, ymax = upper_pp),
    fill = "#2166AC",
    alpha = 0.18
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_line(linewidth = 1, colour = "#2166AC") +
  labs(
    x = "Annual hospital volume before the increase",
    y = "Absolute mortality reduction (percentage points)",
    subtitle = "Contrast: risk at volume v minus risk at volume v + 10",
    caption = paste(
      "Intermediate validation only: fixed-effect-only pointwise 95% CI;",
      "random-intercept variance held fixed."
    )
  ) +
  theme_classic(base_size = 12)

colon_contrast_plot

ggsave(
  file.path(output_dir, "Colon_10_case_contrasts.png"),
  plot = colon_contrast_plot,
  width = 8, height = 5, units = "in",
  dpi = 300, bg = "white"
)

save(
  colon_contrasts,
  colon_contrast_plot,
  colon_risk_components,
  volume_increment,
  file = file.path(output_dir, "colon_10_case_contrasts.RData")
)

# Patient-weighted reference risk

observed_volume_weights <- colon_data %>%
  count(volume, name = "n_patients") %>%
  arrange(volume)

observed_volume_weights$risk <- vapply(
  observed_volume_weights$volume,
  function(v) {
    cached <- colon_risk_components[[as.character(v)]]

    if (!is.null(cached)) {
      cached$risk
    } else {
      risk_and_gradient(v)$risk
    }
  },
  numeric(1)
)

colon_reference_risk <- with(
  observed_volume_weights,
  weighted.mean(risk, w = n_patients)
)

# Only risk point estimates enter the reference-threshold calculation.
colon_reference_curve <- colon_curve_ci %>%
  arrange(volume) %>%
  mutate(
    below_reference = risk < colon_reference_risk
  )

colon_reference_curve$sustained_below <- vapply(
  seq_len(nrow(colon_reference_curve)),
  function(i) {
    all(
      colon_reference_curve$below_reference[
        i:nrow(colon_reference_curve)
      ]
    )
  },
  logical(1)
)

reference_candidates <- colon_reference_curve %>%
  filter(sustained_below)

colon_reference_threshold <- if (nrow(reference_candidates) > 0L) {
  min(reference_candidates$volume)
} else {
  NA_integer_
}

colon_reference_result <- tibble(
  reference_risk_pct = 100 * colon_reference_risk,
  reference_threshold = colon_reference_threshold,
  identifiable = !is.na(colon_reference_threshold)
)

print(colon_reference_result)

if (!is.na(colon_reference_threshold)) {
  colon_reference_curve %>%
    filter(abs(volume - colon_reference_threshold) <= 2) %>%
    transmute(
      volume,
      risk_pct = 100 * risk,
      reference_risk_pct = 100 * colon_reference_risk,
      below_reference,
      sustained_below
    ) %>%
    print(n = Inf, width = Inf)
}

save(
  colon_reference_risk,
  colon_reference_threshold,
  colon_reference_result,
  colon_reference_curve,
  observed_volume_weights,
  file = file.path(output_dir, "colon_reference_threshold.RData")
)

# Joint parameter uncertainty (final manuscript intervals and plateau)
# Current model: binomial logit, one hospital random intercept, nAGQ > 0.
# Parameter order in the stored Hessian: theta, followed by beta.
# Here theta equals the hospital random-intercept standard deviation.

beta_joint <- lme4::fixef(colon_model)
theta_joint <- lme4::getME(colon_model, "theta")

if (length(theta_joint) != 1L ||
    lme4::isSingular(colon_model, tol = 1e-4)) {
  stop("This calculation requires a non-boundary random-intercept fit.")
}

H <- colon_model@optinfo$derivs$Hessian

if (is.null(H)) {
  stop("No Hessian available.")
}

stopifnot(
  all(dim(H) == length(beta_joint) + 1L),
  all(is.finite(H)),
  isTRUE(all.equal(
    unname(beta),
    unname(beta_joint),
    tolerance = 1e-10
  )),
  isTRUE(all.equal(
    unname(hospital_sd),
    unname(theta_joint),
    tolerance = 1e-10
  ))
)

H <- (H + t(H)) / 2

H_chol <- chol(H)

# Hessian is on the -2 log-likelihood scale
V_joint <- 2 * chol2inv(H_chol)

parameter_names <- c("hospital_sd", names(beta_joint))
dimnames(V_joint) <- list(parameter_names, parameter_names)

V_beta_check <- as.matrix(
  vcov(colon_model, use.hessian = TRUE)
)

stopifnot(
  isTRUE(all.equal(
    unname(V_joint[-1, -1, drop = FALSE]),
    unname(V_beta_check),
    tolerance = 1e-5
  ))
)

colon_joint_components <- lapply(volume_grid, function(v) {

  cached <- colon_risk_components[[as.character(v)]]

  newdata <- colon_data
  newdata$volume <- v
  newdata$log_volume <- log(v)

  eta <- as.vector(predict(
    colon_model,
    newdata = newdata,
    type = "link",
    re.form = NA
  ))

  # Derivative of integrated risk with respect to hospital SD:
  # E_z[mean{p * (1 - p) * z}]
  gradient_sd <- sum(vapply(
    seq_along(quad_nodes),
    function(k) {
      p <- plogis(eta + as.numeric(theta_joint) * quad_nodes[k])

      quad_weights[k] *
        mean(p * (1 - p)) *
        quad_nodes[k]
    },
    numeric(1)
  ))

  list(
    risk = cached$risk,
    gradient = c(gradient_sd, cached$gradient)
  )
})

names(colon_joint_components) <- as.character(volume_grid)

contrast_grid <- volume_grid[
  (volume_grid + volume_increment) %in% volume_grid
]

colon_contrasts_joint <- bind_rows(
  lapply(contrast_grid, function(v) {

    current <- colon_joint_components[[as.character(v)]]
    higher <- colon_joint_components[[
      as.character(v + volume_increment)
    ]]

    difference <- current$risk - higher$risk
    gradient_difference <- current$gradient - higher$gradient

    variance_difference <- as.numeric(
      crossprod(
        gradient_difference,
        V_joint %*% gradient_difference
      )
    )

    stopifnot(
      is.finite(variance_difference),
      variance_difference >= -1e-12
    )

    se_difference <- sqrt(max(variance_difference, 0))

    tibble(
      volume = v,
      volume_plus_10 = v + volume_increment,
      reduction_pp = 100 * difference,
      lower_pp = 100 * (
        difference - qnorm(0.975) * se_difference
      ),
      upper_pp = 100 * (
        difference + qnorm(0.975) * se_difference
      )
    )
  })
) %>%
  arrange(volume) %>%
  mutate(
    ci_includes_zero = lower_pp <= 0 & upper_pp >= 0,
    detectable_reduction = lower_pp > 0
  )

# Candidate must have:
# 1. A detectable reduction at a LOWER starting volume.
# 2. All contrasts at and above the candidate including zero.
# Only starting volumes with an evaluable contrast are candidates.

colon_contrasts_joint$plateau_candidate <- vapply(
  seq_len(nrow(colon_contrasts_joint)),
  function(i) {

    earlier_reduction <- any(
      colon_contrasts_joint$detectable_reduction[seq_len(i - 1L)]
    )

    all_remaining_include_zero <- all(
      colon_contrasts_joint$ci_includes_zero[
        i:nrow(colon_contrasts_joint)
      ]
    )

    earlier_reduction && all_remaining_include_zero
  },
  logical(1)
)

plateau_candidates <- colon_contrasts_joint %>%
  filter(plateau_candidate)

colon_plateau_threshold_joint <- if (nrow(plateau_candidates)) {
  min(plateau_candidates$volume)
} else {
  NA_integer_
}

colon_contrasts_joint %>%
  filter(volume %in% c(1, 5, 10, 20, 30, 40, 50, 57)) %>%
  mutate(
    across(c(reduction_pp, lower_pp, upper_pp), ~ round(.x, 3))
  ) %>%
  print(n = Inf, width = Inf)

colon_threshold_summary <- tibble(
  method = c("Statistical plateau", "Reference risk"),
  threshold = c(
    colon_plateau_threshold_joint,
    colon_reference_threshold
  ),
  identifiable = !is.na(threshold)
)

print(colon_threshold_summary)

save(
  V_joint,
  colon_joint_components,
  colon_contrasts_joint,
  colon_plateau_threshold_joint,
  colon_threshold_summary,
  file = file.path(output_dir, "colon_joint_uncertainty.RData")
)

# Hospital-cluster bootstrap

B_target <- 1000L
bootstrap_seed <- 20260920L
final_file <- file.path(output_dir, "colon_bootstrap_1000.rds")

search_grid <- seq.int(
  colon_search_range[["lower"]],
  colon_search_range[["upper"]]
)

increment <- 10L
contrast_grid <- search_grid[
  (search_grid + increment) %in% search_grid
]

stopifnot(length(contrast_grid) > 0L)

# Preserve the original design matrix, including all spline knots.
X_original <- as.matrix(getME(colon_model, "X"))
beta_names <- names(fixef(colon_model))

stopifnot(
  nrow(X_original) == nrow(colon_data),
  identical(colnames(X_original), beta_names),
  beta_names[1L] == "(Intercept)"
)

fixed_terms <- delete.response(
  terms(colon_model, fixed.only = TRUE)
)

original_contrasts <- attr(
  getME(colon_model, "X"), "contrasts"
)

volume_columns <- grep("log_volume", beta_names, fixed = TRUE)
stopifnot(length(volume_columns) == 3L)

# Include observed volumes above the threshold-search limit:
# they still contribute to the reference benchmark.
evaluation_grid <- sort(unique(c(
  search_grid,
  colon_data$volume
)))

prediction_rows <- colon_data[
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

predictor_names <- sprintf("x%02d", seq_len(ncol(X_original) - 1L))

bootstrap_formula <- reformulate(
  c(predictor_names, "(1 | bootstrap_hospital)"),
  response = "death_90"
)

hospital_rows <- split(
  seq_len(nrow(colon_data)),
  as.character(colon_data$hospital_id)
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

  stopifnot(all(is.finite(risks)), all(observed_volume %in% evaluation_grid))

  reference_risk <- mean(
    risks[match(observed_volume, evaluation_grid)]
  )

  search_risks <- risks[match(search_grid, evaluation_grid)]
  below_reference <- search_risks < reference_risk

  sustained_below <- rev(
    cumprod(as.integer(rev(below_reference)))
  ) == 1L

  reference_threshold <- if (any(sustained_below)) {
    min(search_grid[sustained_below])
  } else {
    NA_integer_
  }

  result <- list(
    reference_risk_pct = 100 * reference_risk,
    reference_threshold = reference_threshold,
    plateau_threshold = NA_integer_,
    plateau_status = NA_character_,
    diagnostic = ""
  )

  # At a variance boundary the interior-parameter Wald calculation
  # is not used. This is distinct from "no plateau identified".
  if (isSingular(fit, tol = 1e-4)) {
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

original_check <- evaluate_thresholds(
  colon_model,
  X_original,
  colon_data$volume
)

print(as_tibble(original_check))

stopifnot(
  isTRUE(colon_reference_threshold == 43L),
  is.na(colon_plateau_threshold_joint),
  isTRUE(original_check$reference_threshold == colon_reference_threshold),
  isTRUE(all.equal(
    original_check$reference_risk_pct,
    100 * colon_reference_risk,
    tolerance = 1e-8
  )),
  original_check$plateau_status == "not_identified"
)

run_bootstrap <- function(b) {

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
        n_hospitals,
        size = n_hospitals,
        replace = TRUE
      )

      sampled_rows <- hospital_rows[sampled_hospitals]
      row_index <- unlist(sampled_rows, use.names = FALSE)

      X_boot <- X_original[row_index, , drop = FALSE]

      boot_data <- as.data.frame(
        X_boot[, -1L, drop = FALSE]
      )
      names(boot_data) <- predictor_names

      boot_data$death_90 <- colon_data$death_90[row_index]

      # Each draw receives its own cluster ID, including duplicate draws.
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
        !grepl("boundary.*singular", convergence_messages,
               ignore.case = TRUE)
      ]

      if (any(fit@optinfo$conv$opt != 0) ||
          length(other_messages) > 0L) {
        stop(paste(
          c("Convergence problem.", other_messages),
          collapse = " "
        ))
      }

      estimates <- evaluate_thresholds(
        fit,
        X_boot,
        colon_data$volume[row_index]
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

# Resume only checkpoints matching the data, model and bootstrap specification.

specification <- list(
  version = "colon_bootstrap_v1",
  seed = bootstrap_seed,
  target_replicates = B_target,
  search_grid = search_grid,
  increment = increment,
  evaluation_grid = evaluation_grid,
  X = X_original,
  observed_volume = colon_data$volume,
  death_90 = colon_data$death_90,
  hospital_id = as.character(colon_data$hospital_id),
  volume_basis = volume_basis,
  volume_columns = volume_columns,
  quad_nodes = quad_nodes,
  quad_weights = quad_weights,
  formula = paste(deparse(bootstrap_formula), collapse = "\\n"),
  evaluation_code = paste(deparse(body(evaluate_thresholds)), collapse = "\\n"),
  bootstrap_code = paste(deparse(body(run_bootstrap)), collapse = "\\n"),
  rng_kind = RNGkind(),
  r_version = R.version.string,
  package_versions = vapply(
    c("lme4", "Matrix", "minqa", "RcppEigen", "Rcpp", "dplyr"),
    function(pkg) as.character(utils::packageVersion(pkg)),
    character(1)
  )
)

if (file.exists(final_file)) {

  checkpoint <- readRDS(final_file)

  if (!identical(checkpoint$specification, specification)) {
    stop(
      "Colon bootstrap checkpoint does not match the current specification. ",
      "Archive the existing checkpoint and run again in a clean results directory."
    )
  }

  colon_bootstrap <- checkpoint$results %>% arrange(replicate)
  n_completed <- nrow(colon_bootstrap)

  stopifnot(
    n_completed > 0L,
    n_completed <= B_target,
    identical(as.integer(colon_bootstrap$replicate), seq_len(n_completed)),
    is.integer(checkpoint$rng_state),
    length(checkpoint$rng_state) > 1L
  )

  assign(".Random.seed", checkpoint$rng_state, envir = .GlobalEnv)

} else {

  set.seed(bootstrap_seed)
  colon_bootstrap <- tibble()
  n_completed <- 0L

  checkpoint <- list(
    specification = specification,
    original_check = original_check,
    search_grid = search_grid,
    increment = increment,
    seed = bootstrap_seed,
    target_replicates = B_target,
    session_info = sessionInfo()
  )
}

message(sprintf(
  "%d completed; %d remaining.",
  n_completed, B_target - n_completed
))

if (n_completed < B_target) {

  for (b in seq.int(n_completed + 1L, B_target)) {

    new_result <- run_bootstrap(b)
    colon_bootstrap <- bind_rows(colon_bootstrap, new_result)

    checkpoint$results <- colon_bootstrap
    checkpoint$rng_state <- .Random.seed

    temporary_file <- paste0(final_file, ".tmp")
    saveRDS(checkpoint, temporary_file)

    if (!file.rename(temporary_file, final_file)) {
      stop("Could not replace the bootstrap checkpoint.")
    }

    message(sprintf(
      "Bootstrap %d/%d: fit=%s; plateau=%s; %.1f seconds",
      b,
      B_target,
      new_result$fit_status,
      new_result$plateau_status,
      new_result$elapsed_seconds
    ))
  }
}

bootstrap_status <- colon_bootstrap %>%
  count(fit_status, plateau_status, name = "n_replicates")

bootstrap_summary <- colon_bootstrap %>%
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

bootstrap_issues <- colon_bootstrap %>%
  filter(
    fit_status != "ok" |
      plateau_status %in% c("variance_boundary", "covariance_failure") |
      nzchar(warnings)
  ) %>%
  select(
    replicate, fit_status, plateau_status,
    diagnostic, warnings
  )

print(bootstrap_status)
print(bootstrap_summary, width = Inf)
print(bootstrap_issues, n = 30, width = Inf)

# bootstrap threshold distributions

colon_bootstrap_file <- file.path(output_dir, "colon_bootstrap_1000.rds")

colon_bootstrap_results <- readRDS(colon_bootstrap_file)$results

stopifnot(
  nrow(colon_bootstrap_results) == B_target,
  !anyDuplicated(colon_bootstrap_results$replicate)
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

colon_threshold_uncertainty <- bind_rows(

  summarise_threshold(
    data = colon_bootstrap_results,
    method = "Reference risk",
    threshold_column = "reference_threshold",
    evaluable = colon_bootstrap_results$fit_status %in% "ok"
  ),

  summarise_threshold(
    data = colon_bootstrap_results,
    method = "Statistical plateau",
    threshold_column = "plateau_threshold",
    evaluable =
      colon_bootstrap_results$fit_status %in% "ok" &
      colon_bootstrap_results$plateau_status %in%
      c("identified", "not_identified")
  )

) %>%
  mutate(
    original_threshold = c(colon_reference_threshold, colon_plateau_threshold_joint),
    .after = method
  )

print(
  colon_threshold_uncertainty,
  width = 120
)

saveRDS(
  colon_threshold_uncertainty,
  file = file.path(
    dirname(colon_bootstrap_file),
    "colon_threshold_uncertainty_summary.rds"
  )
)

# Classification uncertainty

# Use all qualifying elective admissions before index selection.
colon_hospital_years <- hospital_volume %>%
  filter(cohort == "colon") %>%
  select(hospital_id, year, volume)

stopifnot(
  nrow(colon_hospital_years) == 924L,
  nrow(colon_data) == 16482L,
  !anyDuplicated(colon_hospital_years[c("hospital_id", "year")]),
  !anyNA(colon_hospital_years$volume),
  !anyNA(colon_data$volume)
)

# Retain successfully fitted replicates with an identified reference threshold.
colon_reference_draws <- colon_bootstrap_results %>%
  filter(
    fit_status == "ok",
    is.finite(reference_threshold)
  ) %>%
  select(replicate, reference_threshold)

stopifnot(nrow(colon_reference_draws) > 0L)
if (nrow(colon_reference_draws) != 997L) {
  warning("The number of identified reference thresholds differs from the published analysis.")
}

# Apply each threshold to the ORIGINAL hospital-years and index patients.
colon_classification_draws <- colon_reference_draws %>%
  mutate(
    n_hospital_years_below = vapply(
      reference_threshold,
      function(threshold) {
        sum(colon_hospital_years$volume < threshold)
      },
      integer(1)
    ),
    n_patients_below = vapply(
      reference_threshold,
      function(threshold) {
        sum(colon_data$volume < threshold)
      },
      integer(1)
    ),
    pct_hospital_years_below =
      100 * n_hospital_years_below / nrow(colon_hospital_years),
    pct_patients_below =
      100 * n_patients_below / nrow(colon_data)
  )

summarise_classification <- function(label, volumes, bootstrap_counts) {

  q <- unname(quantile(
    bootstrap_counts,
    probs = c(0.025, 0.50, 0.975),
    type = 7
  ))

  tibble(
    population = label,
    n_total = length(volumes),
    original_n_below = sum(volumes < colon_reference_threshold),
    original_pct_below = 100 * mean(volumes < colon_reference_threshold),
    bootstrap_median_n = q[2],
    lower_95_n = q[1],
    upper_95_n = q[3],
    bootstrap_median_pct = 100 * q[2] / length(volumes),
    lower_95_pct = 100 * q[1] / length(volumes),
    upper_95_pct = 100 * q[3] / length(volumes)
  )
}

colon_classification_summary <- bind_rows(
  summarise_classification(
    "Hospital-years",
    colon_hospital_years$volume,
    colon_classification_draws$n_hospital_years_below
  ),
  summarise_classification(
    "Index patients",
    colon_data$volume,
    colon_classification_draws$n_patients_below
  )
)

colon_hospital_year_classification <- colon_hospital_years %>%
  mutate(
    below_original_threshold = volume < colon_reference_threshold,
    n_reference_identified = nrow(colon_reference_draws),
    pct_bootstrap_below = vapply(
      volume,
      function(v) {
        100 * mean(colon_reference_draws$reference_threshold > v)
      },
      numeric(1)
    )
  )

print(
  colon_classification_summary %>%
    mutate(across(where(is.double), ~ round(.x, 2))),
  width = 160
)

saveRDS(
  list(
    original_threshold = colon_reference_threshold,
    n_attempted = nrow(colon_bootstrap_results),
    n_reference_identified = nrow(colon_reference_draws),
    summary = colon_classification_summary,
    bootstrap_classifications = colon_classification_draws,
    hospital_year_classification = colon_hospital_year_classification
  ),
  file = file.path(output_dir, "colon_classification_uncertainty.rds")
)

# Sensitivity analysis: in-hospital or 30-day post-discharge mortality

stopifnot(
  !anyNA(colon_data$death_30),
  !anyNA(colon_data$death_90),
  all(colon_data$death_30 %in% c(0, 1)),
  all(colon_data$death_30 <= colon_data$death_90)
)

colon_30_outcome_summary <- colon_data %>%
  summarise(
    n_patients = n(),
    deaths_30 = sum(death_30),
    mortality_30_pct = 100 * mean(death_30),
    deaths_90 = sum(death_90),
    mortality_90_pct = 100 * mean(death_90)
  )

print(colon_30_outcome_summary)

colon_30_model <- update(
  colon_model,
  formula. = death_30 ~ .,
  data = colon_data,
  na.action = na.fail
)

stopifnot(
  nobs(colon_30_model) == nobs(colon_model),
  nobs(colon_30_model) == nrow(colon_data)
)

summary(colon_30_model)

colon_30_model@optinfo$conv$lme4$messages
isSingular(colon_30_model, tol = 1e-4)

convergence_messages_30 <- unlist(
  colon_30_model@optinfo$conv$lme4$messages,
  use.names = FALSE
)
stopifnot(
  all(colon_30_model@optinfo$conv$opt == 0),
  !any(!grepl("boundary.*singular", convergence_messages_30,
              ignore.case = TRUE))
)

save(
  colon_30_model,
  colon_30_outcome_summary,
  file = file.path(output_dir, "colon_30_model.RData")
)

stopifnot(
  exists("evaluate_thresholds", mode = "function")
)

colon_30_results <- local({

  X <- as.matrix(getME(colon_30_model, "X"))
  beta_names <- names(fixef(colon_30_model))

  stopifnot(
    identical(colnames(X), beta_names),
    isTRUE(all.equal(
      unname(X),
      unname(as.matrix(getME(colon_model, "X"))),
      check.attributes = FALSE
    ))
  )

  search_grid <- seq.int(
    colon_search_range[["lower"]],
    colon_search_range[["upper"]]
  )
  increment <- 10L
  contrast_grid <- search_grid[
    search_grid + increment <= max(search_grid)
  ]

  # All observed volumes contribute to the reference risk.
  evaluation_grid <- sort(unique(c(
    search_grid,
    colon_data$volume
  )))

  volume_columns <- grep(
    "log_volume", beta_names, fixed = TRUE
  )

  fixed_terms <- delete.response(
    terms(colon_30_model, fixed.only = TRUE)
  )

  prediction_rows <- colon_data[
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
    colon_model, X, colon_data$volume
  )

  stopifnot(
    isTRUE(check_90$reference_threshold == colon_reference_threshold),
    identical(check_90$plateau_status, "not_identified")
  )

  evaluate_30(
    colon_30_model, X, colon_data$volume
  )
})

print(tibble::as_tibble(colon_30_results), width = Inf)

saveRDS(
  colon_30_results,
  file.path(output_dir, "colon_30_threshold_results.rds")
)

# Sensitivity analysis: plateau increments of 5, 10 and 20 cases

source(helpers_file, local = TRUE)

colon_increment_sensitivity <- evaluate_increment_sensitivity(
  fit = colon_model,
  data = colon_data,
  search_upper = colon_search_range[["upper"]],
  expected_reference = colon_reference_threshold
) %>%
  mutate(cohort = "colon", .before = 1)

print(colon_increment_sensitivity, width = Inf)

saveRDS(
  colon_increment_sensitivity,
  file.path(output_dir, "colon_increment_sensitivity.rds")
)

# Sensitivity analysis: flexibility of the volume spline

colon_spline_sensitivity <- run_spline_sensitivity(
  main_model = colon_model,
  data = colon_data,
  cohort_name = "colon",
  search_upper = colon_search_range[["upper"]]
)

print(colon_spline_sensitivity, width = Inf)
