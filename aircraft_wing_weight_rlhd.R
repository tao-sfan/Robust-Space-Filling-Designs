# Aircraft wing weight RLHD simulation.
# This script reproduces the empirical RMSE plot for the aircraft wing weight
# example in the RLHD manuscript.

suppressPackageStartupMessages({
  library(lhs)
  library(tidyverse)
})

set.seed(2035)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) > 0L) {
  setwd(dirname(normalizePath(sub("^--file=", "", file_arg[1L]))))
}

# -----------------------------------------------------------------------------
# 1. Wing example settings
# -----------------------------------------------------------------------------
d <- 10L
sample_sizes <- c(100L, 200L, 500L, 1000L)
B_sim <- 10000L
N_true <- 200000L
ACTIVE_AXES <- 8L

FAIL_LO_VEC <- 0.35
FAIL_HI_VEC <- 0.75
FAIL_WIDTHS <- FAIL_HI_VEC - FAIL_LO_VEC

pi_interval <- c(0.20, 0.80)
actual_fail_prob_seq <- seq(0.20, 0.80, by = 0.10)
LOCAL_FAIL_HALF_WIDTH <- 0.10

local_success_interval <- function(fail_prob) {
  bounds <- fail_prob + c(-LOCAL_FAIL_HALF_WIDTH, LOCAL_FAIL_HALF_WIDTH)
  stopifnot(bounds[1L] >= 0, bounds[2L] < 1)
  1 - rev(bounds)
}

# -----------------------------------------------------------------------------
# 2. Wing weight response
# -----------------------------------------------------------------------------
wing_weight <- function(X) {
  if (!is.matrix(X)) X <- matrix(X, nrow = 1L)

  S_w <- 150 + (200 - 150) * X[, 1]
  W_fw <- 220 + (300 - 220) * X[, 2]
  A <- 6.0 + (10.0 - 6.0) * X[, 3]
  Lambda_deg <- -10 + (10 - -10) * X[, 4]
  q <- 16 + (45 - 16) * X[, 5]
  taper <- 0.50 + (1.00 - 0.50) * X[, 6]
  t_c <- 0.08 + (0.18 - 0.08) * X[, 7]
  N_z <- 2.5 + (6.0 - 2.5) * X[, 8]
  W_dg <- 1700 + (2500 - 1700) * X[, 9]
  W_p <- 0.025 + (0.080 - 0.025) * X[, 10]

  Lambda <- Lambda_deg * pi / 180

  0.036 *
    S_w^0.758 *
    W_fw^0.0035 *
    (A / cos(Lambda)^2)^0.6 *
    q^0.006 *
    taper^0.04 *
    ((100 * t_c) / cos(Lambda))^(-0.3) *
    (N_z * W_dg)^0.49 +
    S_w * W_p
}

# -----------------------------------------------------------------------------
# 3. Calibrated pilot-free allocation
# -----------------------------------------------------------------------------
calibration_c_success <- function(pi_R, w_vec = FAIL_WIDTHS) {
  if (pi_R >= 1 - 1e-12) return(1)

  upper <- 1 / max(w_vec) - 1e-10
  phi <- function(c_val) {
    c_val - 1 - (1 - pi_R) / pi_R * prod(1 - c_val * w_vec)
  }

  uniroot(phi, lower = 1, upper = upper, tol = 1e-12)$root
}

calibrated_rho_success <- function(pi_R, w_vec = FAIL_WIDTHS) {
  calibration_c_success(pi_R, w_vec) * w_vec
}

calibration_factor <- function(c_val, pi_R, w_vec = FAIL_WIDTHS) {
  P_c <- prod(1 - c_val * w_vec)
  pi_R * c_val / (pi_R + (1 - pi_R) * P_c)
}

robust_c_success <- function(pi_interval, w_vec = FAIL_WIDTHS) {
  pi_lower <- pi_interval[1]
  pi_upper <- pi_interval[2]

  if (abs(pi_upper - pi_lower) < 1e-12) {
    return(calibration_c_success(pi_lower, w_vec))
  }

  c_lower_endpoint <- calibration_c_success(pi_upper, w_vec)
  c_upper_endpoint <- calibration_c_success(pi_lower, w_vec)

  balance <- function(c_val) {
    calibration_factor(c_val, pi_lower, w_vec) +
      calibration_factor(c_val, pi_upper, w_vec) - 2
  }

  uniroot(
    balance,
    lower = c_lower_endpoint,
    upper = c_upper_endpoint,
    tol = 1e-12
  )$root
}

robust_rho_success <- function(pi_interval, w_vec = FAIL_WIDTHS) {
  robust_c_success(pi_interval, w_vec) * w_vec
}

# -----------------------------------------------------------------------------
# 4. Sampling and naive estimators
# -----------------------------------------------------------------------------
in_failure_region <- function(X, lo_vec = FAIL_LO_VEC, hi_vec = FAIL_HI_VEC,
                              axes = ACTIVE_AXES) {
  if (!is.matrix(X)) X <- matrix(X, nrow = 1L)
  inside <- rep(FALSE, nrow(X))
  for (jj in seq_along(axes)) {
    j <- axes[jj]
    inside <- inside | ((X[, j] >= lo_vec[jj]) & (X[, j] <= hi_vec[jj]))
  }
  inside
}

pi_success <- function(X, fail_prob) {
  out <- rep(1.0, nrow(X))
  out[in_failure_region(X)] <- 1 - fail_prob
  out
}

rlhd_axis <- function(N, rho, lo, hi) {
  ell <- c(lo, hi - lo, 1 - hi)
  t_breaks <- c(0, lo, hi, 1)
  safe_len <- lo + (1 - hi)

  p <- c(
    (1 - rho) * lo / safe_len,
    rho,
    (1 - rho) * (1 - hi) / safe_len
  )

  K <- length(p)
  M <- N - K
  n_real <- M * p
  n_floor <- floor(n_real)
  rem <- n_real - n_floor
  leftover <- M - sum(n_floor)

  n_counts <- 1L + n_floor
  if (leftover > 0L) {
    ord <- order(-rem, seq_along(rem))
    n_counts[ord[seq_len(leftover)]] <-
      n_counts[ord[seq_len(leftover)]] + 1L
  }

  a <- numeric(N + 1L)
  idx <- 1L
  for (h in seq_along(n_counts)) {
    nh <- n_counts[h]
    if (nh > 0L) {
      a[idx + seq_len(nh)] <- t_breaks[h] + seq_len(nh) / nh * ell[h]
      idx <- idx + nh
    }
  }
  delta <- diff(a)

  pi_perm <- sample.int(N)
  eta <- runif(N)
  a[pi_perm + 1L] - eta * delta[pi_perm]
}

generate_rlhd <- function(N, d, rho_vec, axes = ACTIVE_AXES,
                          lo_vec = FAIL_LO_VEC, hi_vec = FAIL_HI_VEC) {
  X <- randomLHS(N, d)
  for (jj in seq_along(axes)) {
    j <- axes[jj]
    X[, j] <- rlhd_axis(N, rho_vec[jj], lo_vec[jj], hi_vec[jj])
  }
  X
}

naive_success_mean <- function(X, fail_prob, f_fn) {
  Y <- f_fn(X)
  pi_x <- pi_success(X, fail_prob)
  Delta <- rbinom(nrow(X), 1L, pi_x)

  completed <- sum(Delta)
  estimate <- if (completed == 0L) NA_real_ else mean(Y[Delta == 1L])
  structure(estimate, successes = completed, total_trials = nrow(X))
}

one_rlhd_naive <- function(N, fail_prob, rho_vec, f_fn) {
  X <- generate_rlhd(N, d, rho_vec)
  naive_success_mean(X, fail_prob, f_fn)
}

one_stdlhd_naive <- function(N, fail_prob, f_fn) {
  X <- randomLHS(N, d)
  naive_success_mean(X, fail_prob, f_fn)
}

retry_attempts <- function(success_prob, budget = length(success_prob)) {
  total_trials <- 0L
  i <- 1L

  while (total_trials < budget && i <= length(success_prob)) {
    total_trials <- total_trials + 1L
    success <- rbinom(1L, size = 1L, prob = success_prob[i])
    if (success == 1L) {
      i <- i + 1L
    }
    # A failure leaves i unchanged, so the next attempt retries the same input.
  }

  list(completed = i - 1L, total_trials = total_trials)
}

one_stdlhd_retry <- function(N, fail_prob, f_fn) {
  X <- randomLHS(N, d)
  run <- retry_attempts(pi_success(X, fail_prob), budget = N)
  stopifnot(run$total_trials == N)

  # Evaluate the deterministic responses only for the completed rows.
  estimate <- if (run$completed == 0L) 0 else
    mean(f_fn(X[seq_len(run$completed), , drop = FALSE]))
  structure(estimate, successes = run$completed, total_trials = run$total_trials)
}

# -----------------------------------------------------------------------------
# 5. Empirical simulation over sample sizes
# -----------------------------------------------------------------------------
X_true <- randomLHS(N_true, d)
true_mu <- mean(wing_weight(X_true))

rho_robust <- robust_rho_success(pi_interval)
rho_worst_case <- calibrated_rho_success(pi_interval[1])
rho_best_case <- calibrated_rho_success(pi_interval[2])
replicate_results <- list()

run_method <- function(N, fail_prob, spec) {
  if (!is.null(spec$seed)) {
    # Isolate retries and the local interval so the existing streams are unchanged.
    rng_state <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", rng_state, envir = .GlobalEnv), add = TRUE)
    set.seed(spec$seed)
  }
  runs <- if (identical(spec$kind, "rlhd")) {
    replicate(
      B_sim,
      one_rlhd_naive(N, fail_prob, spec$rho, wing_weight),
      simplify = FALSE
    )
  } else if (identical(spec$kind, "retry")) {
    replicate(
      B_sim,
      one_stdlhd_retry(N, fail_prob, wing_weight),
      simplify = FALSE
    )
  } else {
    replicate(
      B_sim,
      one_stdlhd_naive(N, fail_prob, wing_weight),
      simplify = FALSE
    )
  }

  est <- vapply(runs, as.numeric, numeric(1))
  successes <- vapply(runs, function(x) as.numeric(attr(x, "successes")), numeric(1))
  trials <- vapply(runs, function(x) as.numeric(attr(x, "total_trials")), numeric(1))
  stopifnot(all(is.finite(est)), all(trials == N), all(successes >= 0), all(successes <= N))
  key <- paste(N, fail_prob, spec$name, sep = "_")
  replicate_results[[key]] <<- data.frame(
    method = spec$name, N = N, fail_prob = fail_prob,
    replication = seq_len(B_sim), estimate = est,
    successes = successes, total_trials = trials
  )
  cat(sprintf("Wing: N=%d, p_F=%.2f, %s complete.\n", N, fail_prob, spec$name))

  tibble(
    method = spec$name,
    N = N,
    fail_prob = fail_prob,
    pi_actual = 1 - fail_prob,
    rmse = sqrt(mean((est - true_mu)^2, na.rm = TRUE)),
    bias = mean(est, na.rm = TRUE) - true_mu,
    variance = var(est, na.rm = TRUE),
    variance_component = mean((est - mean(est))^2),
    missing_estimates = sum(is.na(est)),
    replications = B_sim,
    mean_successes = mean(successes),
    min_successes = min(successes),
    max_successes = max(successes),
    total_attempts_per_replication = N,
    mse_mcse = sd((est - true_mu)^2) / sqrt(B_sim),
    bias_mcse = sd(est) / sqrt(B_sim),
    rho_1 = if (identical(spec$kind, "rlhd")) spec$rho[1] else NA_real_,
    rho_2 = if (identical(spec$kind, "rlhd")) spec$rho[2] else NA_real_,
    rho_3 = if (identical(spec$kind, "rlhd")) spec$rho[3] else NA_real_,
    planning_fail_lower = if (identical(spec$kind, "rlhd")) spec$planning_failure[1L] else NA_real_,
    planning_fail_upper = if (identical(spec$kind, "rlhd")) spec$planning_failure[2L] else NA_real_
  )
}

empirical_results <- map_dfr(sample_sizes, function(N) {
  map_dfr(actual_fail_prob_seq, function(fail_prob) {
    pi_actual <- 1 - fail_prob
    rho_oracle <- calibrated_rho_success(pi_actual)
    scenario <- (match(N, sample_sizes) - 1L) * length(actual_fail_prob_seq) +
      match(fail_prob, actual_fail_prob_seq)

    method_specs <- list(
      list(name = "RLHD with true failure probability",
           kind = "rlhd", rho = rho_oracle, planning_failure = rep(fail_prob, 2L)),
      list(name = "RLHD with interval [0.2, 0.8]",
           kind = "rlhd", rho = rho_robust, planning_failure = 1 - rev(pi_interval)),
      list(name = "RLHD with worst-case failure probability",
           kind = "rlhd", rho = rho_worst_case, planning_failure = rep(1 - pi_interval[1L], 2L)),
      list(name = "RLHD with best-case failure probability",
           kind = "rlhd", rho = rho_best_case, planning_failure = rep(1 - pi_interval[2L], 2L)),
      list(name = "Ordinary LHD", kind = "stdlhs", rho = NA_real_),
      list(name = "Ordinary LHD with sequential retries", kind = "retry",
           rho = NA_real_, seed = 1903500L + scenario * 1000L),
      list(name = "RLHD with interval [pF - 0.1, pF + 0.1]", kind = "rlhd",
           rho = robust_rho_success(local_success_interval(fail_prob)),
           planning_failure = fail_prob + c(-LOCAL_FAIL_HALF_WIDTH, LOCAL_FAIL_HALF_WIDTH),
           seed = 21035000L + (match(N, sample_sizes) - 1L) * 100L +
             match(fail_prob, actual_fail_prob_seq))
    )

    map_dfr(method_specs, function(spec) run_method(N, fail_prob, spec))
  })
})

method_levels <- c(
  "Ordinary LHD",
  "RLHD with true failure probability",
  "RLHD with interval [0.2, 0.8]",
  "RLHD with interval [pF - 0.1, pF + 0.1]",
  "RLHD with worst-case failure probability",
  "RLHD with best-case failure probability",
  "Ordinary LHD with sequential retries"
)

empirical_results <- empirical_results %>%
  mutate(
    method = factor(method, levels = method_levels),
    N_panel = factor(paste0("N=", N), levels = paste0("N=", sample_sizes))
  )


method_colors <- c(
  "Ordinary LHD" = "#E64B35",
  "RLHD with true failure probability" = "#0072B2",
  "RLHD with interval [0.2, 0.8]" = "#009E73",
  "RLHD with interval [pF - 0.1, pF + 0.1]" = "#6A3D9A",
  "RLHD with worst-case failure probability" = "#000000",
  "RLHD with best-case failure probability" = "#CC79A7",
  "Ordinary LHD with sequential retries" = "#A6761D"
)

method_linetypes <- c(
  "Ordinary LHD" = "solid",
  "RLHD with true failure probability" = "dashed",
  "RLHD with interval [0.2, 0.8]" = "dotdash",
  "RLHD with interval [pF - 0.1, pF + 0.1]" = "22",
  "RLHD with worst-case failure probability" = "longdash",
  "RLHD with best-case failure probability" = "dotted",
  "Ordinary LHD with sequential retries" = "twodash"
)

empirical_plot <- ggplot(
  empirical_results,
  aes(x = fail_prob, y = rmse, color = method, linetype = method)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  facet_wrap(~ N_panel, nrow = 2, ncol = 2) +
  labs(
    x = "Failure probability in the potential failure region",
    y = "Empirical RMSE",
    color = "Method",
    linetype = "Method"
  ) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
  scale_color_manual(values = method_colors) +
  scale_linetype_manual(values = method_linetypes) +
  guides(
    color = guide_legend(nrow = 3, byrow = TRUE),
    linetype = guide_legend(nrow = 3, byrow = TRUE)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 8),
    strip.text = element_text(size = 12)
  )

empirical_plot

ggsave(
  filename = "wing_naive_interval_sample_size_rmse.png",
  plot = empirical_plot,
  width = 9.5,
  height = 6,
  dpi = 300
)

cat("Wing RLHD-naive interval sample-size RMSE:\n")
print(empirical_results)

write.csv(
  empirical_results,
  file = "wing_naive_interval_sample_size_rmse.csv",
  row.names = FALSE
)

# Bias is signed, and variance uses divisor B_sim - 1.
for (metric in c("rmse", "bias", "variance")) {
  metric_table <- empirical_results %>%
    select(N, fail_prob, method, all_of(metric)) %>%
    pivot_wider(names_from = method, values_from = all_of(metric)) %>%
    arrange(N, fail_prob) %>%
    select(N, fail_prob, all_of(levels(empirical_results$method)))
  write.csv(
    metric_table,
    file = paste0("wing_", metric, "_B", B_sim, ".csv"),
    row.names = FALSE
  )
}

saveRDS(
  list(reference_mean = true_mu, replicates = bind_rows(replicate_results)),
  file = "wing_simulation_replicates.rds"
)

# These additional exports use the same estimates without new simulation draws.
allocation_parameters <- empirical_results %>%
  select(N, fail_prob, method, starts_with("rho_"), planning_fail_lower, planning_fail_upper)
write.csv(allocation_parameters, "wing_allocation_parameters.csv", row.names = FALSE)

comparison_summary <- empirical_results %>%
  mutate(method = as.character(method), fail_prob = round(fail_prob, 8L))
comparison_records <- bind_rows(replicate_results) %>%
  mutate(method = as.character(method), fail_prob = round(fail_prob, 8L))
retry_name <- "Ordinary LHD with sequential retries"
retry_records <- comparison_records %>% filter(method == retry_name) %>%
  select(N, fail_prob, replication, retry_estimate = estimate)
paired_errors <- comparison_records %>% filter(method != retry_name) %>%
  left_join(retry_records, by = c("N", "fail_prob", "replication")) %>%
  mutate(loss_difference = (estimate - true_mu)^2 - (retry_estimate - true_mu)^2) %>%
  group_by(N, fail_prob, method) %>% summarise(
    mse_difference = mean(loss_difference),
    mse_difference_mcse = sd(loss_difference) / sqrt(n()), .groups = "drop") %>%
  mutate(pointwise_mc_lower = mse_difference - qnorm(0.975) * mse_difference_mcse,
    pointwise_mc_upper = mse_difference + qnorm(0.975) * mse_difference_mcse)
retry_summary <- comparison_summary %>% filter(method == retry_name) %>%
  select(N, fail_prob, retry_rmse = rmse, retry_bias = bias, retry_variance = variance,
    retry_variance_component = variance_component, retry_mean_successes = mean_successes)
retry_comparisons <- comparison_summary %>% filter(method != retry_name) %>%
  left_join(retry_summary, by = c("N", "fail_prob")) %>%
  left_join(paired_errors, by = c("N", "fail_prob", "method")) %>%
  mutate(reduction_pct = 100 * (1 - rmse / retry_rmse), lower_rmse = rmse < retry_rmse,
    pointwise_mc_lower_rmse = pointwise_mc_upper < 0,
    pointwise_mc_higher_rmse = pointwise_mc_lower > 0,
    bias_squared_difference = bias^2 - retry_bias^2,
    variance_component_difference = variance_component - retry_variance_component)
write.csv(retry_comparisons, "wing_retry_comparisons.csv", row.names = FALSE)
