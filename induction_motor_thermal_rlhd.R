# Failure region: x6 in [0.05, 0.20] OR x11 in [0.40, 0.80].
# Induction motor thermal-network RLHD simulation.
# This script reproduces the empirical RMSE plot for the induction motor
# thermal-network example in the RLHD manuscript.

suppressPackageStartupMessages({
  library(lhs)
  library(tidyverse)
})

set.seed(2036)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) > 0L) {
  setwd(dirname(normalizePath(sub("^--file=", "", file_arg[1L]))))
}

# -----------------------------------------------------------------------------
# 1. Induction motor thermal example settings
# -----------------------------------------------------------------------------
d <- 12L
sample_sizes <- c(100L, 200L, 500L, 1000L)
B_sim <- 10000L
N_true <- 200000L
ACTIVE_AXES <- c(6L, 11L)

# Failure-prone inputs for the imposed missing-output scenario:
# x6: rotor-loss scale
# x11: ambient temperature
FAIL_LO_VEC <- c(0.05, 0.40)
FAIL_HI_VEC <- c(0.20, 0.80)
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
# 2. Engineering simulator: two-node induction motor thermal network
# -----------------------------------------------------------------------------
# The model follows the low-order lumped-parameter thermal-network structure used
# for induction-machine temperature prediction. The output is the stator winding
# temperature after a fixed 40-minute operating interval.
induction_motor_temperature <- function(X) {
  if (!is.matrix(X)) X <- matrix(X, nrow = 1L)

  R_sa_base <- 0.050 + (0.180 - 0.050) * X[, 1]
  R_sr_base <- 0.080 + (0.180 - 0.080) * X[, 2]
  C_s <- 12000 + (30000 - 12000) * X[, 3]
  C_r <- 8000 + (24000 - 8000) * X[, 4]

  stator_loss_scale <- 0.80 + (1.30 - 0.80) * X[, 5]
  rotor_loss_scale <- 0.80 + (1.30 - 0.80) * X[, 6]
  iron_loss_scale <- 0.70 + (1.30 - 0.70) * X[, 7]
  torque_pu <- 0.35 + (1.20 - 0.35) * X[, 8]
  speed_pu <- 0.25 + (1.20 - 0.25) * X[, 9]
  cooling_flow <- 0.60 + (1.60 - 0.60) * X[, 10]
  ambient_temp <- 20.0 + (40.0 - 20.0) * X[, 11]
  conv_exp <- 0.45 + (0.90 - 0.45) * X[, 12]

  cooling_effect <- cooling_flow * (0.45 + speed_pu)^conv_exp
  R_sa <- R_sa_base / cooling_effect
  R_sr <- R_sr_base * (1.10 - 0.10 * speed_pu)

  P_stator <- stator_loss_scale *
    (35 + 130 * torque_pu^2 + 35 * speed_pu^1.5)
  P_rotor <- rotor_loss_scale *
    (25 + 95 * torque_pu^2 / (0.40 + speed_pu)) +
    iron_loss_scale * 35 * speed_pu^1.8

  a11 <- -(1 / R_sa + 1 / R_sr) / C_s
  a12 <- (1 / R_sr) / C_s
  a21 <- (1 / R_sr) / C_r
  a22 <- -(1 / R_sr) / C_r

  b1 <- P_stator / C_s
  b2 <- P_rotor / C_r

  det_a <- a11 * a22 - a12 * a21
  ss1 <- -(a22 * b1 - a12 * b2) / det_a
  ss2 <- -(-a21 * b1 + a11 * b2) / det_a

  t_end <- 2400
  tr_half <- 0.5 * (a11 + a22)
  diff_half <- 0.5 * (a11 - a22)
  delta <- sqrt(diff_half^2 + a12 * a21)
  delta_t <- delta * t_end

  exp_tr <- exp(tr_half * t_end)
  sinh_over_delta <- ifelse(
    delta < 1e-12,
    t_end,
    sinh(delta_t) / delta
  )
  cosh_delta <- cosh(delta_t)

  e11 <- exp_tr * (cosh_delta + diff_half * sinh_over_delta)
  e12 <- exp_tr * (a12 * sinh_over_delta)

  stator_rise <- ss1 - (e11 * ss1 + e12 * ss2)
  ambient_temp + stator_rise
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
  stopifnot(length(N) == 1L, N == as.integer(N), 0 <= lo, lo < hi,
            hi <= 1, 0 < rho, rho < 1)
  ell <- c(lo, hi - lo, 1 - hi)
  t_breaks <- c(0, lo, hi, 1)
  safe_len <- lo + (1 - hi)

  p <- c(
    (1 - rho) * lo / safe_len,
    rho,
    (1 - rho) * (1 - hi) / safe_len
  )

  # Boundary intervals have only two positive-length partition components.
  keep <- ell > 0
  ell <- ell[keep]
  p <- p[keep]
  t_breaks <- unique(t_breaks)
  K <- length(p)
  stopifnot(N >= K, length(t_breaks) == K + 1L)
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

  if (sum(Delta) == 0L) return(NA_real_)
  mean(Y[Delta == 1L])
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
  if (run$completed == 0L) return(0)
  mean(f_fn(X[seq_len(run$completed), , drop = FALSE]))
}

# -----------------------------------------------------------------------------
# 5. Empirical simulation over sample sizes
# -----------------------------------------------------------------------------
X_true <- randomLHS(N_true, d)
true_mu <- mean(induction_motor_temperature(X_true))

rho_robust <- robust_rho_success(pi_interval)
rho_worst_case <- calibrated_rho_success(pi_interval[1])
rho_best_case <- calibrated_rho_success(pi_interval[2])

method_levels <- c(
  "Ordinary LHD",
  "RLHD with true failure probability",
  "RLHD with interval [0.2, 0.8]",
  "RLHD with worst-case failure probability",
  "RLHD with best-case failure probability",
  "Ordinary LHD with sequential retries",
  "RLHD with interval [pF - 0.1, pF + 0.1]"
)

method_ids <- c("lhd", "true", "interval", "worst", "best", "retry", "local_interval")
rho_constant <- list(interval = rho_robust, worst = rho_worst_case,
                     best = rho_best_case)
batch_size <- 50L

# Fixed batches retain the original seed schedule for every interval scenario.
# The first two prototype coordinates are mapped to physical inputs x6 and x11.
# Column permutation preserves the same independent marginal construction.
prototype_axes <- seq_along(ACTIVE_AXES)
column_order <- order(c(ACTIVE_AXES, setdiff(seq_len(d), ACTIVE_AXES)))
replicate_results <- list()

run_sample_size <- function(N) {
  estimates <- array(NA_real_, dim = c(B_sim, length(method_ids), length(actual_fail_prob_seq)),
                     dimnames = list(NULL, method_ids, as.character(actual_fail_prob_seq)))
  successes <- estimates

  process_design <- function(method_id, p_indices, rho = NULL) {
    for (start in seq.int(1L, B_sim, by = batch_size)) {
      indices <- seq.int(start, min(B_sim, start + batch_size - 1L))
      nb <- length(indices)
      blocks <- lapply(indices, function(i) {
        if (method_id == "lhd") {
          randomLHS(N, d)
        } else {
          generate_rlhd(N, d, rho, axes = prototype_axes)
        }
      })
      X <- do.call(rbind, blocks)
      inside <- in_failure_region(X, axes = prototype_axes)
      Y <- matrix(induction_motor_temperature(X[, column_order, drop = FALSE]), nrow = N)
      for (pp in p_indices) {
        pi_x <- ifelse(inside, 1 - actual_fail_prob_seq[pp], 1)
        delta <- matrix(rbinom(N * nb, 1L, pi_x), nrow = N)
        count <- colSums(delta)
        stopifnot(all(count > 0L))
        successes[indices, method_id, pp] <<- count
        estimates[indices, method_id, pp] <<- colSums(Y * delta) / count

        if (method_id == "lhd") {
          success_prob <- matrix(pi_x, nrow = N)
          for (b in seq_len(nb)) {
            run <- retry_attempts(success_prob[, b], budget = N)
            stopifnot(run$total_trials == N)
            successes[indices[b], "retry", pp] <<- run$completed
            estimates[indices[b], "retry", pp] <<-
              if (run$completed == 0L) 0 else mean(Y[seq_len(run$completed), b])
          }
        }
      }
    }
  }

  set.seed(9303600L + N)
  process_design("lhd", seq_along(actual_fail_prob_seq))
  for (id in names(rho_constant)) {
    set.seed(9303600L + N + match(id, method_ids) * 10000L)
    process_design(id, seq_along(actual_fail_prob_seq), rho_constant[[id]])
  }
  for (pp in seq_along(actual_fail_prob_seq)) {
    set.seed(9403600L + N + pp * 10000L)
    process_design("true", pp, calibrated_rho_success(1 - actual_fail_prob_seq[pp]))
  }
  for (pp in seq_along(actual_fail_prob_seq)) {
    set.seed(21036000L + (match(N, sample_sizes) - 1L) * 100L + pp)
    rho_local <- robust_rho_success(local_success_interval(actual_fail_prob_seq[pp]))
    process_design("local_interval", pp, rho_local)
  }
  stopifnot(all(is.finite(estimates)), all(successes >= 0L), all(successes <= N))

  result <- map_dfr(seq_along(actual_fail_prob_seq), function(pp) {
    map_dfr(seq_along(method_ids), function(mm) {
      id <- method_ids[mm]
      errors <- estimates[, mm, pp] - true_mu
      key <- paste(N, actual_fail_prob_seq[pp], id, sep = "_")
      replicate_results[[key]] <<- data.frame(
        method = method_levels[mm], N = N, fail_prob = actual_fail_prob_seq[pp],
        replication = seq_len(B_sim), estimate = estimates[, mm, pp],
        successes = successes[, mm, pp], total_trials = N
      )
      rho <- if (id == "true") {
        calibrated_rho_success(1 - actual_fail_prob_seq[pp])
      } else if (id == "local_interval") {
        robust_rho_success(local_success_interval(actual_fail_prob_seq[pp]))
      } else if (id %in% names(rho_constant)) rho_constant[[id]] else rep(NA_real_, length(ACTIVE_AXES))
      planning_failure <- switch(id,
        true = rep(actual_fail_prob_seq[pp], 2L),
        interval = 1 - rev(pi_interval),
        worst = rep(1 - pi_interval[1L], 2L),
        best = rep(1 - pi_interval[2L], 2L),
        local_interval = actual_fail_prob_seq[pp] + c(-LOCAL_FAIL_HALF_WIDTH, LOCAL_FAIL_HALF_WIDTH),
        c(NA_real_, NA_real_)
      )
      tibble(
        method = method_levels[mm], N = N, fail_prob = actual_fail_prob_seq[pp],
        pi_actual = 1 - actual_fail_prob_seq[pp], rmse = sqrt(mean(errors^2)),
        bias = mean(errors), variance = var(errors), missing_estimates = 0L,
        variance_component = mean((errors - mean(errors))^2),
        rho_1 = rho[1], rho_2 = rho[2],
        replications = B_sim, mean_successes = mean(successes[, mm, pp]),
        min_successes = min(successes[, mm, pp]),
        max_successes = max(successes[, mm, pp]),
        total_attempts_per_replication = N,
        mse_mcse = sd(errors^2) / sqrt(B_sim),
        bias_mcse = sd(errors) / sqrt(B_sim),
        planning_fail_lower = planning_failure[1L], planning_fail_upper = planning_failure[2L]
      )
    })
  })
  cat(sprintf("Motor rotor-loss-and-ambient case: N=%d complete.\n", N))
  result
}

empirical_results <- map_dfr(sample_sizes, run_sample_size)

plot_method_levels <- method_levels[c(1L, 2L, 3L, 7L, 4L, 5L, 6L)]
empirical_results <- empirical_results %>%
  mutate(
    method = factor(method, levels = plot_method_levels),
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
  filename = "motor_naive_interval_sample_size_rmse.png",
  plot = empirical_plot,
  width = 9.5,
  height = 6,
  dpi = 300
)

cat("Induction motor RLHD-naive interval sample-size RMSE:\n")
print(empirical_results)

write.csv(
  empirical_results,
  file = "motor_naive_interval_sample_size_rmse.csv",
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
    file = paste0("motor_", metric, "_B", B_sim, ".csv"),
    row.names = FALSE
  )
}

saveRDS(
  list(reference_mean = true_mu, replicates = bind_rows(replicate_results)),
  file = "motor_simulation_replicates.rds"
)

# These additional exports use the same estimates without new simulation draws.
allocation_parameters <- empirical_results %>%
  select(N, fail_prob, method, starts_with("rho_"), planning_fail_lower, planning_fail_upper)
write.csv(allocation_parameters, "motor_allocation_parameters.csv", row.names = FALSE)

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
write.csv(retry_comparisons, "motor_retry_comparisons.csv", row.names = FALSE)
