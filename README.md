# Supplementary R Code

This repository contains the codes for paper "Robust Space-Filling Design for Computer Experiments with Potential Failure Regions". It has three self-contained R scripts for the aircraft wing weight and induction-motor thermal-network simulations and the robust space-filling design (RSD) illustration. Both simulations use the successful-run mean, seven comparison methods, and an equal total attempt budget.

## Contents

| Script | Purpose |
| :--- | :--- |
| `aircraft_wing_weight_rlhd.R` | Reproduce the 10-input aircraft wing weight simulation and its CSVs and four-panel RMSE figure. |
| `induction_motor_thermal_rlhd.R` | Reproduce the 12-input induction-motor thermal-network simulation and its CSVs and four-panel RMSE figure. |
| `design_plot.R` | Reproduce the bivariate projection illustration, saved as `designplot.png`. |

No external data or files are required. Running the scripts generates the numerical results and figures directly.

## Requirements and Execution

The validated environment uses R 4.4.2, lhs 1.2.0, tidyverse 2.0.0, ggplot2 4.0.0, and patchwork 1.3.2. Numerical or graphical output may differ under other versions.

Install missing packages in R with:

```r
install.packages(c("lhs", "tidyverse", "ggplot2", "patchwork"))
```

From this folder, run the scripts separately:

```sh
Rscript aircraft_wing_weight_rlhd.R
Rscript induction_motor_thermal_rlhd.R
Rscript design_plot.R
```

Each script writes to its own directory when invoked with `Rscript`, even from another working directory. Rerunning a script replaces its generated output files. For interactive use in R or RStudio, first set the working directory to this folder. The two full simulations are computationally intensive, especially the attempt-by-attempt retry comparator. They can be run independently.

## Generate a Design Without Running the Simulations

The following example generates designs only. It does not evaluate either engineering model, simulate missing responses, run Monte Carlo replications, or write output files. The functions `rlhd_axis` and `generate_rlhd` implement the RSD construction described in the manuscript.

Run this code from the directory containing the three R scripts. Load only the seven allocation and sampling functions, not the scripts' top-level simulation commands:

```r
library(lhs)

needed <- c(
  "calibration_c_success", "calibrated_rho_success",
  "calibration_factor", "robust_c_success", "robust_rho_success",
  "rlhd_axis", "generate_rlhd"
)
rsd <- new.env()

for (expr in parse("aircraft_wing_weight_rlhd.R")) {
  if (is.call(expr) &&
      identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) &&
      as.character(expr[[2L]]) %in% needed) {
    eval(expr, envir = rsd)
  }
}

stopifnot(all(vapply(needed, exists, logical(1),
                    envir = rsd, inherits = FALSE)))
```

For illustration, use N = 100 and d = 3, with failure intervals [0.50, 0.80] on x1 and [0.40, 0.60] on x3. The second coordinate is regular. The function arguments below explicitly supply all design settings, so the wing model's default failure intervals are not used.

```r
N <- 100L
d <- 3L
axes <- c(1L, 3L)
lo <- c(0.50, 0.40)
hi <- c(0.80, 0.60)
widths <- hi - lo

pi_R <- 0.50
pi_bounds <- c(0.20, 0.80)
rho_fixed <- rsd$calibrated_rho_success(pi_R, w_vec = widths)
rho_robust <- rsd$robust_rho_success(pi_bounds, w_vec = widths)

set.seed(2026)
X_fixed <- rsd$generate_rlhd(
  N = N, d = d, rho_vec = rho_fixed,
  axes = axes, lo_vec = lo, hi_vec = hi
)
X_robust <- rsd$generate_rlhd(
  N = N, d = d, rho_vec = rho_robust,
  axes = axes, lo_vec = lo, hi_vec = hi
)

stopifnot(
  identical(dim(X_fixed), c(N, d)),
  identical(dim(X_robust), c(N, d)),
  all(is.finite(X_fixed)), all(is.finite(X_robust)),
  all(X_fixed >= 0 & X_fixed <= 1),
  all(X_robust >= 0 & X_robust <= 1)
)
```

`X_fixed` and `X_robust` are the two 100-by-3 design matrices. These are newly generated randomized designs, not the manually allocated midpoint illustration produced by `design_plot.R`.

The arguments `pi_R` and `pi_bounds` are **success** probabilities inside the union failure region. For a planning failure-probability interval [a, b], supply `c(1 - b, 1 - a)`. The fixed-probability function solves the calibration equation. The robust function solves the endpoint-balance equation. The sampler then applies lower-bounded largest remainders, forms marginal substrata, and draws independent permutations and uniform jitters.

This example uses one interior interval per failure-prone coordinate, matching the sampling interface used by the wing simulation. When adapting it, use distinct coordinate indices in `1:d`, keep `0 < lo < hi < 1`, and take N at least 3. Each element of `rho_vec`, `lo_vec`, and `hi_vec` corresponds to the same position in `axes`. Regular coordinates retain ordinary Latin stratification.

## Simulation Settings

Both examples use sample sizes N = 100, 200, 500, and 1000, with B = 10000 replications for every method and setting. The actual failure probabilities are pF = 0.2, 0.3, ..., 0.8. Each method starts with N planned points and has a budget of N attempts.

All inputs are sampled on the unit cube and transformed to their physical ranges inside the response function. The potential failure region is the **union** of the listed marginal intervals. A point in that union fails with probability pF. A point outside the union always succeeds. These failures are imposed Bernoulli missing-output scenarios, not observed solver failures.

The aircraft model returns wing structural weight as a function of 10 geometric, aerodynamic, loading, and weight inputs. The induction-motor model is a two-node lumped-parameter thermal network with 12 inputs and returns stator-winding temperature after 40 minutes. The response functions and all physical input transformations are specified in Section 2 of the corresponding scripts.

| Example | Failure-prone input | Normalized interval |
| :--- | :--- | :--- |
| Wing | x8, ultimate load factor | [0.35, 0.75] |
| Motor | x6, rotor-loss scale | [0.05, 0.20] |
| Motor | x11, ambient temperature | [0.40, 0.80] |

All 10 wing inputs and all 12 motor inputs continue to vary. Only the listed coordinates define the failure regions. The corresponding physical intervals are ultimate load factor [3.725, 5.125], rotor-loss scale [0.825, 0.900], and ambient temperature [28, 36] degrees Celsius. The wing failure region has uniform volume 0.40, and the motor union has uniform volume 0.49. These volumes are distinct from the conditional failure probability pF inside the regions.

The numerical reference mean for each example is calculated from a separate 200000-point randomized LHD. It is a numerical approximation, not an analytic exact mean. The reference seeds are 2035 for the wing and 2036 for the motor. The reference mean is also saved in the replicate-level RDS produced by each simulation.

## Compared Methods

The RSD methods are labeled `RLHD` in the generated figures and CSVs. The seven plot labels are:

1. Ordinary LHD
2. RLHD with true failure probability
3. RLHD with interval [0.2, 0.8]
4. RLHD with interval [pF - 0.1, pF + 0.1]
5. RLHD with worst-case failure probability
6. RLHD with best-case failure probability
7. Ordinary LHD with sequential retries

The two robust methods use the same endpoint-balance allocation rule, with different planning intervals. The best-case and worst-case planning probabilities remain 0.2 and 0.8. They are not replaced by the local interval endpoints. Allocation functions take success probabilities, so the failure interval [a, b] is converted to [1 - b, 1 - a]. No endpoint clipping is needed on this probability grid.

For the local-interval method, the supplied planning interval is centered at the actual pF. This interval is not estimated from pilot data. The robustness rule controls marginal calibration error, not RMSE itself.

The RLHD construction uses lower-bounded largest remainders to assign at least one point to each nonempty marginal component. Each component is then divided into equal-length substrata, with random permutations and independent uniform jitters. The specified failure intervals are all interior intervals, so each active coordinate has three components.

## Estimation and Retries

Ordinary LHD and RLHD make one attempt at every design point. They estimate the mean by averaging only the successful responses, without weighting. Each nonretry replication is checked for a nonempty set of successful responses. The scripts stop rather than silently exclude a zero-success replication.

The retry method starts with an N-point ordinary LHD and processes its rows in the order returned by `lhs::randomLHS`, without an extra shuffle or sorting. Every attempt draws a new Bernoulli outcome at the current input. After a failure, the same row is retried. After a success, execution moves to the next row. The counter stops at N total attempts, including both failures and successes. Some planned rows may therefore remain unattempted. A success on the final allowed attempt is included.

The retry estimate is the mean of the completed responses. If none completes, the estimate is zero and that replication remains in the RMSE calculation. Retries assume independent outcomes across repeated attempts and equal cost per attempt. The comparator does not use unlimited retries or a reduced-size initial design.

## CSVs and Figures

Replace `model` below with `wing` or `motor`.

| File | Contents |
| :--- | :--- |
| `model_naive_interval_sample_size_rmse.csv` | Combined summary, with 196 rows covering seven methods and 28 sample-size/probability settings. Includes RMSE, signed bias, sample variance, allocation masses, successful-response counts, planning intervals, and Monte Carlo standard errors. |
| `model_rmse_B10000.csv` | RMSE table with 28 rows and seven method columns. |
| `model_bias_B10000.csv` | Signed-bias table with the same row and column layout. |
| `model_variance_B10000.csv` | Sample-variance table with the same row and column layout. |
| `model_allocation_parameters.csv` | Allocation masses and planning probability bounds for all method/settings. Ordinary LHD and retries have no RLHD allocation, represented by NA. |
| `model_retry_comparisons.csv` | Each nonretry method compared with retries at the same N and pF. Includes RMSE reduction, paired MSE differences, bias-squared and variance-component differences, and pointwise Monte Carlo intervals. |
| `model_naive_interval_sample_size_rmse.png` | Seven-method RMSE plot with four sample-size panels, no main title, and horizontal range from 0 to 1. |

Running a simulation also writes `model_simulation_replicates.rds`, containing all 1960000 individual estimates, success counts, attempt counts, and the reference mean.

In the wing CSVs, `rho_1` corresponds to x8. The retained `rho_2` and `rho_3` columns are NA because there is only one failure-prone input. In the motor CSVs, `rho_1` and `rho_2` correspond to x6 and x11.

For replicate estimates est[b] and numerical reference mu_ref, the reported quantities are

```text
RMSE = sqrt(mean((est - mu_ref)^2))
bias = mean(est) - mu_ref
variance = sum((est - mean(est))^2) / (B - 1)
variance_component = sum((est - mean(est))^2) / B
```

Consequently, `RMSE^2 = bias^2 + ((B - 1) / B) * variance`. The sample variance describes the variability of individual replicate estimates, not the variance of their Monte Carlo average. CSVs retain numeric values without visual highlighting.

In the retry comparisons, `reduction_pct = 100 * (1 - rmse / retry_rmse)`, so positive values favor the nonretry method. `mse_difference` is method MSE minus retry MSE, so negative values favor the nonretry method. Its standard error is calculated from replicate-index-paired squared-error differences. This retains the shared-design covariance where present. The normal 95% Monte Carlo intervals are pointwise and conditional on the specified model settings and numerical reference. They are not simultaneous intervals. Results at different pF values can share designs, so the 28 settings are not independent hypothesis tests.

## Design Illustration

`design_plot.R` produces a three-dimensional, 10-point illustration with failure intervals x1 in [0.5, 0.8] and x3 in [0.4, 0.6]. The left-safe, failure, and right-safe counts are (3, 5, 2) for x1 and (4, 3, 3) for x3. The second coordinate uses ordinary Latin strata.

These counts are chosen manually for visual clarity. The illustration uses stratum midpoints and seed 2026 for coordinate permutations. It does not apply the calibrated allocation rule or simulate missing responses. The simulation scripts use random jitters instead of these illustration midpoints.
