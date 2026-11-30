# Bivariate projection plot for the RLHD construction.
# This script reproduces the design illustration used in the RLHD manuscript.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

set.seed(2026)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) > 0L) {
  setwd(dirname(normalizePath(sub("^--file=", "", file_arg[1L]))))
}

# ------------------------------------------------------------
# Setup
# ------------------------------------------------------------
d <- 3L
N_DESIGN <- 10L

# Active axes for illustration
ACTIVE_AXES <- c(1L, 3L)

# Axis-specific failure intervals
FAIL_LO <- c(0.5, NA, 0.4)
FAIL_HI <- c(0.8, NA, 0.6)

# ------------------------------------------------------------
# Manual illustration counts
# These are chosen for visual clarity, not from the loss rule.
# n_left + n_fail + n_right must equal N_DESIGN for active axes.
# ------------------------------------------------------------
MANUAL_COUNTS <- list(
  x1 = list(n_left = 3L, n_fail = 5L, n_right = 2L),
  x3 = list(n_left = 4L, n_fail = 3L, n_right = 3L)
)

# ------------------------------------------------------------
# Piecewise-U breaks from manual counts
# ------------------------------------------------------------
piecewise_u_breaks_manual <- function(n_left, n_fail, n_right) {
  stopifnot(n_left + n_fail + n_right > 0)

  b <- numeric(0)

  if (n_left > 0L) {
    b <- c(b, seq(0, n_left / (n_left + n_fail + n_right),
                  length.out = n_left + 1L))
  } else {
    b <- c(0, 0)
  }

  if (n_fail > 0L) {
    b <- c(
      b,
      seq(
        n_left / (n_left + n_fail + n_right),
        (n_left + n_fail) / (n_left + n_fail + n_right),
        length.out = n_fail + 1L
      )[-1L]
    )
  } else {
    b <- c(b, n_left / (n_left + n_fail + n_right))
  }

  if (n_right > 0L) {
    b <- c(
      b,
      seq(
        (n_left + n_fail) / (n_left + n_fail + n_right),
        1,
        length.out = n_right + 1L
      )[-1L]
    )
  } else {
    b <- c(b, 1)
  }

  unique(sort(b))
}

# ------------------------------------------------------------
# Warp from piecewise-U to physical X
# The manual counts determine U-mass split, and then each segment
# is mapped linearly onto left-safe, failure, right-safe in X.
# ------------------------------------------------------------
warp_axis_from_manual <- function(u, lo, hi, n_left, n_fail, n_right) {
  N <- n_left + n_fail + n_right

  left_mass  <- n_left / N
  fail_mass  <- n_fail / N
  right_mass <- n_right / N

  x <- numeric(length(u))

  left_idx  <- u < left_mass
  fail_idx  <- (u >= left_mass) & (u < left_mass + fail_mass)
  right_idx <- u >= (left_mass + fail_mass)

  # left safe: [0, lo]
  if (n_left > 0L) {
    x[left_idx] <- lo * u[left_idx] / left_mass
  }

  # failure: [lo, hi]
  if (n_fail > 0L) {
    x[fail_idx] <- lo + (hi - lo) * (u[fail_idx] - left_mass) / fail_mass
  }

  # right safe: [hi, 1]
  if (n_right > 0L) {
    x[right_idx] <- hi + (1 - hi) * (u[right_idx] - left_mass - fail_mass) / right_mass
  }

  x
}

# ------------------------------------------------------------
# Physical strata breaks from manual U allocation
# ------------------------------------------------------------
strata_x_breaks_manual <- function(lo, hi, n_left, n_fail, n_right) {
  ub <- piecewise_u_breaks_manual(n_left, n_fail, n_right)
  xb <- warp_axis_from_manual(ub, lo, hi, n_left, n_fail, n_right)
  unique(sort(xb))
}

# ------------------------------------------------------------
# Build illustration design
# Active axes: use manual piecewise-U strata midpoints + warp
# Inactive axes: use ordinary uniform LHS midpoints
# ------------------------------------------------------------
build_illustration_design <- function(N) {
  U <- matrix(NA_real_, N, d)
  X <- matrix(NA_real_, N, d)

  for (j in seq_len(d)) {
    sj <- sample.int(N)

    if (j == 1L) {
      ct <- MANUAL_COUNTS$x1
      ub <- piecewise_u_breaks_manual(ct$n_left, ct$n_fail, ct$n_right)
      for (i in seq_len(N)) {
        k <- sj[i]
        U[i, j] <- (ub[k] + ub[k + 1L]) / 2
      }
      X[, j] <- warp_axis_from_manual(
        U[, j], FAIL_LO[1], FAIL_HI[1],
        ct$n_left, ct$n_fail, ct$n_right
      )

    } else if (j == 3L) {
      ct <- MANUAL_COUNTS$x3
      ub <- piecewise_u_breaks_manual(ct$n_left, ct$n_fail, ct$n_right)
      for (i in seq_len(N)) {
        k <- sj[i]
        U[i, j] <- (ub[k] + ub[k + 1L]) / 2
      }
      X[, j] <- warp_axis_from_manual(
        U[, j], FAIL_LO[3], FAIL_HI[3],
        ct$n_left, ct$n_fail, ct$n_right
      )

    } else {
      for (i in seq_len(N)) {
        k <- sj[i]
        U[i, j] <- (k - 0.5) / N
      }
      X[, j] <- U[, j]
    }
  }

  list(U = U, X = X)
}

des <- build_illustration_design(N_DESIGN)
X <- des$X
dat <- data.frame(x1 = X[, 1], x2 = X[, 2], x3 = X[, 3])

# ------------------------------------------------------------
# Axis-specific strata
# ------------------------------------------------------------
x1_strata <- strata_x_breaks_manual(
  FAIL_LO[1], FAIL_HI[1],
  MANUAL_COUNTS$x1$n_left, MANUAL_COUNTS$x1$n_fail, MANUAL_COUNTS$x1$n_right
)

x2_strata <- unique(sort((0:N_DESIGN) / N_DESIGN))

x3_strata <- strata_x_breaks_manual(
  FAIL_LO[3], FAIL_HI[3],
  MANUAL_COUNTS$x3$n_left, MANUAL_COUNTS$x3$n_fail, MANUAL_COUNTS$x3$n_right
)

# ------------------------------------------------------------
# Plot helpers
# ------------------------------------------------------------
strata_vlines <- function(xb) {
  xi <- xb[-c(1L, length(xb))]
  geom_vline(xintercept = xi, linewidth = 0.28, colour = "grey45", linetype = "dotted")
}

strata_hlines <- function(yb) {
  yi <- yb[-c(1L, length(yb))]
  geom_hline(yintercept = yi, linewidth = 0.28, colour = "grey45", linetype = "dotted")
}

axis_breaks <- seq(0, 1, by = 0.2)
axis_labs <- function(z) sprintf("%.1f", z)
MATRIX_MARGIN <- margin(5, 5, 5, 5, "pt")

theme_matrix_faux_axes <- function() {
  theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      axis.title = element_blank(),
      axis.text.x = element_text(size = 9, colour = NA),
      axis.text.y = element_text(size = 9, colour = NA),
      axis.ticks.x = element_line(colour = NA),
      axis.ticks.y = element_line(colour = NA),
      plot.margin = MATRIX_MARGIN
    )
}

theme_matrix_blank <- function() {
  theme_matrix_faux_axes() +
    theme(
      panel.border = element_blank(),
      panel.background = element_rect(fill = "white", colour = NA)
    )
}

theme_pairs <- function(show_x = FALSE, show_y = FALSE) {
  ax_x <- if (show_x) element_text(size = 9, colour = "black") else element_text(size = 9, colour = NA)
  ax_y <- if (show_y) element_text(size = 9, colour = "black") else element_text(size = 9, colour = NA)
  tick_x <- if (show_x) element_line(colour = "black") else element_line(colour = NA)
  tick_y <- if (show_y) element_line(colour = "black") else element_line(colour = NA)

  theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      axis.title = element_blank(),
      axis.text.x = ax_x,
      axis.text.y = ax_y,
      axis.ticks.x = tick_x,
      axis.ticks.y = tick_y,
      legend.position = "none",
      plot.margin = MATRIX_MARGIN
    )
}

failure_x_layer <- function(lo, hi, fill = "grey85", alpha = 0.5) {
  list(
    annotate("rect", xmin = lo, xmax = hi, ymin = 0, ymax = 1, fill = fill, alpha = alpha),
    geom_vline(xintercept = c(lo, hi), linetype = "dashed", linewidth = 0.35, colour = "black")
  )
}

failure_y_layer <- function(lo, hi, fill = "grey75", alpha = 0.35) {
  list(
    annotate("rect", xmin = 0, xmax = 1, ymin = lo, ymax = hi, fill = fill, alpha = alpha),
    geom_hline(yintercept = c(lo, hi), linetype = "dashed", linewidth = 0.35, colour = "black")
  )
}

pair_panel <- function(xvar, yvar, show_x, show_y, x_strata, y_strata,
                       x_fail = NULL, y_fail = NULL) {
  p <- ggplot(dat, aes(x = .data[[xvar]], y = .data[[yvar]]))

  if (!is.null(x_fail)) {
    p <- p + failure_x_layer(x_fail[1], x_fail[2])
  }
  if (!is.null(y_fail)) {
    p <- p + failure_y_layer(y_fail[1], y_fail[2])
  }

  p +
    strata_vlines(x_strata) +
    strata_hlines(y_strata) +
    geom_point(size = 1.85, colour = "black", shape = 16, stroke = 0) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    scale_x_continuous(breaks = axis_breaks, labels = axis_labs) +
    scale_y_continuous(breaks = axis_breaks, labels = axis_labs) +
    theme_pairs(show_x = show_x, show_y = show_y)
}

diag_panel <- function(label_parse) {
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
             fill = "white", colour = "black", linewidth = 0.7) +
    annotate("text", x = 0.5, y = 0.5, label = label_parse, parse = TRUE, size = 5.2) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    scale_x_continuous(breaks = axis_breaks, labels = axis_labs) +
    scale_y_continuous(breaks = axis_breaks, labels = axis_labs) +
    theme_matrix_faux_axes()
}

blank_panel <- ggplot(data.frame(x = 0.5, y = 0.5), aes(x, y)) +
  geom_blank() +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
  scale_x_continuous(breaks = axis_breaks, labels = axis_labs) +
  scale_y_continuous(breaks = axis_breaks, labels = axis_labs) +
  theme_matrix_blank()

# ------------------------------------------------------------
# Panels
# ------------------------------------------------------------
p12 <- pair_panel(
  "x1", "x2",
  show_x = FALSE, show_y = TRUE,
  x_strata = x1_strata, y_strata = x2_strata,
  x_fail = c(FAIL_LO[1], FAIL_HI[1]),
  y_fail = NULL
)

p13 <- pair_panel(
  "x1", "x3",
  show_x = TRUE, show_y = TRUE,
  x_strata = x1_strata, y_strata = x3_strata,
  x_fail = c(FAIL_LO[1], FAIL_HI[1]),
  y_fail = c(FAIL_LO[3], FAIL_HI[3])
)

p23 <- pair_panel(
  "x2", "x3",
  show_x = TRUE, show_y = FALSE,
  x_strata = x2_strata, y_strata = x3_strata,
  x_fail = NULL,
  y_fail = c(FAIL_LO[3], FAIL_HI[3])
)

fig <- (
  diag_panel("italic(x)[1]") | blank_panel | blank_panel
) / (
  p12 | diag_panel("italic(x)[2]") | blank_panel
) / (
  p13 | p23 | diag_panel("italic(x)[3]")
)

fig <- fig +
  plot_layout(widths = c(1, 1, 1), heights = c(1, 1, 1)) +
  plot_annotation(
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 8.5, colour = "grey30")
    )
  )

ggsave(
  filename = "designplot.png",
  plot = fig,
  width = 7,
  height = 7,
  dpi = 200
)
