library(ggplot2)
library(dplyr)
library(gridExtra)

# Sensitivity heatmap function
# Complier average treatment effect sensitivity function: corrected(x) = (1 - gamma) * x - gamma * SATE_D
#
# x_est        : point estimate
# x_lo         : CI lower bound
# x_hi         : CI upper bound
# gamma_range  : numeric vector of gamma values (ratio of defiers to compliers)
# sated_range  : numeric vector of SATE_D values
#
# Returns: a list with plots p1 (corrected estimate) and p2 (CI lower bound)

sensitivity_heatmap <- function(x_est, x_lo, x_hi, gamma_range, sated_range) {
  
  correct <- function(x, gamma, sate_d) (1 - gamma) * x - gamma * sate_d
  
  grid <- expand.grid(gamma = gamma_range, SATE_D = sated_range) %>%
    mutate(
      est_corr = correct(x_est, gamma, SATE_D),
      lo_corr  = correct(x_lo,  gamma, SATE_D),
      hi_corr  = correct(x_hi,  gamma, SATE_D)
    )
  
  # Plot 1: corrected point estimate, dashed where estimate = 0 
  p1 <- ggplot(grid, aes(x = SATE_D, y = gamma, fill = est_corr)) +
    geom_tile() +
    geom_contour(aes(z = est_corr), breaks = 0,
                 color = "black", linewidth = 0.9, linetype = "dashed") +
    scale_fill_gradient2(
      low      = "#2166ac",
      mid      = "white",
      high     = "#d6604d",
      midpoint = 0,
      name     = "Point est."
    ) +
    labs(
      title = paste0(
        "Original estimate: ", x_est, "\n",
        "Dashed: point est. = 0"
      ),
      x = expression(SATE[D]),
      y = expression(gamma)
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title    = element_text(size = 18),
      plot.subtitle = element_text(color = "grey40", size = 10)
    )
  
  # Plot 2: corrected CI lower bound, dashed where lower bound = 0 
  p2 <- ggplot(grid, aes(x = SATE_D, y = gamma, fill = lo_corr)) +
    geom_tile() +
    geom_contour(aes(z = lo_corr), breaks = 0,
                 color = "black", linewidth = 0.9, linetype = "dashed") +
    scale_fill_gradient2(
      low      = "#2166ac",
      mid      = "white",
      high     = "#d6604d",
      midpoint = 0,
      name     = "CI lower\nbound"
    ) +
    labs(
      title = paste0(
        "Original 90% CI: [", x_lo, ", ", x_hi, "]\n",
        "Dashed: lower bound = 0"
      ),
      x = expression(SATE[D]),
      y = expression(gamma)
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title    = element_text(size = 18),
      plot.subtitle = element_text(color = "grey40", size = 10)
    )
  
  list(p1 = p1, p2 = p2)
}

# LOS
plot_los <- sensitivity_heatmap(
  x_est       = -0.18,
  x_lo        = -0.46,
  x_hi        =  0.00,
  gamma_range = seq(0, 0.2,  length.out = 50),
  sated_range = seq(-2, 0, length.out = 50)
)

los_fig <- gridExtra::grid.arrange(plot_los$p1, plot_los$p2, ncol = 2)
ggsave("analysis/los_sensitivity_estimate.pdf", plot = plot_los$p1, dpi = 300, width = 6, height = 4, units = "in")
ggsave("analysis/los_sensitivity.pdf", plot = los_fig, dpi = 300, width = 8, height = 4, units = "in")

# readmission
plot_readm <- sensitivity_heatmap(
  x_est       = -0.02,
  x_lo        = -0.11,
  x_hi        =  0.03,
  gamma_range = seq(0, 0.1,  length.out = 50),
  sated_range = seq(-1, 0, length.out = 50)
)

readm_fig <- gridExtra::grid.arrange(plot_readm$p1, plot_readm$p2, ncol = 2)
ggsave("analysis/readm_sensitivity_estimate.pdf", plot = plot_readm$p1, dpi = 300, width = 6, height = 4, units = "in")
ggsave("analysis/readm_sensitivity.pdf", plot = los_fig, dpi = 300, width = 8, height = 4, units = "in")

