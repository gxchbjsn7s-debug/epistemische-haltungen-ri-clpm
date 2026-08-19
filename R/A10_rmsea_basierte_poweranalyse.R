# A10: RMSEA-basierte Poweranalyse
# Arbeitsverzeichnis festlegen.

# 10. RMSEA-basierte Poweranalyse -------------------------------------------------------

setwd(this.path::this.dir())


# Benötigte Pakete laden.

suppressWarnings(suppressPackageStartupMessages({
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(semTools)
}))

visible_checks <- TRUE


# Stichprobengröße, Freiheitsgrade, Signifikanzniveau und Zielpower festlegen.

n_observed <- 914
df_final_model <- 404
alpha_level <- .05
target_power <- .80


# Close-Fit-, Poor-Fit- und Not-Close-Fit-Test mit den festgelegten Null- und Alternativwerten definieren.

rmsea_scenarios <- tibble::tibble(
  analyse = c(
    "Close-Fit-Test",
    "Poor-Fit-Test",
    "Not-Close-Fit-Test"
  ),
  rmsea0 = c(.05, .10, .05),
  rmseaA = c(.08, .05, .01),
  fragestellung = c(
    "Power, die Nullhypothese enger Modellpassung bei einem Populations-RMSEA von .08 zurückzuweisen",
    "Power, die Nullhypothese schlechter Modellpassung bei einem Populations-RMSEA von .05 zurückzuweisen",
    "Power, die Nullhypothese nicht enger Modellpassung bei einem Populations-RMSEA von .01 zurückzuweisen"
  )
)


# Power der drei RMSEA-basierten Tests bei der vorhandenen Stichprobengröße berechnen.

rmsea_power_observed <- rmsea_scenarios |>
  dplyr::rowwise() |>
  dplyr::mutate(
    power_observed = suppressWarnings(semTools::findRMSEApower(
      rmsea0 = rmsea0,
      rmseaA = rmseaA,
      df = df_final_model,
      n = n_observed,
      alpha = alpha_level
    ))
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    power_observed_display = dplyr::if_else(
      power_observed > .999,
      "> .999",
      formatC(power_observed, format = "f", digits = 3)
    )
  )


# Erforderliche Stichprobengröße für die festgelegte Zielpower berechnen.

rmsea_required_n <- rmsea_scenarios |>
  dplyr::rowwise() |>
  dplyr::mutate(
    n_required = suppressWarnings(semTools::findRMSEAsamplesize(
      rmsea0 = rmsea0,
      rmseaA = rmseaA,
      df = df_final_model,
      power = target_power,
      alpha = alpha_level
    ))
  ) |>
  dplyr::ungroup()


# Powerkurven der drei RMSEA-basierten Tests berechnen und darstellen.

n_grid <- seq(10, 150, by = 2)

rmsea_power_curve <- tidyr::crossing(
  rmsea_scenarios,
  n = n_grid
) |>
  dplyr::rowwise() |>
  dplyr::mutate(
    power = suppressWarnings(semTools::findRMSEApower(
      rmsea0 = rmsea0,
      rmseaA = rmseaA,
      df = df_final_model,
      n = n,
      alpha = alpha_level
    ))
  ) |>
  dplyr::ungroup()

ggplot2::ggplot(
  rmsea_power_curve,
  ggplot2::aes(x = n, y = power, color = analyse)
) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::geom_vline(
    data = rmsea_required_n,
    ggplot2::aes(xintercept = n_required, color = analyse),
    linetype = "dotted",
    show.legend = FALSE
  ) +
  ggplot2::geom_hline(yintercept = target_power, linetype = "dashed", color = "grey30") +
  ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = .20)) +
  ggplot2::scale_x_continuous(breaks = seq(0, 150, by = 25), limits = c(10, 150)) +
  ggplot2::labs(
    title = "RMSEA-basierte Power nach Stichprobengröße",
    x = "Stichprobengröße",
    y = "Power",
    color = "Analyse"
  ) +
  ggplot2::theme_minimal() +
  ggplot2::theme(
    legend.position = "bottom",
    panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(size = 14, face = "bold")
  )
