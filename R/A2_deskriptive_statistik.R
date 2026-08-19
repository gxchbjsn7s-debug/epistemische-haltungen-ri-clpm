# A.2 Deskriptive Statistik

# Arbeitsumgebung
setwd(this.path::this.dir())

# Pakete und Hilfsfunktionen
suppressWarnings(suppressPackageStartupMessages({
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(ggplot2)
}))

path_out <- function(...) file.path(getwd(), ...)

read_object <- function(file) {
  readRDS(path_out(file))
}

to_num <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA
  x <- gsub(",", ".", x)
  suppressWarnings(as.numeric(x))
}

score_from_items <- function(df, cols, min_items = ceiling(length(cols) / 2)) {
  item_df <- as.data.frame(lapply(df[, cols, drop = FALSE], to_num))
  n_observed <- rowSums(!is.na(item_df))
  score <- rowMeans(item_df, na.rm = TRUE)
  score[n_observed < min_items] <- NA_real_
  score
}

label_gender <- function(x) {
  dplyr::case_when(
    is.na(x) | trimws(as.character(x)) == "" ~ "fehlend",
    trimws(as.character(x)) == "1" ~ "männlich",
    trimws(as.character(x)) == "2" ~ "weiblich",
    trimws(as.character(x)) == "3" ~ "divers",
    TRUE ~ paste0("andere Kategorie: ", trimws(as.character(x)))
  )
}

cronbach_alpha <- function(df, cols) {
  if (length(cols) < 2) {
    return(data.frame(n_complete = 0L, alpha = NA_real_))
  }

  item_df <- as.data.frame(lapply(df[, cols, drop = FALSE], to_num))
  item_df <- item_df[stats::complete.cases(item_df), , drop = FALSE]

  if (nrow(item_df) < 3) {
    return(data.frame(n_complete = nrow(item_df), alpha = NA_real_))
  }

  total_var <- stats::var(rowSums(item_df), na.rm = TRUE)
  item_var <- sum(vapply(item_df, stats::var, numeric(1), na.rm = TRUE))

  if (!is.finite(total_var) || total_var <= 0) {
    return(data.frame(n_complete = nrow(item_df), alpha = NA_real_))
  }

  k <- length(cols)
  data.frame(
    n_complete = nrow(item_df),
    alpha = k / (k - 1) * (1 - item_var / total_var)
  )
}

visible_checks <- TRUE
interactive_plots <- TRUE
save_plots <- FALSE

show_plot <- function(plot, file = NULL, width = 9, height = 6) {
  if (isTRUE(interactive_plots)) print(plot)
  if (isTRUE(save_plots) && !is.null(file)) {
    ggplot2::ggsave(path_out(file), plot = plot, width = width, height = height)
  }
  invisible(plot)
}

# Daten laden
dat_wide_filtered <- read_object("dat_wide_filtered.rds")
item_cols_main <- read_object("item_cols_main.rds")

if (isTRUE(visible_checks)) print(dim(dat_wide_filtered))
if (isTRUE(visible_checks)) print(head(names(dat_wide_filtered), 20))

# Stichprobenmerkmale beschreiben
age_var <- "Alter"
gender_var <- "Geschlecht"

station_summary <- dat_wide_filtered |>
  dplyr::count(Station, name = "n") |>
  dplyr::mutate(prozent = 100 * n / sum(n)) |>
  dplyr::arrange(Station)

age_values <- to_num(dat_wide_filtered[[age_var]])
age_values_valid <- age_values[!is.na(age_values)]

age_summary <- data.frame(
  variable = age_var,
  n_gueltig = length(age_values_valid),
  n_fehlend = sum(is.na(age_values)),
  mittelwert = if (length(age_values_valid) > 0) mean(age_values_valid) else NA_real_,
  sd = if (length(age_values_valid) > 1) stats::sd(age_values_valid) else NA_real_,
  median = if (length(age_values_valid) > 0) stats::median(age_values_valid) else NA_real_,
  minimum = if (length(age_values_valid) > 0) min(age_values_valid) else NA_real_,
  maximum = if (length(age_values_valid) > 0) max(age_values_valid) else NA_real_
)

gender_values <- as.character(dat_wide_filtered[[gender_var]])

gender_summary <- data.frame(Geschlecht = gender_values, stringsAsFactors = FALSE) |>
  dplyr::mutate(Geschlecht = label_gender(Geschlecht)) |>
  dplyr::count(Geschlecht, name = "n") |>
  dplyr::mutate(prozent = 100 * n / sum(n)) |>
  dplyr::arrange(Geschlecht)

sample_summary <- data.frame(
  n_personen = nrow(dat_wide_filtered),
  n_mit_alter = age_summary$n_gueltig,
  n_ohne_alter = age_summary$n_fehlend,
  n_mit_geschlecht = sum(gender_summary$n[gender_summary$Geschlecht != "fehlend"]),
  n_ohne_geschlecht = sum(gender_summary$n[gender_summary$Geschlecht == "fehlend"])
)

knitr::kable(
  station_summary |>
    dplyr::mutate(Station = dplyr::recode(Station, MITSCH = "Mitscherlich")) |>
    dplyr::rename(`%` = prozent),
  digits = 2,
  caption = "Tabelle A1. Verteilung der finalen Analysestichprobe nach Station."
)

knitr::kable(
  age_summary |>
    dplyr::rename(
      Merkmal = variable,
      `n gültig` = n_gueltig,
      `n fehlend` = n_fehlend,
      M = mittelwert,
      SD = sd,
      Median = median,
      Minimum = minimum,
      Maximum = maximum
    ),
  digits = 2,
  caption = "Tabelle A2. Alterskennwerte der finalen Analysestichprobe."
)

knitr::kable(
  gender_summary |>
    dplyr::rename(`%` = prozent),
  digits = 2,
  caption = "Tabelle A3. Geschlechtsverteilung der finalen Analysestichprobe."
)

# Zielskalenwerte bilden
etmcq_keep <- list(
  TRUST = c(1, 2, 12, 13, 18),
  MISTRUST = c(9, 14, 15),
  CREDULITY = c(7, 10, 16, 17)
)

target_scale_specs <- list(
  TRUST = list(skala = "ETMCQ", subskala = "TRUST", items = etmcq_keep$TRUST),
  MISTRUST = list(skala = "ETMCQ", subskala = "MISTRUST", items = etmcq_keep$MISTRUST),
  CREDULITY = list(skala = "ETMCQ", subskala = "CREDULITY", items = etmcq_keep$CREDULITY),
  SCLK11 = list(skala = "SCLK11", subskala = NULL, items = 1:11)
)

build_item_names <- function(tp, spec) {
  tp_tag <- sprintf("X%02d", tp)
  if (!is.null(spec$subskala)) {
    paste(tp_tag, spec$skala, spec$subskala, sprintf("%03d", spec$items), sep = ".")
  } else {
    paste(tp_tag, spec$skala, sprintf("%03d", spec$items), sep = ".")
  }
}

scale_item_map <- dplyr::bind_rows(lapply(1:8, function(tp) {
  dplyr::bind_rows(lapply(names(target_scale_specs), function(construct) {
    cols <- build_item_names(tp, target_scale_specs[[construct]])
    data.frame(
      messzeitpunkt = paste0("X", sprintf("%02d", tp)),
      construct = construct,
      n_items_expected = length(cols),
      n_items_available = sum(cols %in% names(dat_wide_filtered)),
      min_items_for_score = ceiling(length(cols) / 2),
      stringsAsFactors = FALSE
    )
  }))
}))

for (tp in 1:8) {
  tp_tag <- sprintf("X%02d", tp)
  for (construct in names(target_scale_specs)) {
    cols <- build_item_names(tp, target_scale_specs[[construct]])
    dat_wide_filtered[[paste0(construct, "_score_", tp_tag)]] <- score_from_items(
      dat_wide_filtered,
      cols = cols,
      min_items = ceiling(length(cols) / 2)
    )
  }
}

if (isTRUE(visible_checks)) print(scale_item_map)
if (isTRUE(visible_checks)) {
  print(grep("^(TRUST|MISTRUST|CREDULITY|SCLK11)_score_X", names(dat_wide_filtered), value = TRUE))
}

# Deskriptive Kennwerte der Skalenwerte berechnen
target_score_vars <- c(
  paste0("TRUST_score_X", sprintf("%02d", 1:8)),
  paste0("MISTRUST_score_X", sprintf("%02d", 1:8)),
  paste0("CREDULITY_score_X", sprintf("%02d", 1:8)),
  paste0("SCLK11_score_X", sprintf("%02d", 1:8))
)

scale_descriptives <- dplyr::bind_rows(lapply(target_score_vars, function(v) {
  x <- dat_wide_filtered[[v]]
  data.frame(
    variable = v,
    construct = sub("_score_X\\d{2}$", "", v),
    messzeitpunkt = stringr::str_extract(v, "X\\d{2}$"),
    n = sum(!is.na(x)),
    mean = mean(x, na.rm = TRUE),
    sd = stats::sd(x, na.rm = TRUE),
    min = min(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))

scale_descriptives <- scale_descriptives |>
  dplyr::mutate(
    construct = factor(construct, levels = c("TRUST", "MISTRUST", "CREDULITY", "SCLK11")),
    messzeitpunkt = factor(messzeitpunkt, levels = paste0("X", sprintf("%02d", 1:8)))
  ) |>
  dplyr::arrange(construct, messzeitpunkt)

knitr::kable(
  scale_descriptives |>
    dplyr::mutate(
      construct = dplyr::recode(
        as.character(construct),
        TRUST = "Trust",
        MISTRUST = "Mistrust",
        CREDULITY = "Credulity",
        SCLK11 = "SCL-K11"
      ),
      messzeitpunkt = sub("^X", "T", as.character(messzeitpunkt)),
      mean = round(mean, 2),
      sd = round(sd, 2),
      min = round(min, 2),
      max = round(max, 2)
    ) |>
    dplyr::select(Skala = construct, Messzeitpunkt = messzeitpunkt, n, M = mean, SD = sd, Min = min, Max = max),
  caption = "Tabelle A4. Deskriptive Kennwerte der beobachteten Zielskalen pro Messzeitpunkt."
)

# Verläufe der beobachteten Skalenwerte darstellen
scale_plot_data <- scale_descriptives |>
  dplyr::mutate(
    lower = mean - sd,
    upper = mean + sd,
    messzeitpunkt_num = as.numeric(messzeitpunkt),
    y_min = ifelse(construct == "SCLK11", 0, 1),
    y_max = ifelse(construct == "SCLK11", 4, 7)
  )

for (construct_i in c("TRUST", "MISTRUST", "CREDULITY", "SCLK11")) {
  plot_data_i <- scale_plot_data |>
    dplyr::filter(construct == construct_i)

  y_limits_i <- c(unique(plot_data_i$y_min), unique(plot_data_i$y_max))

  p_scale_trajectory_i <- ggplot2::ggplot(
    plot_data_i,
    ggplot2::aes(x = messzeitpunkt, y = mean, group = 1)
  ) +
    ggplot2::geom_line(linewidth = 0.5, color = "grey30") +
    ggplot2::geom_point(size = 2, color = "black") +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lower, ymax = upper),
      width = 0.12,
      linewidth = 0.4,
      color = "grey30"
    ) +
    ggplot2::coord_cartesian(ylim = y_limits_i) +
    ggplot2::labs(
      title = paste0("Beobachteter Verlauf ", construct_i),
      x = "Messzeitpunkt",
      y = "Mittelwert"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

  show_plot(
    p_scale_trajectory_i,
    paste0("02_observed_scale_trajectory_", tolower(construct_i), ".png"),
    width = 7,
    height = 4.5
  )
}

# Interne Konsistenz der Zielskalen schätzen
reliability_table <- dplyr::bind_rows(lapply(1:8, function(tp) {
  dplyr::bind_rows(lapply(names(target_scale_specs), function(construct) {
    cols <- build_item_names(tp, target_scale_specs[[construct]])
    alpha_out <- cronbach_alpha(dat_wide_filtered, cols)
    data.frame(
      construct = construct,
      messzeitpunkt = paste0("X", sprintf("%02d", tp)),
      n_items = length(cols),
      n_complete = alpha_out$n_complete,
      alpha = alpha_out$alpha,
      stringsAsFactors = FALSE
    )
  }))
}))

reliability_table <- reliability_table |>
  dplyr::mutate(
    construct = factor(construct, levels = c("TRUST", "MISTRUST", "CREDULITY", "SCLK11")),
    messzeitpunkt = factor(messzeitpunkt, levels = paste0("X", sprintf("%02d", 1:8)))
  ) |>
  dplyr::arrange(construct, messzeitpunkt)

knitr::kable(
  reliability_table |>
    dplyr::mutate(
      construct = dplyr::recode(
        as.character(construct),
        TRUST = "Trust",
        MISTRUST = "Mistrust",
        CREDULITY = "Credulity",
        SCLK11 = "SCL-K11"
      ),
      messzeitpunkt = sub("^X", "T", as.character(messzeitpunkt)),
      alpha = round(alpha, 3)
    ) |>
    dplyr::select(Skala = construct, Messzeitpunkt = messzeitpunkt, Items = n_items, n = n_complete, `Cronbachs α` = alpha),
  caption = "Tabelle A5. Cronbachs α der Zielskalen pro Messzeitpunkt."
)

# Korrelationen der Zielskalen am ersten Messzeitpunkt berechnen
baseline_vars <- c(
  "TRUST_score_X01",
  "MISTRUST_score_X01",
  "CREDULITY_score_X01",
  "SCLK11_score_X01"
)

baseline_dat <- dat_wide_filtered[, baseline_vars, drop = FALSE]
baseline_cor <- stats::cor(baseline_dat, use = "pairwise.complete.obs")

baseline_cor_table <- as.data.frame(round(baseline_cor, 3))
names(baseline_cor_table) <- sub("_score_X01$", "", names(baseline_cor_table))
baseline_cor_table <- cbind(
  Konstrukt = sub("_score_X01$", "", rownames(baseline_cor_table)),
  baseline_cor_table
)
rownames(baseline_cor_table) <- NULL

knitr::kable(
  baseline_cor_table |>
    dplyr::mutate(
      Konstrukt = dplyr::recode(
        Konstrukt,
        TRUST = "Trust",
        MISTRUST = "Mistrust",
        CREDULITY = "Credulity",
        SCLK11 = "SCL-K11"
      )
    ) |>
    dplyr::rename(
      Skala = Konstrukt,
      Trust = TRUST,
      Mistrust = MISTRUST,
      Credulity = CREDULITY,
      `SCL-K11` = SCLK11
    ),
  caption = "Tabelle A6. Pearson-Korrelationen der beobachteten Zielskalen am ersten Messzeitpunkt (T01)."
)

# Stabilitätskorrelationen benachbarter Messzeitpunkte berechnen
stability_correlations <- dplyr::bind_rows(lapply(names(target_scale_specs), function(construct) {
  dplyr::bind_rows(lapply(1:7, function(tp) {
    v1 <- paste0(construct, "_score_X", sprintf("%02d", tp))
    v2 <- paste0(construct, "_score_X", sprintf("%02d", tp + 1))
    x <- dat_wide_filtered[[v1]]
    y <- dat_wide_filtered[[v2]]
    pair_ok <- stats::complete.cases(x, y)

    data.frame(
      construct = construct,
      von = paste0("X", sprintf("%02d", tp)),
      nach = paste0("X", sprintf("%02d", tp + 1)),
      n = sum(pair_ok),
      r = stats::cor(x, y, use = "pairwise.complete.obs"),
      stringsAsFactors = FALSE
    )
  }))
}))

stability_correlations <- stability_correlations |>
  dplyr::mutate(
    construct = factor(construct, levels = c("TRUST", "MISTRUST", "CREDULITY", "SCLK11"))
  ) |>
  dplyr::arrange(construct, von)

knitr::kable(
  stability_correlations |>
    dplyr::mutate(
      construct = dplyr::recode(
        as.character(construct),
        TRUST = "Trust",
        MISTRUST = "Mistrust",
        CREDULITY = "Credulity",
        SCLK11 = "SCL-K11"
      ),
      von = sub("^X", "T", von),
      nach = sub("^X", "T", nach),
      r = round(r, 3)
    ) |>
    dplyr::select(Skala = construct, Von = von, Nach = nach, n, r),
  caption = "Tabelle A7. Korrelationen derselben Zielskala zwischen benachbarten Messzeitpunkten."
)
