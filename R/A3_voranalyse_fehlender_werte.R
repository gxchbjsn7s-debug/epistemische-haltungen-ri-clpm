# A3: Voranalyse fehlender Werte

# Arbeitsverzeichnis festlegen.
setwd(this.path::this.dir())

# Pakete, Speicherfunktionen und gemeinsame Einstellungen vorbereiten.
suppressWarnings(suppressPackageStartupMessages({
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(lavaan)
library(lavaan.mi)
library(moments)
}))

path_out <- function(...) file.path(getwd(), ...)

save_object <- function(x, file) {
  saveRDS(x, path_out(file))
  invisible(path_out(file))
}

read_object <- function(file) {
  readRDS(path_out(file))
}

to_num <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA
  x <- gsub(",", ".", x)
  suppressWarnings(as.numeric(x))
}



visible_checks <- TRUE
interactive_plots <- TRUE
save_plots <- FALSE

calculate_m_quadratic <- function(prop_cases_with_missing, multiplier = 200, digits = 2) {
  prop_rounded <- round(prop_cases_with_missing, digits)
  m_raw <- prop_rounded^2 * multiplier

  data.frame(
    prop_cases_with_missing = prop_cases_with_missing,
    prop_cases_with_missing_rounded = prop_rounded,
    multiplier = multiplier,
    m_raw = m_raw,
    m_final = ceiling(m_raw)
  )
}

show_plot <- function(plot, file = NULL, width = 9, height = 6) {
  if (isTRUE(interactive_plots)) print(plot)
  if (isTRUE(save_plots) && !is.null(file)) {
    ggplot2::ggsave(path_out(file), plot = plot, width = width, height = height)
  }
  invisible(plot)
}

etmcq_keep <- list(
  TRUST = c(1, 2, 12, 13, 18),
  MISTRUST = c(9, 14, 15),
  CREDULITY = c(7, 10, 16, 17)
)

# Aufbereitete Daten und Zielitemliste laden.
dat_wide_filtered <- read_object("dat_wide_filtered.rds")
item_cols_main <- read_object("item_cols_main.rds")

if (isTRUE(visible_checks)) print(dim(dat_wide_filtered))

admin_vars_present <- c("Alter", "Geschlecht")

if (isTRUE(visible_checks)) print(admin_vars_present)

# Zielitems für die Fehlwertanalysen prüfen.
main_item_cols <- item_cols_main

expected_main_items <- 184
if (length(main_item_cols) != expected_main_items) {
  stop(
    "Die Zahl der gefundenen Zielitems weicht vom erwarteten Wert ab: ",
    length(main_item_cols),
    " statt ",
    expected_main_items,
    ". Bitte A1-Mapping und item_cols_main prüfen.",
    call. = FALSE
  )
}

if (isTRUE(visible_checks)) print(length(main_item_cols))
if (isTRUE(visible_checks)) print(head(main_item_cols, 20))

# Beobachtungsmatrix der Zielitems bilden.
na_ind_items <- as.data.frame(
  as.matrix(!is.na(dat_wide_filtered[, main_item_cols, drop = FALSE])) + 0
)

if (isTRUE(visible_checks)) print(dim(na_ind_items))
if (isTRUE(visible_checks)) print(na_ind_items[1:5, 1:8])

# Umfang fehlender Zielitemwerte bestimmen und die Anzahl der Imputationen ableiten.
missing_overall <- 1 - mean(as.matrix(na_ind_items))
prop_complete_cases <- mean(rowSums(na_ind_items) == ncol(na_ind_items))
dat_wide_filtered$n_obs_main_items <- rowSums(na_ind_items)

item_missing_summary <- data.frame(
  n_main_items = length(main_item_cols),
  missing_overall = missing_overall,
  prop_complete_cases = prop_complete_cases,
  prop_cases_with_missing = 1 - prop_complete_cases,
  min_observed_items = min(dat_wide_filtered$n_obs_main_items),
  max_observed_items = max(dat_wide_filtered$n_obs_main_items)
)

m_rule <- calculate_m_quadratic(1 - prop_complete_cases)
m_final <- m_rule$m_final


if (isTRUE(visible_checks)) print(round(missing_overall * 100, 2))
if (isTRUE(visible_checks)) print(round(prop_complete_cases * 100, 2))
if (isTRUE(visible_checks)) print(m_rule)
if (isTRUE(visible_checks)) print(summary(dat_wide_filtered$n_obs_main_items))
if (isTRUE(visible_checks)) print(table(dat_wide_filtered$n_obs_main_items == 0))

# Skalenblöcke für alle Messzeitpunkte definieren.
test_list <- list()

for (tp in 1:8) {
  tp_tag <- sprintf("X%02d", tp)
  tp_num <- sprintf("%02d", tp)

  test_list[[paste0("TRUST_X", tp_num)]] <-
    paste(tp_tag, "ETMCQ", "TRUST", sprintf("%03d", etmcq_keep$TRUST), sep = ".")

  test_list[[paste0("MISTRUST_X", tp_num)]] <-
    paste(tp_tag, "ETMCQ", "MISTRUST", sprintf("%03d", etmcq_keep$MISTRUST), sep = ".")

  test_list[[paste0("CREDULITY_X", tp_num)]] <-
    paste(tp_tag, "ETMCQ", "CREDULITY", sprintf("%03d", etmcq_keep$CREDULITY), sep = ".")

  test_list[[paste0("SCLK11_X", tp_num)]] <-
    paste(tp_tag, "SCLK11", sprintf("%03d", 1:11), sep = ".")
}

test_block_summary <- data.frame(
  test = names(test_list),
  n_items = vapply(test_list, length, integer(1))
)


if (isTRUE(visible_checks)) print(length(test_list))
if (isTRUE(visible_checks)) print(vapply(test_list[1:8], length, integer(1)))

# Anteil beobachteter Items je Skalenblock berechnen.
na_ind_test_prop <- matrix(NA_real_, nrow = nrow(dat_wide_filtered), ncol = length(test_list))
colnames(na_ind_test_prop) <- names(test_list)

for (i in seq_along(test_list)) {
  cols_i <- test_list[[i]]
  na_ind_test_prop[, i] <- rowMeans(na_ind_items[, cols_i, drop = FALSE])
}

na_ind_test_prop <- as.data.frame(na_ind_test_prop)

if (isTRUE(visible_checks)) print(na_ind_test_prop[1:5, 1:8])

# Skalenblöcke mit unzureichender Itemabdeckung als fehlend kennzeichnen.
na_ind_test <- as.data.frame(ifelse(na_ind_test_prop < .50, 1, 0))

test_missing_summary <- data.frame(
  test = names(na_ind_test),
  missing_prop = colMeans(na_ind_test, na.rm = TRUE),
  observed_prop = 1 - colMeans(na_ind_test, na.rm = TRUE)
)


if (isTRUE(visible_checks)) print(table(unlist(na_ind_test), useNA = "ifany"))
if (isTRUE(visible_checks)) print(na_ind_test[1:5, 1:8])

# Muster fehlender Skalenblöcke darstellen.
test_order <- c()
for (tp in 1:8) {
  test_order <- c(
    test_order,
    paste0("TRUST_X", sprintf("%02d", tp)),
    paste0("MISTRUST_X", sprintf("%02d", tp)),
    paste0("CREDULITY_X", sprintf("%02d", tp)),
    paste0("SCLK11_X", sprintf("%02d", tp))
  )
}

na_ind_test_long <- na_ind_test[, test_order, drop = FALSE] |>
  dplyr::mutate(observation = dplyr::row_number()) |>
  tidyr::pivot_longer(cols = -observation, names_to = "variable", values_to = "value") |>
  dplyr::mutate(
    variable = factor(variable, levels = test_order),
    value = factor(value, levels = c(0, 1))
  )

p_missing_pattern <- ggplot2::ggplot(
  na_ind_test_long,
  ggplot2::aes(x = variable, y = observation, fill = value)
) +
  ggplot2::geom_raster() +
  ggplot2::scale_fill_manual(values = c("white", "red"), labels = c("Beobachtet", "Fehlend")) +
  ggplot2::labs(title = "Muster fehlender Werte", x = "Skalenblock", y = "Person", fill = NULL) +
  ggplot2::theme_minimal() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
    axis.text.y = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.3),
    legend.key = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.5)
  )

if (isTRUE(interactive_plots) || isTRUE(save_plots)) {
  show_plot(p_missing_pattern, "03_missing_data_pattern.png", width = 11, height = 7)
}

# Teilnahmeindikatoren für die Messzeitpunkte bilden.
wave_attendance <- matrix(NA_real_, nrow = nrow(dat_wide_filtered), ncol = 8)
colnames(wave_attendance) <- paste0("attended_X", sprintf("%02d", 1:8))

for (tp in 1:8) {
  tp_num <- sprintf("%02d", tp)
  wave_cols <- c(
    paste0("TRUST_X", tp_num),
    paste0("MISTRUST_X", tp_num),
    paste0("CREDULITY_X", tp_num),
    paste0("SCLK11_X", tp_num)
  )
  wave_attendance[, tp] <- ifelse(rowSums(na_ind_test[, wave_cols, drop = FALSE] == 0) > 0, 1, 0)
}

wave_attendance <- as.data.frame(wave_attendance)

if (isTRUE(visible_checks)) print(wave_attendance[1:10, ])
if (isTRUE(visible_checks)) print(colMeans(wave_attendance, na.rm = TRUE))

# Beginn eines dauerhaften Ausfalls im Beobachtungsfenster bestimmen.
dropout_fun <- function(att_vec) {
  for (tp in 1:8) {
    if (all(att_vec[tp:8] == 0)) return(tp)
  }
  9
}

dat_wide_filtered$t_dropout <- apply(wave_attendance, 1, dropout_fun)
dat_wide_filtered <- dplyr::bind_cols(dat_wide_filtered, wave_attendance)
dat_wide_filtered$miss_val <- 1 - rowMeans(na_ind_items)

dropout_summary <- dat_wide_filtered |>
  dplyr::count(t_dropout, name = "n") |>
  dplyr::mutate(prop = n / sum(n))

attendance_summary <- data.frame(
  wave = names(wave_attendance),
  attended_prop = colMeans(wave_attendance, na.rm = TRUE)
)


if (isTRUE(visible_checks)) print(table(dat_wide_filtered$t_dropout))
if (isTRUE(visible_checks)) print(round(mean(dat_wide_filtered$t_dropout != 9) * 100, 2))
if (isTRUE(visible_checks)) {
  print(dat_wide_filtered |>
    dplyr::select(dplyr::starts_with("attended_X"), t_dropout) |>
    dplyr::slice(1:10))
}

# Personenbezogene Fehlwertraten darstellen.
if (isTRUE(visible_checks)) print(summary(dat_wide_filtered$miss_val))

p_miss_val <- ggplot2::ggplot(dat_wide_filtered, ggplot2::aes(x = miss_val)) +
  ggplot2::geom_histogram(bins = 10, color = "white", fill = "#4C78A8") +
  ggplot2::scale_x_continuous(
    breaks = seq(0, 1, by = 0.1),
    labels = function(x) sprintf("%.1f", x)
  ) +
  ggplot2::theme_minimal() +
  ggplot2::labs(title = "Personenbezogene Fehlwertrate", x = "Anteil fehlender Werte", y = "n")

if (isTRUE(interactive_plots) || isTRUE(save_plots)) {
  show_plot(p_miss_val, "03_person_level_missingness_histogram.png", width = 8, height = 5)
}

# Hilfsfunktion zur Bildung der Skalenwerte definieren.
get_scale_mean <- function(df, tp, skala, subskala = NULL, items = NULL, min_items = 1L) {
  tp_tag <- sprintf("X%02d", tp)

  if (!is.null(items) && !is.null(subskala)) {
    cols <- paste(tp_tag, skala, subskala, sprintf("%03d", items), sep = ".")
  } else if (!is.null(subskala)) {
    cols <- grep(paste0("^", tp_tag, "\\.", skala, "\\.", subskala, "\\."), names(df), value = TRUE)
  } else {
    cols <- grep(paste0("^", tp_tag, "\\.", skala, "\\."), names(df), value = TRUE)
  }

  if (length(cols) == 0) {
    stop("Keine Itemspalten für die angeforderte Skala gefunden.", call. = FALSE)
  }

  item_df <- as.data.frame(lapply(df[, cols, drop = FALSE], to_num))
  n_observed <- rowSums(!is.na(item_df))
  out <- rowMeans(item_df, na.rm = TRUE)
  out[is.nan(out)] <- NA_real_
  out[n_observed < min_items] <- NA_real_
  out
}

aux_scales <- list(
  GAD2 = list(skala = "GAD2", subskala = NULL, items = NULL),
  PHQ2 = list(skala = "PHQ2", subskala = NULL, items = NULL),
  WAISR = list(skala = "WAISR", subskala = NULL, items = NULL)
)

# Zielskalen und potenzielle Hilfsskalen für die Voranalysen berechnen.
target_scales <- list(
  TRUST = list(skala = "ETMCQ", subskala = "TRUST", items = etmcq_keep$TRUST, min_items = 3L),
  MISTRUST = list(skala = "ETMCQ", subskala = "MISTRUST", items = etmcq_keep$MISTRUST, min_items = 2L),
  CREDULITY = list(skala = "ETMCQ", subskala = "CREDULITY", items = etmcq_keep$CREDULITY, min_items = 2L),
  SCLK11 = list(skala = "SCLK11", subskala = NULL, items = 1:11, min_items = 6L)
)

for (tp in 1:8) {
  tp_num <- sprintf("%02d", tp)

  for (sname in names(aux_scales)) {
    dat_wide_filtered[[paste0(sname, "_score_X", tp_num)]] <- get_scale_mean(
      dat_wide_filtered,
      tp = tp,
      skala = aux_scales[[sname]]$skala,
      subskala = aux_scales[[sname]]$subskala,
      items = aux_scales[[sname]]$items
    )
  }

  for (sname in names(target_scales)) {
    dat_wide_filtered[[paste0(sname, "_score_X", tp_num)]] <- get_scale_mean(
      dat_wide_filtered,
      tp = tp,
      skala = target_scales[[sname]]$skala,
      subskala = target_scales[[sname]]$subskala,
      items = target_scales[[sname]]$items,
      min_items = target_scales[[sname]]$min_items
    )
  }
}

if (isTRUE(visible_checks)) print(grep("_score_X0", names(dat_wide_filtered), value = TRUE)[1:20])

# Vorliegen und deskriptive Kennwerte der Zielskalen prüfen.
scale_check_vars <- c(
  paste0("TRUST_score_X", sprintf("%02d", 1:8)),
  paste0("MISTRUST_score_X", sprintf("%02d", 1:8)),
  paste0("CREDULITY_score_X", sprintf("%02d", 1:8)),
  paste0("SCLK11_score_X", sprintf("%02d", 1:8))
)

if (isTRUE(visible_checks)) print(scale_check_vars)
if (isTRUE(visible_checks)) print(summary(dat_wide_filtered[, scale_check_vars, drop = FALSE]))

# Hilfsfunktionen für Verteilungskennwerte auf Skalenebene definieren.
count_iqr_outliers <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 4) return(NA_integer_)
  q1 <- stats::quantile(x, .25, na.rm = TRUE)
  q3 <- stats::quantile(x, .75, na.rm = TRUE)
  iqr <- q3 - q1
  sum(x < q1 - 1.5 * iqr | x > q3 + 1.5 * iqr, na.rm = TRUE)
}

get_iqr_bounds <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 4) return(c(lower = NA_real_, upper = NA_real_))
  q1 <- stats::quantile(x, .25, na.rm = TRUE)
  q3 <- stats::quantile(x, .75, na.rm = TRUE)
  iqr <- q3 - q1
  c(lower = q1 - 1.5 * iqr, upper = q3 + 1.5 * iqr)
}

safe_skew <- function(x) {
  x <- to_num(x)
  x <- x[!is.na(x)]
  if (length(x) < 3 || stats::sd(x) == 0) return(NA_real_)
  moments::skewness(x)
}

safe_excess_kurtosis <- function(x) {
  x <- to_num(x)
  x <- x[!is.na(x)]
  if (length(x) < 4 || stats::sd(x) == 0) return(NA_real_)
  moments::kurtosis(x) - 3
}

# Wertebereiche und Verteilungskennwerte der Zielskalen berechnen.
scale_distribution_check <- data.frame(
  variable = scale_check_vars,
  n_obs = vapply(scale_check_vars, function(v) sum(!is.na(dat_wide_filtered[[v]])), integer(1)),
  mean = vapply(scale_check_vars, function(v) mean(dat_wide_filtered[[v]], na.rm = TRUE), numeric(1)),
  sd = vapply(scale_check_vars, function(v) stats::sd(dat_wide_filtered[[v]], na.rm = TRUE), numeric(1)),
  min = vapply(scale_check_vars, function(v) min(dat_wide_filtered[[v]], na.rm = TRUE), numeric(1)),
  max = vapply(scale_check_vars, function(v) max(dat_wide_filtered[[v]], na.rm = TRUE), numeric(1)),
  skewness = vapply(scale_check_vars, function(v) safe_skew(dat_wide_filtered[[v]]), numeric(1)),
  excess_kurtosis = vapply(scale_check_vars, function(v) safe_excess_kurtosis(dat_wide_filtered[[v]]), numeric(1)),
  iqr_outlier_n = vapply(scale_check_vars, function(v) count_iqr_outliers(dat_wide_filtered[[v]]), integer(1))
)

iqr_bounds <- as.data.frame(t(vapply(
  scale_check_vars,
  function(v) get_iqr_bounds(dat_wide_filtered[[v]]),
  c(lower = 0, upper = 0)
)))

scale_distribution_check <- dplyr::bind_cols(scale_distribution_check, iqr_bounds)
scale_distribution_check <- scale_distribution_check |>
  dplyr::mutate(
    severe_skew_flag = abs(skewness) > 3,
    problematic_excess_kurtosis_flag = abs(excess_kurtosis) > 10
  )

# Skalenbezogene Verteilungskennwerte ausgeben.
if (isTRUE(visible_checks)) {
  print(scale_distribution_check |>
    dplyr::arrange(dplyr::desc(iqr_outlier_n)))
}

if (isTRUE(visible_checks)) print(round(scale_distribution_check$skewness, 2))
if (isTRUE(visible_checks)) print(round(scale_distribution_check$excess_kurtosis, 2))

# Zulässige Wertebereiche der Zielitems festlegen.
get_item_type <- function(x) {
  dplyr::case_when(
    grepl("^X\\d{2}\\.ETMCQ\\.", x) ~ "ETMCQ",
    grepl("^X\\d{2}\\.SCLK11\\.", x) ~ "SCLK11",
    TRUE ~ NA_character_
  )
}

get_item_min <- function(type) {
  dplyr::case_when(type == "ETMCQ" ~ 1, type == "SCLK11" ~ 0, TRUE ~ NA_real_)
}

get_item_max <- function(type) {
  dplyr::case_when(type == "ETMCQ" ~ 7, type == "SCLK11" ~ 4, TRUE ~ NA_real_)
}

# Hilfsfunktionen für robuste Itemkennwerte definieren.
safe_min <- function(x) {
  x <- to_num(x)
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  min(x)
}

safe_max <- function(x) {
  x <- to_num(x)
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  max(x)
}

safe_mean <- function(x) {
  x <- to_num(x)
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x)
}

safe_sd <- function(x) {
  x <- to_num(x)
  x <- x[!is.na(x)]
  if (length(x) < 2) return(NA_real_)
  stats::sd(x)
}

prop_at_value <- function(x, value) {
  x <- to_num(x)
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x == value)
}

quiet_cor <- function(x, ...) {
  withCallingHandlers(
    stats::cor(x, ...),
    warning = function(w) {
      if (grepl("standard deviation is zero", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# Wertebereiche und Verteilungskennwerte der Zielitems berechnen.
item_distribution_check <- data.frame(
  variable = main_item_cols,
  item_type = get_item_type(main_item_cols)
) |>
  dplyr::mutate(
    valid_min = get_item_min(item_type),
    valid_max = get_item_max(item_type),
    min = vapply(variable, function(v) safe_min(dat_wide_filtered[[v]]), numeric(1)),
    max = vapply(variable, function(v) safe_max(dat_wide_filtered[[v]]), numeric(1)),
    mean = vapply(variable, function(v) safe_mean(dat_wide_filtered[[v]]), numeric(1)),
    sd = vapply(variable, function(v) safe_sd(dat_wide_filtered[[v]]), numeric(1)),
    skewness = vapply(variable, function(v) safe_skew(dat_wide_filtered[[v]]), numeric(1)),
    prop_floor = vapply(seq_along(variable), function(i) {
      prop_at_value(dat_wide_filtered[[variable[i]]], valid_min[i])
    }, numeric(1)),
    prop_ceiling = vapply(seq_along(variable), function(i) {
      prop_at_value(dat_wide_filtered[[variable[i]]], valid_max[i])
    }, numeric(1)),
    n_below_range = vapply(seq_along(variable), function(i) {
      sum(to_num(dat_wide_filtered[[variable[i]]]) < valid_min[i], na.rm = TRUE)
    }, integer(1)),
    n_above_range = vapply(seq_along(variable), function(i) {
      sum(to_num(dat_wide_filtered[[variable[i]]]) > valid_max[i], na.rm = TRUE)
    }, integer(1)),
    range_problem = (n_below_range + n_above_range) > 0,
    floor_flag = prop_floor >= .50,
    ceiling_flag = prop_ceiling >= .50,
    low_var_flag = sd < .50,
    skew_flag = abs(skewness) > 2
  )

item_distribution_flags <- item_distribution_check |>
  dplyr::filter(range_problem | floor_flag | ceiling_flag | low_var_flag | skew_flag) |>
  dplyr::arrange(
    dplyr::desc(range_problem),
    dplyr::desc(floor_flag | ceiling_flag),
    sd,
    dplyr::desc(abs(skewness))
  )

# Auffällige Itemkennwerte ausgeben.
if (isTRUE(visible_checks)) print(dim(item_distribution_check))
if (isTRUE(visible_checks)) {
  print(item_distribution_check |>
    dplyr::filter(range_problem) |>
    dplyr::select(variable, min, max, n_below_range, n_above_range))
}
if (isTRUE(visible_checks)) {
  print(item_distribution_check |>
    dplyr::filter(floor_flag | ceiling_flag) |>
    dplyr::select(variable, prop_floor, prop_ceiling, mean, sd) |>
    dplyr::arrange(dplyr::desc(prop_floor), dplyr::desc(prop_ceiling)))
}
if (isTRUE(visible_checks)) {
  print(item_distribution_check |>
    dplyr::filter(low_var_flag) |>
    dplyr::select(variable, mean, sd, prop_floor, prop_ceiling) |>
    dplyr::arrange(sd))
}
if (isTRUE(visible_checks)) {
  print(item_distribution_check |>
    dplyr::filter(skew_flag) |>
    dplyr::select(variable, skewness, prop_floor, prop_ceiling, mean, sd) |>
    dplyr::arrange(dplyr::desc(abs(skewness))))
}
if (isTRUE(visible_checks)) print(item_distribution_flags)

# Variablensets für Zielitems, Zielskalen und potenzielle Hilfsskalen bilden.
target_item_vars <- main_item_cols
aux_score_vars <- c(
  paste0("GAD2_score_X", sprintf("%02d", 1:8)),
  paste0("PHQ2_score_X", sprintf("%02d", 1:8)),
  paste0("WAISR_score_X", sprintf("%02d", 1:8))
)
target_score_vars <- scale_check_vars

if (isTRUE(visible_checks)) {
  print(data.frame(
    target_item_vars = length(target_item_vars),
    aux_score_vars = length(aux_score_vars),
    target_score_vars = length(target_score_vars)
  ))
}

# Zusammenhänge von Fehlwertrate und Dropout-Zeitpunkt mit Ziel- und Hilfsskalen prüfen.
cor_vars_aux <- c("miss_val", "t_dropout", target_score_vars, aux_score_vars)
cor_dat_aux <- as.data.frame(lapply(dat_wide_filtered[, cor_vars_aux, drop = FALSE], to_num))

keep_aux <- vapply(cor_dat_aux, function(x) {
  x <- x[!is.na(x)]
  length(x) > 1 && stats::sd(x) > 0
}, logical(1))

cor_dat_aux <- cor_dat_aux[, keep_aux, drop = FALSE]
aux_score_vars_cor <- intersect(aux_score_vars, names(cor_dat_aux))
cor_matrix_aux <- quiet_cor(cor_dat_aux, use = "pairwise.complete.obs")

cor_aux_long <- as.data.frame(as.table(cor_matrix_aux))
names(cor_aux_long) <- c("var1", "var2", "r")
cor_aux_long <- cor_aux_long |>
  dplyr::filter(var1 %in% c("miss_val", "t_dropout", target_score_vars), var2 %in% aux_score_vars_cor) |>
  dplyr::mutate(abs_r = abs(r)) |>
  dplyr::arrange(var1, dplyr::desc(abs_r))

cor_aux_missing_dropout <- cor_aux_long |>
  dplyr::filter(var1 %in% c("miss_val", "t_dropout")) |>
  dplyr::arrange(var1, dplyr::desc(abs_r))

if (isTRUE(visible_checks)) print(cor_aux_missing_dropout)

if (isTRUE(interactive_plots) || isTRUE(save_plots)) {
  plot_vars_rows <- c("miss_val", "t_dropout", target_score_vars)
  plot_vars_rows <- plot_vars_rows[plot_vars_rows %in% rownames(cor_matrix_aux)]
  cor_matrix_plot <- t(cor_matrix_aux[plot_vars_rows, colnames(cor_matrix_aux), drop = FALSE])

  make_group_axis_labels <- function(vars) {
    base <- gsub("_score_X\\d{2}$", "", vars)
    has_wave <- grepl("_score_X\\d{2}$", vars)
    wave <- rep(NA_character_, length(vars))
    wave[has_wave] <- sub(".*(X\\d{2})$", "\\1", vars[has_wave])
    out <- vars

    repeated <- unique(base[has_wave])
    for (b in repeated) {
      idx <- which(base == b & !is.na(wave))
      label_idx <- idx[ceiling(length(idx) / 2)]
      out[idx] <- ""
      display_names <- c(
        TRUST = "Trust",
        MISTRUST = "Mistrust",
        CREDULITY = "Credulity",
        SCLK11 = "SCL-K11",
        GAD2 = "GAD-2",
        PHQ2 = "PHQ-2",
        WAISR = "WAI-SR"
      )
      base_key <- toupper(gsub("[^A-Za-z0-9]", "", b))
      base_label <- if (base_key %in% names(display_names)) unname(display_names[base_key]) else b
      wave_labels <- sub("^X", "T", wave[idx])
      out[label_idx] <- paste0(base_label, " ", min(wave_labels), "-", max(wave_labels))
    }

    out
  }

  cor_heatmap <- as.data.frame(as.table(cor_matrix_plot))
  names(cor_heatmap) <- c("auxiliary", "missingness_or_score", "r")

  y_vars_plot <- c(rownames(cor_matrix_plot)[1], "spacer_missing_dropout", rownames(cor_matrix_plot)[-1])
  cor_heatmap <- dplyr::bind_rows(
    cor_heatmap,
    data.frame(
      auxiliary = "spacer_missing_dropout",
      missingness_or_score = colnames(cor_matrix_plot),
      r = NA_real_
    )
  )

  cor_heatmap$auxiliary <- factor(cor_heatmap$auxiliary, levels = rev(y_vars_plot))
  cor_heatmap$missingness_or_score <- factor(
    cor_heatmap$missingness_or_score,
    levels = colnames(cor_matrix_plot)
  )

  axis_x_labels <- make_group_axis_labels(colnames(cor_matrix_plot))
  axis_x_labels[axis_x_labels == "miss_val"] <- "Fehlwertrate"
  axis_x_labels[axis_x_labels == "t_dropout"] <- "Dropout-Zeitpunkt"
  axis_y_labels <- rev(make_group_axis_labels(y_vars_plot))
  axis_y_labels[axis_y_labels == "miss_val"] <- "Fehlwertrate"
  axis_y_labels[axis_y_labels == "t_dropout"] <- "Dropout-Zeitpunkt"
  axis_y_labels[axis_y_labels == "spacer_missing_dropout"] <- ""

  p_cor_aux <- ggplot2::ggplot(
    cor_heatmap,
    ggplot2::aes(x = missingness_or_score, y = auxiliary, fill = r)
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(-1, 1),
      na.value = "white",
      name = "r"
    ) +
    ggplot2::scale_x_discrete(labels = axis_x_labels) +
    ggplot2::scale_y_discrete(labels = axis_y_labels) +
    ggplot2::labs(
      title = "Korrelationen mit Fehlwerten, Dropout und Skalen",
      x = NULL,
      y = NULL
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = 9, angle = 45, hjust = 1),
      axis.text.y = ggplot2::element_text(size = 8),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = 14, face = "bold")
    )

  show_plot(p_cor_aux, "03_missingness_auxiliary_correlations.png", width = 13, height = 10)
}

# Multivariate Kollinearität der Skalenwerte prüfen.
get_vif_table <- function(df) {
  vars <- names(df)
  dplyr::bind_rows(lapply(vars, function(v) {
    preds <- setdiff(vars, v)
    if (length(preds) == 0) {
      return(data.frame(variable = v, R2 = NA_real_, tolerance = NA_real_, VIF = NA_real_))
    }

    fit <- stats::lm(stats::reformulate(preds, response = v), data = df)
    r2 <- summary(fit)$r.squared
    data.frame(variable = v, R2 = r2, tolerance = 1 - r2, VIF = 1 / (1 - r2))
  }))
}

collinearity_vars <- c(target_score_vars, aux_score_vars)
collinearity_vars <- collinearity_vars[collinearity_vars %in% names(cor_dat_aux)]
collinearity_dat <- cor_dat_aux[, collinearity_vars, drop = FALSE]
collinearity_dat <- collinearity_dat[stats::complete.cases(collinearity_dat), , drop = FALSE]

if (nrow(collinearity_dat) > 1 && ncol(collinearity_dat) > 1) {
  vif_table <- get_vif_table(collinearity_dat) |>
    dplyr::mutate(kline_flag = R2 > .90 | tolerance < .10 | VIF > 10)
} else {
  vif_table <- data.frame(variable = collinearity_vars, R2 = NA_real_, tolerance = NA_real_, VIF = NA_real_, kline_flag = NA)
}


if (isTRUE(visible_checks)) print(vif_table |> dplyr::arrange(dplyr::desc(VIF)))
if (isTRUE(visible_checks)) print(summary(vif_table$VIF))
if (isTRUE(visible_checks)) print(summary(vif_table$tolerance))
if (isTRUE(visible_checks)) print(vif_table |> dplyr::filter(kline_flag))

# Zusammenhänge zwischen Zielitems und potenziellen Hilfsskalen prüfen.
cor_vars_item_aux <- c(target_item_vars, aux_score_vars)
cor_dat_item_aux <- as.data.frame(lapply(dat_wide_filtered[, cor_vars_item_aux, drop = FALSE], to_num))

keep_item_aux <- vapply(cor_dat_item_aux, function(x) {
  x <- x[!is.na(x)]
  length(x) > 1 && stats::sd(x) > 0
}, logical(1))

cor_dat_item_aux <- cor_dat_item_aux[, keep_item_aux, drop = FALSE]
target_item_vars_cor <- intersect(target_item_vars, names(cor_dat_item_aux))
aux_score_vars_cor <- intersect(aux_score_vars, names(cor_dat_item_aux))

cor_matrix_item_aux <- quiet_cor(cor_dat_item_aux, use = "pairwise.complete.obs")
cor_matrix_item_aux_sel <- cor_matrix_item_aux[target_item_vars_cor, aux_score_vars_cor, drop = FALSE]

item_aux_long <- as.data.frame(as.table(cor_matrix_item_aux_sel))
names(item_aux_long) <- c("target_item", "aux_score", "r")
item_aux_long <- item_aux_long |>
  dplyr::mutate(
    abs_r = abs(r),
    aux_base = sub("_X\\d+$", "", aux_score)
  ) |>
  dplyr::arrange(dplyr::desc(abs_r))

item_aux_threshold <- item_aux_long |>
  dplyr::filter(abs_r >= .50)

aux_above_threshold_collapsed <- item_aux_threshold |>
  dplyr::distinct(aux_base) |>
  dplyr::pull(aux_base)

aux_from_missingness <- aux_score_vars_cor[
  apply(
    abs(cor_matrix_aux[c("miss_val", "t_dropout"), aux_score_vars_cor, drop = FALSE]),
    2,
    max,
    na.rm = TRUE
  ) >= .10
]


if (isTRUE(visible_checks)) print(head(item_aux_long, 250))
if (isTRUE(visible_checks)) print(aux_above_threshold_collapsed)
if (isTRUE(visible_checks)) print(aux_from_missingness)

# Hilfsfunktion zur Zuordnung des Vorliegens eines Skalenwerts bei der Folgemessung definieren.
make_next_missing_df <- function(df, score_prefix) {
  dplyr::bind_rows(lapply(1:7, function(tp) {
    current_var <- paste0(score_prefix, "_score_X", sprintf("%02d", tp))
    next_var <- paste0(score_prefix, "_score_X", sprintf("%02d", tp + 1))

    data.frame(
      Subject = df$Subject,
      time = paste0("X", sprintf("%02d", tp)),
      score = df[[current_var]],
      source = ifelse(is.na(df[[next_var]]), "miss_next", "nomiss_next")
    )
  })) |>
    dplyr::filter(!is.na(score))
}

# Aktuelle Skalenwerte nach dem Vorliegen des jeweiligen Skalenwerts bei der Folgemessung zusammenfassen.
next_missing_summary <- dplyr::bind_rows(lapply(
  c("SCLK11", "TRUST", "MISTRUST", "CREDULITY"),
  function(prefix) {
    make_next_missing_df(dat_wide_filtered, prefix) |>
      dplyr::group_by(construct = prefix, time, source) |>
      dplyr::summarise(
        n = dplyr::n(),
        mean = mean(score, na.rm = TRUE),
        sd = stats::sd(score, na.rm = TRUE),
        .groups = "drop"
      )
  }
))

next_missing_differences <- next_missing_summary |>
  dplyr::select(construct, time, source, mean) |>
  tidyr::pivot_wider(names_from = source, values_from = mean) |>
  dplyr::mutate(diff_missing_minus_present = miss_next - nomiss_next)

scl_next_difference_range <- next_missing_differences |>
  dplyr::filter(construct == "SCLK11") |>
  dplyr::pull(diff_missing_minus_present) |>
  range(na.rm = TRUE)


if (isTRUE(visible_checks)) print(next_missing_summary)

# Verteilungen aktueller Skalenwerte nach dem Vorliegen des jeweiligen Skalenwerts bei der Folgemessung darstellen.
for (prefix in c("SCLK11", "TRUST", "MISTRUST", "CREDULITY")) {
  combined_next_long <- make_next_missing_df(dat_wide_filtered, prefix)

  p_next <- ggplot2::ggplot(
    combined_next_long,
    ggplot2::aes(x = time, y = score, fill = source)
  ) +
    ggplot2::geom_boxplot() +
    ggplot2::theme_minimal() +
    ggplot2::scale_fill_discrete(
      breaks = c("miss_next", "nomiss_next"),
      labels = c("Skalenwert bei Folgemessung fehlt", "Skalenwert bei Folgemessung vorhanden")
    ) +
    ggplot2::labs(
      x = "Messzeitpunkt",
      y = "Skalenwert",
      fill = "Vorliegen des Skalenwerts bei der Folgemessung",
      title = prefix
    )

  if (isTRUE(interactive_plots) || isTRUE(save_plots)) {
    show_plot(
      p_next,
      paste0("03_next_wave_missingness_", tolower(prefix), ".png"),
      width = 8,
      height = 5
    )
  }
}

# Hilfsfunktionen für Auswertungen nach Dropout-Gruppen definieren.
make_dropout_means <- function(df, score_prefix) {
  score_vars <- paste0(score_prefix, "_score_X", sprintf("%02d", 1:8))

  df |>
    dplyr::group_by(t_dropout) |>
    dplyr::summarise(
      dplyr::across(dplyr::all_of(score_vars), ~ mean(.x, na.rm = TRUE)),
      n = dplyr::n(),
      .groups = "drop"
    )
}

make_dropout_aov <- function(df, score_prefix) {
  score_vars <- paste0(score_prefix, "_score_X", sprintf("%02d", 1:8))
  y <- rowMeans(df[, score_vars, drop = FALSE], na.rm = TRUE)
  y[is.nan(y)] <- NA_real_
  aov_df <- data.frame(y = y, t_dropout = as.factor(df$t_dropout))
  aov_df <- aov_df[stats::complete.cases(aov_df), , drop = FALSE]
  if (nrow(aov_df) == 0) return(data.frame(construct = score_prefix, df = NA, F_value = NA, p_value = NA))
  tab <- summary(stats::aov(y ~ t_dropout, data = aov_df))[[1]]
  data.frame(
    construct = score_prefix,
    df = tab[["Df"]][1],
    F_value = tab[["F value"]][1],
    p_value = tab[["Pr(>F)"]][1]
  )
}

# Zielskalenwerte nach Dropout-Gruppen zusammenfassen und deskriptive F-Tests berechnen.
dropout_means <- dplyr::bind_rows(lapply(
  c("SCLK11", "TRUST", "MISTRUST", "CREDULITY"),
  function(prefix) make_dropout_means(dat_wide_filtered, prefix) |>
    dplyr::mutate(construct = prefix, .before = 1)
))

dropout_aov <- dplyr::bind_rows(lapply(c("SCLK11", "TRUST", "MISTRUST", "CREDULITY"), function(prefix) {
  make_dropout_aov(dat_wide_filtered, prefix)
}))


if (isTRUE(visible_checks)) print(dropout_means)
if (isTRUE(visible_checks)) print(dropout_aov)

# Mittlere Verläufe der Zielskalen nach Dropout-Gruppen darstellen.
make_dropout_plot <- function(means_df, score_prefix, title_text, y_limits = NULL) {
  score_vars <- paste0(score_prefix, "_score_X", sprintf("%02d", 1:8))

  means_long <- means_df |>
    tidyr::pivot_longer(cols = dplyr::all_of(score_vars), names_to = "time", values_to = "mean") |>
    dplyr::filter(!is.na(mean)) |>
    dplyr::mutate(
      t_dropout = as.factor(t_dropout),
      time = paste0("X", gsub(paste0("^", score_prefix, "_score_X"), "", time))
    )

  lab_vals <- paste0(means_df$t_dropout, " (n = ", means_df$n, ")")

  p <- ggplot2::ggplot(
    means_long,
    ggplot2::aes(x = time, y = mean, color = t_dropout, group = t_dropout)
  ) +
    ggplot2::geom_point() +
    ggplot2::geom_line() +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = title_text,
      x = "Messzeitpunkt",
      y = "Mittelwert",
      color = "Dropout-Zeitpunkt"
    ) +
    ggplot2::scale_color_discrete(labels = lab_vals)

  if (!is.null(y_limits)) {
    p <- p + ggplot2::ylim(y_limits[1], y_limits[2])
  }

  p
}

for (prefix in c("SCLK11", "TRUST", "MISTRUST", "CREDULITY")) {
  means_prefix <- make_dropout_means(dat_wide_filtered, prefix)
  y_limits <- if (prefix == "SCLK11") c(0, 4) else c(1, 7)
  p_dropout <- make_dropout_plot(means_prefix, prefix, prefix, y_limits = y_limits)

  if (isTRUE(interactive_plots) || isTRUE(save_plots)) {
    show_plot(
      p_dropout,
      paste0("03_dropout_trajectories_", tolower(prefix), ".png"),
      width = 8,
      height = 5
    )
  }
}

# Für die multiple Imputation benötigte Objekte speichern.
save_object(dat_wide_filtered, "dat_wide_filtered_mi_prep.rds")
save_object(main_item_cols, "main_item_cols_mi.rds")
save_object(target_score_vars, "target_score_vars.rds")
save_object(item_missing_summary, "item_missing_summary.rds")
save_object(m_rule, "m_rule_quadratic.rds")
