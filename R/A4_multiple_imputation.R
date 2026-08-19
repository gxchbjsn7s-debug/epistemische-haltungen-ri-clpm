# Arbeitsumgebung
setwd(this.path::this.dir())


# Pakete und Imputationseinstellungen
suppressWarnings(suppressPackageStartupMessages({
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(readxl)
library(ggplot2)
library(mice)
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

scalar_or_na <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA)
  x[[1]]
}

visible_checks <- TRUE
verbose_mice_checks <- FALSE
rerun_imputation <- TRUE

maxit_final <- 100
parallelseed <- 2024

etmcq_keep <- list(
  TRUST = c(1, 2, 12, 13, 18),
  MISTRUST = c(9, 14, 15),
  CREDULITY = c(7, 10, 16, 17)
)


# Vorbereitete Datenobjekte und die festgelegte Anzahl imputierter Datensätze werden geladen.
dat_wide_filtered <- read_object("dat_wide_filtered_mi_prep.rds")
main_item_cols <- read_object("main_item_cols_mi.rds")
target_score_vars <- read_object("target_score_vars.rds")
m_rule <- read_object("m_rule_quadratic.rds")
m_final <- m_rule$m_final

if (isTRUE(visible_checks)) print(m_rule)


# Die Variablengruppen für das Imputationsmodell werden festgelegt.
mi_target_items <- main_item_cols
mi_target_scores <- target_score_vars

mi_aux_scores_core <- c(
  paste0("WAISR_score_X", sprintf("%02d", 1:8)),
  paste0("GAD2_score_X", sprintf("%02d", 1:8)),
  paste0("PHQ2_score_X", sprintf("%02d", 1:8))
)
mi_aux_scores <- mi_aux_scores_core
mi_missing_vars <- c("t_dropout", "miss_val")
mi_static_vars <- c("Subject", "Station", "Group")

if (isTRUE(visible_checks)) {
  print(data.frame(
    target_items = length(mi_target_items),
    target_scores = length(mi_target_scores),
    auxiliary_scores = length(mi_aux_scores),
    missingness_helpers = length(mi_missing_vars),
    static_variables = length(mi_static_vars)
  ))
}


# Der Imputationsdatensatz wird im breiten Datenformat erstellt.
# Zielskalenwerte werden während der Imputation passiv aus den zugehörigen Items berechnet.
dat_wide_mi <- dat_wide_filtered |>
  dplyr::select(dplyr::all_of(c(
    mi_static_vars,
    mi_missing_vars,
    mi_target_items,
    mi_target_scores,
    mi_aux_scores
  )))

dat_wide_mi$Subject <- as.character(dat_wide_mi$Subject)
dat_wide_mi$Station <- as.factor(dat_wide_mi$Station)
dat_wide_mi$Group <- as.factor(dat_wide_mi$Group)

num_vars_mi <- setdiff(names(dat_wide_mi), c("Subject", "Station", "Group"))
dat_wide_mi[num_vars_mi] <- lapply(dat_wide_mi[num_vars_mi], to_num)

dat_wide_mi[mi_target_scores] <- NA_real_

mi_n_miss <- vapply(dat_wide_mi, function(x) sum(is.na(x)), integer(1))
mi_n_unique <- vapply(dat_wide_mi, function(x) length(unique(stats::na.omit(x))), integer(1))

mi_variable_summary <- data.frame(
  variable = names(dat_wide_mi),
  n_missing = mi_n_miss,
  n_unique_observed = mi_n_unique
)


# Der vorbereitete Imputationsdatensatz wird auf fehlende Werte und ausreichende Wertevariation geprüft.
if (isTRUE(visible_checks)) print(dim(dat_wide_mi))
if (isTRUE(visible_checks)) print(head(names(dat_wide_mi), 40))
if (isTRUE(visible_checks)) print(sort(mi_n_miss, decreasing = TRUE)[1:20])
if (isTRUE(visible_checks)) print(sort(mi_n_unique)[1:20])
if (isTRUE(visible_checks)) print(summary(mi_n_miss[mi_target_items]))
if (isTRUE(visible_checks)) print(summary(mi_n_unique[mi_target_items]))


# Zielitems und Hilfsskalenwerte werden mit Predictive Mean Matching imputiert.
# Zielskalenwerte werden passiv aus den jeweils zugehörigen Items berechnet.
method_vec <- mice::make.method(dat_wide_mi)

method_vec["Subject"] <- ""
method_vec["Station"] <- ""
method_vec["Group"] <- ""
method_vec["t_dropout"] <- ""
method_vec["miss_val"] <- ""

method_vec[mi_target_items] <- "pmm"
method_vec[mi_aux_scores] <- "pmm"

for (tp in 1:8) {
  tp_tag <- sprintf("X%02d", tp)
  tp_num <- sprintf("%02d", tp)

  trust_items <- paste(tp_tag, "ETMCQ", "TRUST", sprintf("%03d", etmcq_keep$TRUST), sep = ".")
  mistrust_items <- paste(tp_tag, "ETMCQ", "MISTRUST", sprintf("%03d", etmcq_keep$MISTRUST), sep = ".")
  credulity_items <- paste(tp_tag, "ETMCQ", "CREDULITY", sprintf("%03d", etmcq_keep$CREDULITY), sep = ".")
  sclk11_items <- paste(tp_tag, "SCLK11", sprintf("%03d", 1:11), sep = ".")

  trust_score <- paste0("TRUST_score_X", tp_num)
  mistrust_score <- paste0("MISTRUST_score_X", tp_num)
  credulity_score <- paste0("CREDULITY_score_X", tp_num)
  sclk11_score <- paste0("SCLK11_score_X", tp_num)

  method_vec[trust_score] <- paste0("~I((", paste(trust_items, collapse = " + "), ")/5)")
  method_vec[mistrust_score] <- paste0("~I((", paste(mistrust_items, collapse = " + "), ")/3)")
  method_vec[credulity_score] <- paste0("~I((", paste(credulity_items, collapse = " + "), ")/4)")
  method_vec[sclk11_score] <- paste0("~I((", paste(sclk11_items, collapse = " + "), ")/11)")
}


# Die Zuordnung der Imputationsmethoden wird geprüft.
method_type <- ifelse(
  method_vec == "",
  "not_imputed",
  ifelse(method_vec == "pmm", "pmm", ifelse(grepl("^~", method_vec), "passive", "other"))
)

if (isTRUE(visible_checks)) print(table(method_type))
if (isTRUE(visible_checks) && isTRUE(verbose_mice_checks)) print(table(method_vec))
if (isTRUE(visible_checks)) {
  print(method_vec[c(
    mi_target_items[1:5],
    mi_target_scores[1:5],
    mi_aux_scores[1:min(5, length(mi_aux_scores))]
  )])
}


# Die Prädiktormatrix wird zunächst leer angelegt.
pred_mat <- matrix(0, nrow = ncol(dat_wide_mi), ncol = ncol(dat_wide_mi))
rownames(pred_mat) <- names(dat_wide_mi)
colnames(pred_mat) <- names(dat_wide_mi)

if (isTRUE(visible_checks)) print(dim(pred_mat))


# Hilfsfunktionen ordnen Variablen Messzeitpunkten, Konstrukten und Itemnummern zu.
get_wave <- function(x) stringr::str_extract(x, "X\\d{2}")

get_construct <- function(x) {
  dplyr::case_when(
    grepl("^X\\d{2}\\.ETMCQ\\.TRUST\\.", x) ~ "TRUST",
    grepl("^X\\d{2}\\.ETMCQ\\.MISTRUST\\.", x) ~ "MISTRUST",
    grepl("^X\\d{2}\\.ETMCQ\\.CREDULITY\\.", x) ~ "CREDULITY",
    grepl("^X\\d{2}\\.SCLK11\\.", x) ~ "SCLK11",
    grepl("^TRUST_score_X\\d{2}$", x) ~ "TRUST",
    grepl("^MISTRUST_score_X\\d{2}$", x) ~ "MISTRUST",
    grepl("^CREDULITY_score_X\\d{2}$", x) ~ "CREDULITY",
    grepl("^SCLK11_score_X\\d{2}$", x) ~ "SCLK11",
    grepl("^WAISR_score_X\\d{2}$", x) ~ "WAISR",
    grepl("^GAD2_score_X\\d{2}$", x) ~ "GAD2",
    grepl("^PHQ2_score_X\\d{2}$", x) ~ "PHQ2",
    TRUE ~ NA_character_
  )
}

get_item_number <- function(x) stringr::str_extract(x, "\\d{3}$")

get_prev_wave <- function(wave) {
  tp <- as.numeric(sub("^X", "", wave))
  prev <- tp - 1
  if (prev < 1) return(character(0))
  paste0("X", sprintf("%02d", prev))
}

if (isTRUE(visible_checks)) {
  print(data.frame(
    variable = c("X04.ETMCQ.TRUST.001", "TRUST_score_X04", "WAISR_score_X07"),
    wave = get_wave(c("X04.ETMCQ.TRUST.001", "TRUST_score_X04", "WAISR_score_X07")),
    construct = get_construct(c("X04.ETMCQ.TRUST.001", "TRUST_score_X04", "WAISR_score_X07")),
    item = get_item_number(c("X04.ETMCQ.TRUST.001", "TRUST_score_X04", "WAISR_score_X07"))
  ))
}


# Station und stationsinterne Gruppenzuordnung werden als zeitstabile Prädiktoren berücksichtigt.
for (v in c(mi_target_items, mi_aux_scores)) {
  if ("Station" %in% colnames(pred_mat)) pred_mat[v, "Station"] <- 1
  if ("Group" %in% colnames(pred_mat)) pred_mat[v, "Group"] <- 1
}

if (isTRUE(visible_checks)) {
  print(pred_mat[mi_target_items[1:5], c("Station", "Group"), drop = FALSE])
}


# Für Zielitems werden konstruktnahe, zeitgleiche und zeitlich vorausgehende Prädiktoren festgelegt.
# Spätere Messwerte werden nicht zur Imputation früherer Messwerte verwendet.
for (v in mi_target_items) {
  v_wave <- get_wave(v)
  v_prev_wave <- get_prev_wave(v_wave)
  v_construct <- get_construct(v)
  v_item <- get_item_number(v)

  same_item_prev_wave <- mi_target_items[
    get_construct(mi_target_items) == v_construct &
      get_item_number(mi_target_items) == v_item &
      get_wave(mi_target_items) %in% v_prev_wave
  ]

  same_construct_same_wave <- mi_target_items[
    get_construct(mi_target_items) == v_construct &
      get_wave(mi_target_items) == v_wave &
      mi_target_items != v
  ]

  aux_scores_same_prev <- mi_aux_scores[get_wave(mi_aux_scores) %in% c(v_wave, v_prev_wave)]

  other_target_scores_prev_wave <- mi_target_scores[
    get_wave(mi_target_scores) %in% v_prev_wave &
      get_construct(mi_target_scores) != v_construct
  ]

  preds_v <- unique(c(
    same_item_prev_wave,
    same_construct_same_wave,
    aux_scores_same_prev,
    other_target_scores_prev_wave
  ))

  pred_mat[v, preds_v[preds_v %in% colnames(pred_mat)]] <- 1
}

if (isTRUE(visible_checks)) print(summary(rowSums(pred_mat[mi_target_items, ] == 1)))


# Zielskalenwerte werden nicht aktiv imputiert, sondern passiv aus den jeweils zugehörigen Items berechnet.
if (length(mi_target_scores) > 0) {
  pred_mat[mi_target_scores, ] <- 0
}

if (isTRUE(visible_checks)) print(summary(rowSums(pred_mat[mi_target_scores, , drop = FALSE] == 1)))
if (isTRUE(visible_checks)) print(summary(rowSums(pred_mat[, mi_target_scores, drop = FALSE] == 1)))


# Für Hilfsskalenwerte werden Informationen desselben und des vorausgehenden Messzeitpunkts verwendet.
for (v in mi_aux_scores) {
  v_wave <- get_wave(v)
  v_prev_wave <- get_prev_wave(v_wave)
  v_construct <- get_construct(v)

  same_aux_prev_wave <- mi_aux_scores[
    get_construct(mi_aux_scores) == v_construct &
      get_wave(mi_aux_scores) %in% v_prev_wave
  ]

  other_aux_same_wave <- mi_aux_scores[
    get_wave(mi_aux_scores) == v_wave &
      get_construct(mi_aux_scores) != v_construct
  ]

  preds_v <- unique(c(same_aux_prev_wave, other_aux_same_wave))
  pred_mat[v, preds_v[preds_v %in% colnames(pred_mat)]] <- 1
}

if (isTRUE(visible_checks)) print(summary(rowSums(pred_mat[mi_aux_scores, ] == 1)))


# Die Prädiktormatrix wird bereinigt und auf formale Konsistenz geprüft.
diag(pred_mat) <- 0

pred_mat["Subject", ] <- 0
if ("Station" %in% rownames(pred_mat)) pred_mat["Station", ] <- 0
if ("Group" %in% rownames(pred_mat)) pred_mat["Group", ] <- 0
if ("t_dropout" %in% rownames(pred_mat)) pred_mat["t_dropout", ] <- 0
if ("miss_val" %in% rownames(pred_mat)) pred_mat["miss_val", ] <- 0
if (length(mi_target_scores) > 0) pred_mat[mi_target_scores, ] <- 0

pred_mat[, "Subject"] <- 0
if ("t_dropout" %in% colnames(pred_mat)) pred_mat[, "t_dropout"] <- 0
if ("miss_val" %in% colnames(pred_mat)) pred_mat[, "miss_val"] <- 0

n_pred <- rowSums(pred_mat != 0)
vars_no_pred <- names(n_pred)[names(n_pred) %in% c(mi_target_items, mi_aux_scores) & n_pred == 0]

if (isTRUE(visible_checks)) print(dim(pred_mat))
if (isTRUE(visible_checks)) print(pred_mat[1:12, 1:12])
if (isTRUE(visible_checks)) print(vars_no_pred)

method_summary <- data.frame(
  variable = names(method_vec),
  method = unname(method_vec),
  n_predictors = unname(n_pred[names(method_vec)])
)

pred_table <- as.data.frame(pred_mat)
pred_table <- dplyr::mutate(pred_table, target = rownames(pred_mat), .before = 1)

mi_setup_summary <- data.frame(
  rows = nrow(dat_wide_mi),
  columns = ncol(dat_wide_mi),
  target_items = length(mi_target_items),
  target_scores = length(mi_target_scores),
  auxiliary_scores = length(mi_aux_scores),
  variables_without_predictors = length(vars_no_pred),
  rerun_imputation = rerun_imputation,
  m_final = m_final
)

if (isTRUE(visible_checks)) print(mi_setup_summary)


# Die Imputation wird auf protokollierte Ereignisse und verbleibende fehlende Werte geprüft.
run_imputation_check <- function(imp, label) {
  dat_imp_1 <- mice::complete(imp, action = 1)

  na_check <- data.frame(
    label = label,
    na_before_target_items = sum(is.na(dat_wide_mi[, mi_target_items, drop = FALSE])),
    na_after_target_items = sum(is.na(dat_imp_1[, mi_target_items, drop = FALSE])),
    na_before_target_scores = sum(is.na(dat_wide_mi[, mi_target_scores, drop = FALSE])),
    na_after_target_scores = sum(is.na(dat_imp_1[, mi_target_scores, drop = FALSE])),
    na_before_aux = sum(is.na(dat_wide_mi[, mi_aux_scores, drop = FALSE])),
    na_after_aux = sum(is.na(dat_imp_1[, mi_aux_scores, drop = FALSE]))
  )

  logged_events <- imp$loggedEvents
  logged_n <- if (is.null(logged_events)) 0 else nrow(logged_events)
  logged_summary <- data.frame(label = label, logged_events = logged_n)

  list(
    first_completed = dat_imp_1,
    na_check = na_check,
    logged_summary = logged_summary,
    logged_events = logged_events
  )
}


# Diagnosefunktionen prüfen die Imputationsketten und die Verteilungen beobachteter und imputierter Werte.
print_imputation_visuals <- function(imp, label, visual_checks = FALSE) {
  miss_imp_vars <- vapply(
    dat_wide_mi[, c(mi_target_items, mi_aux_scores), drop = FALSE],
    function(x) sum(is.na(x)),
    integer(1)
  )

  unique_imp_vars <- vapply(
    dat_wide_mi[, c(mi_target_items, mi_aux_scores), drop = FALSE],
    function(x) length(unique(stats::na.omit(x))),
    integer(1)
  )

  if (isTRUE(visible_checks)) print(sort(miss_imp_vars, decreasing = TRUE)[1:20])
  if (isTRUE(visible_checks)) print(sort(unique_imp_vars)[1:20])

  vars_diag <- names(miss_imp_vars[miss_imp_vars >= 20])

  vars_diag_examples <- c(
    "X01.ETMCQ.TRUST.001",
    "X01.ETMCQ.MISTRUST.009",
    "X01.ETMCQ.CREDULITY.007",
    "X01.SCLK11.001",
    "WAISR_score_X03",
    "GAD2_score_X08",
    "PHQ2_score_X08"
  )
  if (isTRUE(visible_checks)) print(head(vars_diag, 20))
  if (isTRUE(visible_checks)) print(vars_diag_examples)

  # Die ursprünglichen mice-Darstellungen bleiben aus Speichergründen deaktiviert.

  # plot(imp)
  # stripplot(imp, X01.ETMCQ.TRUST.001 ~ .imp, pch = 20, cex = 0.7)
  # densityplot(imp, ~ X01.ETMCQ.TRUST.001)

  get_plot_range <- function(variable) {
    if (grepl("ETMCQ", variable)) return(c(1, 7))
    if (grepl("SCLK11\\.\\d{3}$", variable)) return(c(0, 4))
    if (grepl("^GAD2_score_", variable)) return(c(0, 3))
    if (grepl("^PHQ2_score_", variable)) return(c(0, 3))
    if (grepl("^WAISR_score_", variable)) return(c(1, 5))
    range(dat_wide_mi[[variable]], na.rm = TRUE)
  }

  make_trace_plot <- function(imp, variable) {
    chain_mean <- drop(imp$chainMean[variable, , , drop = FALSE])
    trace_df <- as.data.frame(as.table(chain_mean), responseName = "mean")
    names(trace_df)[1:2] <- c("iteration", "imputation")
    trace_df$iteration <- as.numeric(as.character(trace_df$iteration))
    trace_df$imputation <- as.factor(trace_df$imputation)

    ggplot2::ggplot(trace_df, ggplot2::aes(x = iteration, y = mean, color = imputation, group = imputation)) +
      ggplot2::geom_line(alpha = 0.75, linewidth = 0.5) +
      ggplot2::coord_cartesian(ylim = get_plot_range(variable)) +
      ggplot2::theme_minimal() +
      ggplot2::labs(
        title = variable,
        x = "Iteration",
        y = "Mittelwert",
        color = "Imputation"
      )
  }

  make_imputation_plot_data <- function(imp, vars) {
    observed_long <- dplyr::bind_rows(lapply(vars, function(v) {
      data.frame(
        variable = v,
        imputation = 0,
        value = dat_wide_mi[[v]][!is.na(dat_wide_mi[[v]])],
        source = "Beobachtet"
      )
    }))

    imputed_long <- dplyr::bind_rows(lapply(seq_len(imp$m), function(i) {
      dat_i <- mice::complete(imp, action = i)
      dplyr::bind_rows(lapply(vars, function(v) {
        missing_rows <- is.na(dat_wide_mi[[v]])
        data.frame(
          variable = v,
          imputation = i,
          value = dat_i[[v]][missing_rows],
          source = "Imputiert"
        )
      }))
    }))

    dplyr::bind_rows(observed_long, imputed_long) |>
      dplyr::filter(!is.na(value)) |>
      dplyr::mutate(
        x_group = ifelse(source == "Beobachtet", "Beobachtet", paste0("Imp. ", imputation))
      )
  }

  if (isTRUE(visible_checks) && isTRUE(visual_checks)) {
    vars_plot_examples <- vars_diag_examples
    plot_data_examples <- make_imputation_plot_data(imp, vars_plot_examples)

    for (v in vars_plot_examples) {
      p_trace <- make_trace_plot(imp, v)
      print(p_trace)
    }

    for (v in vars_plot_examples) {
      p_strip <- plot_data_examples |>
        dplyr::filter(variable == v) |>
        dplyr::mutate(
          x_group = factor(
            x_group,
            levels = c("Beobachtet", paste0("Imp. ", seq_len(imp$m)))
          )
        ) |>
        ggplot2::ggplot(ggplot2::aes(x = x_group, y = value, color = source)) +
        ggplot2::geom_jitter(width = 0.15, height = 0, alpha = 0.25, size = 0.4) +
        ggplot2::coord_cartesian(ylim = get_plot_range(v)) +
        ggplot2::theme_minimal() +
        ggplot2::labs(
          title = v,
          x = "Imputation",
          y = "Wert",
          color = "Datenquelle"
        )
      print(p_strip)
    }

    for (v in vars_plot_examples) {
      p_density <- plot_data_examples |>
        dplyr::filter(variable == v) |>
        ggplot2::ggplot(ggplot2::aes(x = value, color = source, fill = source)) +
        ggplot2::geom_density(alpha = 0.18, linewidth = 0.6) +
        ggplot2::theme_minimal() +
        ggplot2::labs(
          title = v,
          x = "Wert",
          y = "Dichte",
          color = "Datenquelle",
          fill = "Datenquelle"
        )
      print(p_density)
    }
  }

  vars_diag_examples
}


# Wertebereiche und Häufigkeiten der beobachteten und imputierten Werte werden verglichen.
print_imputation_range_checks <- function(imp, check, vars_diag_examples) {
  imp_long <- mice::complete(imp, action = "long", include = TRUE)
  range_check <- dplyr::bind_rows(lapply(vars_diag_examples, function(v) {
    obs <- dat_wide_mi[[v]][!is.na(dat_wide_mi[[v]])]
    data.frame(
      variable = v,
      obs_min = min(obs, na.rm = TRUE),
      obs_max = max(obs, na.rm = TRUE),
      imp_min = min(imp_long[[v]], na.rm = TRUE),
      imp_max = max(imp_long[[v]], na.rm = TRUE)
    )
  }))

  if (isTRUE(visible_checks)) print(range_check)

  freq_check_vars <- vars_diag_examples[vars_diag_examples %in% mi_target_items]
  for (v in freq_check_vars) {
    if (isTRUE(visible_checks)) print(table(dat_wide_mi[[v]], useNA = "ifany"))
    if (isTRUE(visible_checks)) print(table(check$first_completed[[v]], useNA = "ifany"))
  }

  invisible(range_check)
}


# Die einzelnen Diagnoseschritte werden gebündelt.
show_imputation_diagnostics <- function(imp, label, visual_checks = FALSE) {
  check <- run_imputation_check(imp, label)

  if (isTRUE(visible_checks)) {
    print(data.frame(
      label = label,
      class = paste(class(imp), collapse = "; "),
      m = scalar_or_na(imp$m),
      maxit = scalar_or_na(imp$maxit),
      n_variables = scalar_or_na(ncol(imp$data)),
      n_rows = scalar_or_na(nrow(imp$data))
    ))
  }
  if (isTRUE(visible_checks) && isTRUE(verbose_mice_checks)) print(imp)
  if (isTRUE(visible_checks)) print(check$logged_summary)
  if (isTRUE(visible_checks) && !is.null(check$logged_events) && nrow(check$logged_events) > 0) {
    print(check$logged_events)
  }
  if (isTRUE(visible_checks)) print(check$na_check)

  if (!isTRUE(visual_checks)) {
    return(check)
  }

  vars_diag_examples <- print_imputation_visuals(imp, label, visual_checks = visual_checks)
  print_imputation_range_checks(imp, check, vars_diag_examples)

  invisible(check)
}


# Eine Testimputation dient der Diagnose, bevor die finale Imputation berechnet wird.
imp_mar_test_file <- path_out("imp_MAR_test_wide.rds")

if (rerun_imputation) {
  imp_MAR_test <- mice::futuremice(
    data = dat_wide_mi,
    method = method_vec,
    predictorMatrix = pred_mat,
    m = 5,
    maxit = maxit_final,
    parallelseed = parallelseed
  )
  saveRDS(imp_MAR_test, imp_mar_test_file)
} else {
  imp_MAR_test <- readRDS(imp_mar_test_file)
}

test_check <- show_imputation_diagnostics(imp_MAR_test, "test", visual_checks = TRUE)
logged_n <- if (is.null(imp_MAR_test$loggedEvents)) 0 else nrow(imp_MAR_test$loggedEvents)

if (isTRUE(visible_checks)) print(logged_n)


# Auffällige Verteilungsdarstellungen werden zusätzlich anhand kategorialer Häufigkeiten geprüft.
density_followup_vars <- c("X01.ETMCQ.MISTRUST.009", "PHQ2_score_X08")

make_imputed_frequency_tables <- function(imp, variable) {
  observed_values <- dat_wide_mi[[variable]][!is.na(dat_wide_mi[[variable]])]
  missing_rows <- is.na(dat_wide_mi[[variable]])

  imputed_by_imp <- dplyr::bind_rows(lapply(seq_len(imp$m), function(i) {
    dat_i <- mice::complete(imp, action = i)
    data.frame(
      imputation = paste0("Imp. ", i),
      value = dat_i[[variable]][missing_rows]
    )
  }))

  value_levels <- sort(unique(c(observed_values, imputed_by_imp$value)))

  observed_table <- data.frame(value = value_levels) |>
    dplyr::left_join(
      data.frame(value = observed_values) |>
        dplyr::count(value, name = "n_observed"),
      by = "value"
    ) |>
    dplyr::mutate(
      n_observed = tidyr::replace_na(n_observed, 0L),
      prop_observed = n_observed / sum(n_observed)
    )

  imputed_pooled_table <- data.frame(value = value_levels) |>
    dplyr::left_join(
      imputed_by_imp |>
        dplyr::count(value, name = "n_imputed_pooled"),
      by = "value"
    ) |>
    dplyr::mutate(
      n_imputed_pooled = tidyr::replace_na(n_imputed_pooled, 0L),
      prop_imputed_pooled = n_imputed_pooled / sum(n_imputed_pooled)
    )

  pooled_comparison <- observed_table |>
    dplyr::left_join(imputed_pooled_table, by = "value")

  imputed_by_imp_table <- imputed_by_imp |>
    dplyr::count(imputation, value, name = "n") |>
    tidyr::complete(imputation, value = value_levels, fill = list(n = 0L)) |>
    dplyr::group_by(imputation) |>
    dplyr::mutate(prop = n / sum(n)) |>
    dplyr::ungroup() |>
    dplyr::arrange(imputation, value)

  list(
    pooled_comparison = pooled_comparison,
    imputed_by_imp = imputed_by_imp_table
  )
}

mistrust009_freq <- make_imputed_frequency_tables(imp_MAR_test, "X01.ETMCQ.MISTRUST.009")$pooled_comparison
phq2_x08_freq <- make_imputed_frequency_tables(imp_MAR_test, "PHQ2_score_X08")$pooled_comparison

mistrust009_max_diff <- mistrust009_freq |>
  dplyr::mutate(abs_diff = abs(prop_observed - prop_imputed_pooled)) |>
  dplyr::arrange(dplyr::desc(abs_diff)) |>
  dplyr::slice(1)

phq2_x08_max_diff <- phq2_x08_freq |>
  dplyr::mutate(abs_diff = abs(prop_observed - prop_imputed_pooled)) |>
  dplyr::arrange(dplyr::desc(abs_diff)) |>
  dplyr::slice(1)


# Die finale Imputation wird neu berechnet oder aus der gespeicherten Datei geladen.
imp_mar_file <- path_out("imp_MAR_wide.rds")

if (rerun_imputation) {
  imp_MAR <- mice::futuremice(
    data = dat_wide_mi,
    method = method_vec,
    predictorMatrix = pred_mat,
    m = m_final,
    maxit = maxit_final,
    parallelseed = parallelseed
  )
  saveRDS(imp_MAR, imp_mar_file)
} else {
  imp_MAR <- readRDS(imp_mar_file)
}


# Die finalen imputierten Datensätze werden auf Vollständigkeit und konsistente passive Skalenberechnung geprüft.
# Anschließend werden sie für die folgenden Analysen gespeichert.
final_check <- show_imputation_diagnostics(imp_MAR, "final", visual_checks = FALSE)
logged_n_final <- if (is.null(imp_MAR$loggedEvents)) 0 else nrow(imp_MAR$loggedEvents)
imp_list <- mice::complete(imp_MAR, action = "all")

dat_imp1 <- imp_list[[1]]

check_passive_scores <- function(dat, tolerance = 1e-10) {
  differences <- numeric(0)
  missing_values <- logical(0)

  for (tp in 1:8) {
    tp_tag <- sprintf("X%02d", tp)
    tp_num <- sprintf("%02d", tp)

    item_sets <- list(
      TRUST = paste(tp_tag, "ETMCQ", "TRUST", sprintf("%03d", etmcq_keep$TRUST), sep = "."),
      MISTRUST = paste(tp_tag, "ETMCQ", "MISTRUST", sprintf("%03d", etmcq_keep$MISTRUST), sep = "."),
      CREDULITY = paste(tp_tag, "ETMCQ", "CREDULITY", sprintf("%03d", etmcq_keep$CREDULITY), sep = "."),
      SCLK11 = paste(tp_tag, "SCLK11", sprintf("%03d", 1:11), sep = ".")
    )

    for (construct in names(item_sets)) {
      score_name <- paste0(construct, "_score_X", tp_num)
      expected_score <- rowMeans(dat[, item_sets[[construct]], drop = FALSE])
      stored_score <- dat[[score_name]]
      differences <- c(differences, abs(stored_score - expected_score))
      missing_values <- c(missing_values, is.na(stored_score) | is.na(expected_score))
    }
  }

  data.frame(
    n_missing = sum(missing_values),
    n_inconsistent = sum(differences > tolerance, na.rm = TRUE),
    max_abs_difference = max(differences, na.rm = TRUE)
  )
}

passive_score_checks <- dplyr::bind_rows(lapply(
  seq_along(imp_list),
  function(i) {
    dplyr::mutate(check_passive_scores(imp_list[[i]]), imputation = i, .before = 1)
  }
))

passive_score_summary <- data.frame(
  n_imputations = nrow(passive_score_checks),
  max_missing = max(passive_score_checks$n_missing),
  min_inconsistent = min(passive_score_checks$n_inconsistent),
  max_inconsistent = max(passive_score_checks$n_inconsistent),
  max_abs_difference = max(passive_score_checks$max_abs_difference)
)

if (passive_score_summary$max_missing > 0L ||
    passive_score_summary$max_inconsistent > 0L ||
    passive_score_summary$max_abs_difference > 1e-10) {
  stop(
    "Die passiv berechneten Zielskalenwerte stimmen nicht vollständig mit den Mittelwerten der jeweils zugehörigen imputierten Itemwerte überein.",
    call. = FALSE
  )
}

score_miss_check <- vapply(
  imp_list[[1]][, mi_target_scores, drop = FALSE],
  function(x) sum(is.na(x)),
  integer(1)
)

na_summary_final <- data.frame(
  total_na_all_data = sum(is.na(dat_imp1)),
  total_na_target_items = sum(is.na(dat_imp1[, mi_target_items, drop = FALSE])),
  total_na_target_scores = sum(is.na(dat_imp1[, mi_target_scores, drop = FALSE])),
  total_na_aux_scores = sum(is.na(dat_imp1[, mi_aux_scores, drop = FALSE]))
)

diag_flag <- data.frame(
  completed_data_have_no_na = sum(is.na(dat_imp1)) == 0,
  target_items_complete = sum(is.na(dat_imp1[, mi_target_items, drop = FALSE])) == 0,
  target_scores_complete = sum(is.na(dat_imp1[, mi_target_scores, drop = FALSE])) == 0,
  aux_scores_complete = sum(is.na(dat_imp1[, mi_aux_scores, drop = FALSE])) == 0
)

if (isTRUE(visible_checks)) print(na_summary_final)
if (isTRUE(visible_checks)) print(logged_n_final)
if (isTRUE(visible_checks)) print(grep("^(TRUST|MISTRUST|CREDULITY|SCLK11)_score_X", names(imp_list[[1]]), value = TRUE)[1:16])
if (isTRUE(visible_checks)) print(summary(
  imp_list[[1]][, c(
    "TRUST_score_X01",
    "MISTRUST_score_X01",
    "CREDULITY_score_X01",
    "SCLK11_score_X01"
  )]
))
if (isTRUE(visible_checks)) print(sort(score_miss_check, decreasing = TRUE)[1:20])
if (isTRUE(visible_checks)) print(diag_flag)
if (isTRUE(visible_checks)) print(passive_score_summary)

save_object(imp_list, "imp_MAR_wide_completed_with_scores.rds")
