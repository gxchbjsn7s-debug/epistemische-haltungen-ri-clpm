# A7: Single-Indicator-Modelle mit festgelegten Messfehlervarianzen
# Arbeitsverzeichnis festlegen.

# 07. Single-Indicator-Modelle mit festgelegten Messfehlervarianzen ____________________________ ####

setwd(this.path::this.dir())


# Benötigte Pakete laden und Hilfsfunktionen für Konvergenzprüfung und Modellausgabe definieren.

suppressWarnings(suppressPackageStartupMessages({
  library(dplyr)
  library(lavaan)
  library(lavaan.mi)
}))

mi_convergence_row <- function(fit, model) {
  data.frame(
    Modell = model,
    Verwendete_Imputationen = length(fit@convergence),
    Konvergierte_Imputationen = sum(vapply(
      fit@convergence,
      function(x) isTRUE(x[["converged"]]),
      logical(1)
    )),
    Imputationen_mit_Standardfehlern = sum(vapply(
      fit@convergence,
      function(x) isTRUE(x[["SE"]]),
      logical(1)
    )),
    check.names = FALSE
  )
}

mi_is_complete <- function(fit) {
  status <- mi_convergence_row(fit, "Modell")
  status$Konvergierte_Imputationen == status$Verwendete_Imputationen &&
    status$Imputationen_mit_Standardfehlern == status$Verwendete_Imputationen
}

print_mi_summary_if_complete <- function(fit, model, print_status = TRUE) {
  status <- mi_convergence_row(fit, model)
  if (print_status) {
    print(status)
  }

  if (!mi_is_complete(fit)) {
    cat(
      "\nDas Modell konvergierte nicht mit Standardfehlern in allen verwendeten Imputationen. ",
      "Gepoolte Fitwerte und Parameterschätzungen werden deshalb nicht ausgegeben.\n",
      sep = ""
    )
    return(invisible(FALSE))
  }

  pooled_summary <- tryCatch(
    summary(
      fit,
      fit.measures = TRUE,
      standardized = TRUE
    ),
    error = function(e) e
  )

  if (inherits(pooled_summary, "error")) {
    cat(
      "\nDas Modell konvergierte in allen verwendeten Imputationen. ",
      "Die gepoolte Berechnung der globalen Fitindizes konnte jedoch nicht abgeschlossen werden, ",
      "weil ein dafür intern geschätztes Vergleichsmodell nicht konvergierte. ",
      "Die globale Modellpassung wird deshalb nicht beurteilt.\n\n",
      sep = ""
    )
    print(parameterEstimates(
      fit,
      standardized = TRUE,
      output = "text",
      header = TRUE
    ))
    return(invisible(FALSE))
  }

  print(pooled_summary)

  invisible(TRUE)
}


# Imputierte Datensätze laden und Hilfsfunktionen zur Vorbereitung der Modellvariablen definieren.

imp_list_file <- "imp_MAR_wide_completed_with_scores.rds"

if (!file.exists(imp_list_file)) {
  stop("imp_MAR_wide_completed_with_scores.rds fehlt. Bitte zuerst die Imputation laufen lassen.")
}

imp_list <- readRDS(imp_list_file)
n_imputations <- length(imp_list)
full_imputation_label <- paste0(n_imputations, " Imputationen")

n_screening_imputations <- 5
imp_list_screening <- imp_list[seq_len(n_screening_imputations)]
screening_imputation_label <- paste0(n_screening_imputations, " Imputationen")

to_num <- function(x) as.numeric(as.character(x))

prepare_screening_data <- function(vars) {
  lapply(imp_list_screening, function(df) {
    out <- df[, vars, drop = FALSE]
    out[] <- lapply(out, to_num)
    out
  })
}

mean_observed_variances <- function(data_list) {
  rowMeans(sapply(data_list, function(df) sapply(df, var, na.rm = TRUE)))
}


# SCL-K11-Skalenwerte für die univariate RI-AR-Prüfung vorbereiten.

sclk_vars_29 <- paste0("SCLK11_score_X", sprintf("%02d", 1:8))

imp_list_29 <- prepare_screening_data(sclk_vars_29)


# Reliabilität der SCL-K11 für die Single-Indicator-Modellierung festlegen.

rel_SCLK11_29 <- 0.91


# Varianzen der SCL-K11-Skalenwerte und feste Messfehlervarianzen berechnen.

obs_var_29 <- mean_observed_variances(imp_list_29)

err_var_29 <- setNames(
  (1 - rel_SCLK11_29) * obs_var_29[sclk_vars_29],
  sclk_vars_29
)


# lavaan-Syntax für die festgelegten Residualvarianzen erzeugen.

resid_fix_lines_29 <- paste0(
  "  ", sclk_vars_29, " ~~ ",
  sprintf("%.10f", err_var_29[sclk_vars_29]),
  "*", sclk_vars_29
)


# Univariates Single-Indicator-RI-AR-Modell der SCL-K11 mit gleichgesetzten autoregressiven Pfaden spezifizieren.

make_riar_sclk_w1_w8 <- function(resid_fix_lines_29) {
  observed <- paste0("SCLK11_score_X", sprintf("%02d", 1:8))
  within <- paste0("wSCLK11_X", sprintf("%02d", 1:8))

  paste(c(
    paste0("RI_SCLK11 =~ ", paste0("1*", observed, collapse = " + ")),
    paste0(within, " =~ 1*", observed),
    resid_fix_lines_29,
    paste0(within, " ~ 0*1"),
    paste0("RI_SCLK11 ~~ 0*", within),
    paste0(within[2:8], " ~ aS*", within[1:7])
  ), collapse = "\n")
}

riar_sclk_w1_w8 <- make_riar_sclk_w1_w8(resid_fix_lines_29)


# Das RI-AR-Modell über die ausgewählten Imputationen schätzen.

fit_riar_sclk_w1_w8 <- lavaan.mi(
  model = riar_sclk_w1_w8,
  data = imp_list_29,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.y = FALSE
)


# Konvergenz, globale Modellpassung und mathematische Zulässigkeit prüfen.
# Da das Modell auswertbar war, wird zusätzlich eine Spezifikation mit freien autoregressiven Pfaden geprüft.

print_mi_summary_if_complete(
  fit_riar_sclk_w1_w8,
  "SCL-K11 RI-AR mit gleichgesetzten AR-Pfaden"
)


# SCL-K11-Skalenwerte für die Spezifikation mit freien autoregressiven Pfaden vorbereiten.

vars_30 <- paste0("SCLK11_score_X", sprintf("%02d", 1:8))

imp_list_30 <- prepare_screening_data(vars_30)


# Reliabilität, Varianzen und feste Messfehlervarianzen unverändert festlegen.

rel_SCLK11 <- 0.91

obs_var_30 <- mean_observed_variances(imp_list_30)

err_var_30 <- setNames(
  (1 - rel_SCLK11) * obs_var_30,
  names(obs_var_30)
)

resid_fix_lines_30 <- paste0(
  "  ", names(err_var_30), " ~~ ",
  sprintf("%.10f", err_var_30), "*", names(err_var_30)
)


# Univariates Single-Indicator-RI-AR-Modell der SCL-K11 mit freien autoregressiven Pfaden spezifizieren.

make_riclpm_sclk11_w1_w8_freeAR <- function(resid_fix_lines_30) {
  observed <- paste0("SCLK11_score_X", sprintf("%02d", 1:8))
  within <- paste0("wSCLK11_X", sprintf("%02d", 1:8))
  ar_labels <- paste0("aS", 1:7, 2:8)

  paste(c(
    paste0("RI_SCLK11 =~ ", paste0("1*", observed, collapse = " + ")),
    paste0(within, " =~ 1*", observed),
    resid_fix_lines_30,
    paste0(within, " ~ 0*1"),
    paste0("RI_SCLK11 ~~ 0*", within),
    paste0(within[2:8], " ~ ", ar_labels, "*", within[1:7])
  ), collapse = "\n")
}

riclpm_sclk11_w1_w8_freeAR <- make_riclpm_sclk11_w1_w8_freeAR(resid_fix_lines_30)


# Das RI-AR-Modell mit freien autoregressiven Pfaden schätzen.

fit_sclk11_w1_w8_freeAR <- lavaan.mi(
  model = riclpm_sclk11_w1_w8_freeAR,
  data = imp_list_30,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.y = FALSE
)


# Konvergenz, globale Modellpassung und mathematische Zulässigkeit prüfen.

print_mi_summary_if_complete(
  fit_sclk11_w1_w8_freeAR,
  "SCL-K11 RI-AR mit freien AR-Pfaden"
)


# ETMCQ-Skalenwerte und Reliabilitäten für univariate RI-AR-Modelle vorbereiten.

riar_etmcq_data <- list(
  TRUST = prepare_screening_data(
    paste0("TRUST_score_X", sprintf("%02d", 1:8))
  ),
  MISTRUST = prepare_screening_data(
    paste0("MISTRUST_score_X", sprintf("%02d", 1:8))
  ),
  CREDULITY = prepare_screening_data(
    paste0("CREDULITY_score_X", sprintf("%02d", 1:8))
  )
)

riar_etmcq_reliabilities <- c(
  TRUST = 0.81,
  MISTRUST = 0.66,
  CREDULITY = 0.81
)


# Gemeinsame Syntaxfunktion für Modelle mit gleichgesetzten oder freien autoregressiven Pfaden definieren.

make_univariate_riar_etmcq <- function(prefix, reliability, data_list, equal_ar) {
  observed <- paste0(prefix, "_score_X", sprintf("%02d", 1:8))
  within <- paste0("w", prefix, "_X", sprintf("%02d", 1:8))
  random_intercept <- paste0("RI_", prefix)

  observed_variances <- mean_observed_variances(data_list)
  error_variances <- (1 - reliability) * observed_variances
  residual_lines <- paste0(
    "  ", observed, " ~~ ",
    sprintf("%.10f", error_variances), "*", observed
  )

  ar_labels <- if (equal_ar) {
    rep("a", 7)
  } else {
    paste0("a", 1:7, 2:8)
  }

  paste(c(
    paste0(
      random_intercept, " =~ ",
      paste0("1*", observed, collapse = " + ")
    ),
    paste0(within, " =~ 1*", observed),
    residual_lines,
    paste0(within, " ~ 0*1"),
    paste0(random_intercept, " ~~ 0*", within),
    paste0(within[2:8], " ~ ", ar_labels, "*", within[1:7])
  ), collapse = "\n")
}

riar_etmcq_models <- list()

for (prefix in names(riar_etmcq_data)) {
  riar_etmcq_models[[paste0(prefix, "_equal")]] <-
    make_univariate_riar_etmcq(
      prefix = prefix,
      reliability = riar_etmcq_reliabilities[[prefix]],
      data_list = riar_etmcq_data[[prefix]],
      equal_ar = TRUE
    )

  riar_etmcq_models[[paste0(prefix, "_free")]] <-
    make_univariate_riar_etmcq(
      prefix = prefix,
      reliability = riar_etmcq_reliabilities[[prefix]],
      data_list = riar_etmcq_data[[prefix]],
      equal_ar = FALSE
    )
}


# Die univariaten ETMCQ-RI-AR-Modelle schätzen.

fit_riar_etmcq <- lapply(
  names(riar_etmcq_models),
  function(model_name) {
    prefix <- sub("_(equal|free)$", "", model_name)

    lavaan.mi(
      model = riar_etmcq_models[[model_name]],
      data = riar_etmcq_data[[prefix]],
      estimator = "MLR",
      meanstructure = TRUE,
      int.ov.free = TRUE,
      int.lv.free = FALSE,
      fixed.x = FALSE,
      auto.var = TRUE,
      auto.fix.first = FALSE,
      auto.fix.single = FALSE,
      auto.cov.y = FALSE
    )
  }
)

names(fit_riar_etmcq) <- names(riar_etmcq_models)


# Konvergenz prüfen und vollständige Modellausgaben nur für vollständig auswertbare Modelle erzeugen.
# Da keine vollständig auswertbare und mathematisch zulässige Lösung vorlag, wird anschließend eine gemeinsame multivariate Spezifikation geprüft.

riar_etmcq_convergence <- dplyr::bind_rows(lapply(
  names(fit_riar_etmcq),
  function(model_name) {
    mi_convergence_row(fit_riar_etmcq[[model_name]], model_name)
  }
))

riar_etmcq_convergence

for (model_name in names(fit_riar_etmcq)) {
  if (mi_is_complete(fit_riar_etmcq[[model_name]])) {
    cat("\n\n#### ", model_name, "\n\n", sep = "")
    print_mi_summary_if_complete(
      fit_riar_etmcq[[model_name]],
      model_name,
      print_status = FALSE
    )
  }
}


# Skalenwerte für das multivariate Single-Indicator-RI-CLPM vorbereiten.

ri_manifest_vars_27 <- c(
  paste0("TRUST_score_X", sprintf("%02d", 1:8)),
  paste0("MISTRUST_score_X", sprintf("%02d", 1:8)),
  paste0("CREDULITY_score_X", sprintf("%02d", 1:8)),
  paste0("SCLK11_score_X", sprintf("%02d", 1:8))
)

imp_list_27 <- prepare_screening_data(ri_manifest_vars_27)


# Reliabilitäten für die vier Skalen festlegen.

rel_TRUST <- 0.81
rel_MISTRUST <- 0.66
rel_CREDULITY <- 0.81
rel_SCLK11 <- 0.91


# Varianzen der Skalenwerte und feste Messfehlervarianzen berechnen.

obs_var_27 <- mean_observed_variances(imp_list_27)

err_var_27 <- c(
  setNames((1 - rel_TRUST) * obs_var_27[paste0("TRUST_score_X", sprintf("%02d", 1:8))],
           paste0("TRUST_score_X", sprintf("%02d", 1:8))),
  setNames((1 - rel_MISTRUST) * obs_var_27[paste0("MISTRUST_score_X", sprintf("%02d", 1:8))],
           paste0("MISTRUST_score_X", sprintf("%02d", 1:8))),
  setNames((1 - rel_CREDULITY) * obs_var_27[paste0("CREDULITY_score_X", sprintf("%02d", 1:8))],
           paste0("CREDULITY_score_X", sprintf("%02d", 1:8))),
  setNames((1 - rel_SCLK11) * obs_var_27[paste0("SCLK11_score_X", sprintf("%02d", 1:8))],
           paste0("SCLK11_score_X", sprintf("%02d", 1:8)))
)


# lavaan-Syntax für die festgelegten Residualvarianzen erzeugen.

resid_fix_lines_27 <- c(
  paste0(
    "  TRUST_score_X", sprintf("%02d", 1:8), " ~~ ",
    sprintf("%.10f", err_var_27[paste0("TRUST_score_X", sprintf("%02d", 1:8))]),
    "*TRUST_score_X", sprintf("%02d", 1:8)
  ),
  paste0(
    "  MISTRUST_score_X", sprintf("%02d", 1:8), " ~~ ",
    sprintf("%.10f", err_var_27[paste0("MISTRUST_score_X", sprintf("%02d", 1:8))]),
    "*MISTRUST_score_X", sprintf("%02d", 1:8)
  ),
  paste0(
    "  CREDULITY_score_X", sprintf("%02d", 1:8), " ~~ ",
    sprintf("%.10f", err_var_27[paste0("CREDULITY_score_X", sprintf("%02d", 1:8))]),
    "*CREDULITY_score_X", sprintf("%02d", 1:8)
  ),
  paste0(
    "  SCLK11_score_X", sprintf("%02d", 1:8), " ~~ ",
    sprintf("%.10f", err_var_27[paste0("SCLK11_score_X", sprintf("%02d", 1:8))]),
    "*SCLK11_score_X", sprintf("%02d", 1:8)
  )
)


# Multivariates Single-Indicator-RI-CLPM mit gleichgesetzten autoregressiven und Cross-Lagged-Pfaden spezifizieren.

make_riclpm_manifest_w1_w8_hyp <- function(resid_fix_lines_27) {
  paste0(
'


  # Random intercept factors

  RI_TRUST =~
    1*TRUST_score_X01 +
    1*TRUST_score_X02 +
    1*TRUST_score_X03 +
    1*TRUST_score_X04 +
    1*TRUST_score_X05 +
    1*TRUST_score_X06 +
    1*TRUST_score_X07 +
    1*TRUST_score_X08

  RI_MISTRUST =~
    1*MISTRUST_score_X01 +
    1*MISTRUST_score_X02 +
    1*MISTRUST_score_X03 +
    1*MISTRUST_score_X04 +
    1*MISTRUST_score_X05 +
    1*MISTRUST_score_X06 +
    1*MISTRUST_score_X07 +
    1*MISTRUST_score_X08

  RI_CREDULITY =~
    1*CREDULITY_score_X01 +
    1*CREDULITY_score_X02 +
    1*CREDULITY_score_X03 +
    1*CREDULITY_score_X04 +
    1*CREDULITY_score_X05 +
    1*CREDULITY_score_X06 +
    1*CREDULITY_score_X07 +
    1*CREDULITY_score_X08

  RI_SCLK11 =~
    1*SCLK11_score_X01 +
    1*SCLK11_score_X02 +
    1*SCLK11_score_X03 +
    1*SCLK11_score_X04 +
    1*SCLK11_score_X05 +
    1*SCLK11_score_X06 +
    1*SCLK11_score_X07 +
    1*SCLK11_score_X08


  # Within-person latent deviation factors

  wTRUST_X01 =~ 1*TRUST_score_X01
  wTRUST_X02 =~ 1*TRUST_score_X02
  wTRUST_X03 =~ 1*TRUST_score_X03
  wTRUST_X04 =~ 1*TRUST_score_X04
  wTRUST_X05 =~ 1*TRUST_score_X05
  wTRUST_X06 =~ 1*TRUST_score_X06
  wTRUST_X07 =~ 1*TRUST_score_X07
  wTRUST_X08 =~ 1*TRUST_score_X08

  wMISTRUST_X01 =~ 1*MISTRUST_score_X01
  wMISTRUST_X02 =~ 1*MISTRUST_score_X02
  wMISTRUST_X03 =~ 1*MISTRUST_score_X03
  wMISTRUST_X04 =~ 1*MISTRUST_score_X04
  wMISTRUST_X05 =~ 1*MISTRUST_score_X05
  wMISTRUST_X06 =~ 1*MISTRUST_score_X06
  wMISTRUST_X07 =~ 1*MISTRUST_score_X07
  wMISTRUST_X08 =~ 1*MISTRUST_score_X08

  wCREDULITY_X01 =~ 1*CREDULITY_score_X01
  wCREDULITY_X02 =~ 1*CREDULITY_score_X02
  wCREDULITY_X03 =~ 1*CREDULITY_score_X03
  wCREDULITY_X04 =~ 1*CREDULITY_score_X04
  wCREDULITY_X05 =~ 1*CREDULITY_score_X05
  wCREDULITY_X06 =~ 1*CREDULITY_score_X06
  wCREDULITY_X07 =~ 1*CREDULITY_score_X07
  wCREDULITY_X08 =~ 1*CREDULITY_score_X08

  wSCLK11_X01 =~ 1*SCLK11_score_X01
  wSCLK11_X02 =~ 1*SCLK11_score_X02
  wSCLK11_X03 =~ 1*SCLK11_score_X03
  wSCLK11_X04 =~ 1*SCLK11_score_X04
  wSCLK11_X05 =~ 1*SCLK11_score_X05
  wSCLK11_X06 =~ 1*SCLK11_score_X06
  wSCLK11_X07 =~ 1*SCLK11_score_X07
  wSCLK11_X08 =~ 1*SCLK11_score_X08


  # Festgelegte Messfehlervarianzen der beobachteten Indikatoren
',
paste(resid_fix_lines_27, collapse = "\n"),
'


  # Random intercept covariances

  RI_TRUST ~~ RI_MISTRUST
  RI_TRUST ~~ RI_CREDULITY
  RI_TRUST ~~ RI_SCLK11

  RI_MISTRUST ~~ RI_CREDULITY
  RI_MISTRUST ~~ RI_SCLK11

  RI_CREDULITY ~~ RI_SCLK11


  # Within-wave covariances at baseline

  wTRUST_X01 ~~ wMISTRUST_X01
  wTRUST_X01 ~~ wCREDULITY_X01
  wTRUST_X01 ~~ wSCLK11_X01

  wMISTRUST_X01 ~~ wCREDULITY_X01
  wMISTRUST_X01 ~~ wSCLK11_X01

  wCREDULITY_X01 ~~ wSCLK11_X01


  # Within-wave residual covariances

  wTRUST_X02 ~~ wMISTRUST_X02
  wTRUST_X02 ~~ wCREDULITY_X02
  wTRUST_X02 ~~ wSCLK11_X02
  wMISTRUST_X02 ~~ wCREDULITY_X02
  wMISTRUST_X02 ~~ wSCLK11_X02
  wCREDULITY_X02 ~~ wSCLK11_X02

  wTRUST_X03 ~~ wMISTRUST_X03
  wTRUST_X03 ~~ wCREDULITY_X03
  wTRUST_X03 ~~ wSCLK11_X03
  wMISTRUST_X03 ~~ wCREDULITY_X03
  wMISTRUST_X03 ~~ wSCLK11_X03
  wCREDULITY_X03 ~~ wSCLK11_X03

  wTRUST_X04 ~~ wMISTRUST_X04
  wTRUST_X04 ~~ wCREDULITY_X04
  wTRUST_X04 ~~ wSCLK11_X04
  wMISTRUST_X04 ~~ wCREDULITY_X04
  wMISTRUST_X04 ~~ wSCLK11_X04
  wCREDULITY_X04 ~~ wSCLK11_X04

  wTRUST_X05 ~~ wMISTRUST_X05
  wTRUST_X05 ~~ wCREDULITY_X05
  wTRUST_X05 ~~ wSCLK11_X05
  wMISTRUST_X05 ~~ wCREDULITY_X05
  wMISTRUST_X05 ~~ wSCLK11_X05
  wCREDULITY_X05 ~~ wSCLK11_X05

  wTRUST_X06 ~~ wMISTRUST_X06
  wTRUST_X06 ~~ wCREDULITY_X06
  wTRUST_X06 ~~ wSCLK11_X06
  wMISTRUST_X06 ~~ wCREDULITY_X06
  wMISTRUST_X06 ~~ wSCLK11_X06
  wCREDULITY_X06 ~~ wSCLK11_X06

  wTRUST_X07 ~~ wMISTRUST_X07
  wTRUST_X07 ~~ wCREDULITY_X07
  wTRUST_X07 ~~ wSCLK11_X07
  wMISTRUST_X07 ~~ wCREDULITY_X07
  wMISTRUST_X07 ~~ wSCLK11_X07
  wCREDULITY_X07 ~~ wSCLK11_X07

  wTRUST_X08 ~~ wMISTRUST_X08
  wTRUST_X08 ~~ wCREDULITY_X08
  wTRUST_X08 ~~ wSCLK11_X08
  wMISTRUST_X08 ~~ wCREDULITY_X08
  wMISTRUST_X08 ~~ wSCLK11_X08
  wCREDULITY_X08 ~~ wSCLK11_X08


  # Means of within-person factors

  wTRUST_X01 ~ 0*1
  wTRUST_X02 ~ 0*1
  wTRUST_X03 ~ 0*1
  wTRUST_X04 ~ 0*1
  wTRUST_X05 ~ 0*1
  wTRUST_X06 ~ 0*1
  wTRUST_X07 ~ 0*1
  wTRUST_X08 ~ 0*1

  wMISTRUST_X01 ~ 0*1
  wMISTRUST_X02 ~ 0*1
  wMISTRUST_X03 ~ 0*1
  wMISTRUST_X04 ~ 0*1
  wMISTRUST_X05 ~ 0*1
  wMISTRUST_X06 ~ 0*1
  wMISTRUST_X07 ~ 0*1
  wMISTRUST_X08 ~ 0*1

  wCREDULITY_X01 ~ 0*1
  wCREDULITY_X02 ~ 0*1
  wCREDULITY_X03 ~ 0*1
  wCREDULITY_X04 ~ 0*1
  wCREDULITY_X05 ~ 0*1
  wCREDULITY_X06 ~ 0*1
  wCREDULITY_X07 ~ 0*1
  wCREDULITY_X08 ~ 0*1

  wSCLK11_X01 ~ 0*1
  wSCLK11_X02 ~ 0*1
  wSCLK11_X03 ~ 0*1
  wSCLK11_X04 ~ 0*1
  wSCLK11_X05 ~ 0*1
  wSCLK11_X06 ~ 0*1
  wSCLK11_X07 ~ 0*1
  wSCLK11_X08 ~ 0*1


  # Orthogonality: RI factors and states

  RI_TRUST ~~ 0*wTRUST_X01 + 0*wTRUST_X02 + 0*wTRUST_X03 + 0*wTRUST_X04 + 0*wTRUST_X05 + 0*wTRUST_X06 + 0*wTRUST_X07 + 0*wTRUST_X08
  RI_TRUST ~~ 0*wMISTRUST_X01 + 0*wMISTRUST_X02 + 0*wMISTRUST_X03 + 0*wMISTRUST_X04 + 0*wMISTRUST_X05 + 0*wMISTRUST_X06 + 0*wMISTRUST_X07 + 0*wMISTRUST_X08
  RI_TRUST ~~ 0*wCREDULITY_X01 + 0*wCREDULITY_X02 + 0*wCREDULITY_X03 + 0*wCREDULITY_X04 + 0*wCREDULITY_X05 + 0*wCREDULITY_X06 + 0*wCREDULITY_X07 + 0*wCREDULITY_X08
  RI_TRUST ~~ 0*wSCLK11_X01 + 0*wSCLK11_X02 + 0*wSCLK11_X03 + 0*wSCLK11_X04 + 0*wSCLK11_X05 + 0*wSCLK11_X06 + 0*wSCLK11_X07 + 0*wSCLK11_X08

  RI_MISTRUST ~~ 0*wTRUST_X01 + 0*wTRUST_X02 + 0*wTRUST_X03 + 0*wTRUST_X04 + 0*wTRUST_X05 + 0*wTRUST_X06 + 0*wTRUST_X07 + 0*wTRUST_X08
  RI_MISTRUST ~~ 0*wMISTRUST_X01 + 0*wMISTRUST_X02 + 0*wMISTRUST_X03 + 0*wMISTRUST_X04 + 0*wMISTRUST_X05 + 0*wMISTRUST_X06 + 0*wMISTRUST_X07 + 0*wMISTRUST_X08
  RI_MISTRUST ~~ 0*wCREDULITY_X01 + 0*wCREDULITY_X02 + 0*wCREDULITY_X03 + 0*wCREDULITY_X04 + 0*wCREDULITY_X05 + 0*wCREDULITY_X06 + 0*wCREDULITY_X07 + 0*wCREDULITY_X08
  RI_MISTRUST ~~ 0*wSCLK11_X01 + 0*wSCLK11_X02 + 0*wSCLK11_X03 + 0*wSCLK11_X04 + 0*wSCLK11_X05 + 0*wSCLK11_X06 + 0*wSCLK11_X07 + 0*wSCLK11_X08

  RI_CREDULITY ~~ 0*wTRUST_X01 + 0*wTRUST_X02 + 0*wTRUST_X03 + 0*wTRUST_X04 + 0*wTRUST_X05 + 0*wTRUST_X06 + 0*wTRUST_X07 + 0*wTRUST_X08
  RI_CREDULITY ~~ 0*wMISTRUST_X01 + 0*wMISTRUST_X02 + 0*wMISTRUST_X03 + 0*wMISTRUST_X04 + 0*wMISTRUST_X05 + 0*wMISTRUST_X06 + 0*wMISTRUST_X07 + 0*wMISTRUST_X08
  RI_CREDULITY ~~ 0*wCREDULITY_X01 + 0*wCREDULITY_X02 + 0*wCREDULITY_X03 + 0*wCREDULITY_X04 + 0*wCREDULITY_X05 + 0*wCREDULITY_X06 + 0*wCREDULITY_X07 + 0*wCREDULITY_X08
  RI_CREDULITY ~~ 0*wSCLK11_X01 + 0*wSCLK11_X02 + 0*wSCLK11_X03 + 0*wSCLK11_X04 + 0*wSCLK11_X05 + 0*wSCLK11_X06 + 0*wSCLK11_X07 + 0*wSCLK11_X08

  RI_SCLK11 ~~ 0*wTRUST_X01 + 0*wTRUST_X02 + 0*wTRUST_X03 + 0*wTRUST_X04 + 0*wTRUST_X05 + 0*wTRUST_X06 + 0*wTRUST_X07 + 0*wTRUST_X08
  RI_SCLK11 ~~ 0*wMISTRUST_X01 + 0*wMISTRUST_X02 + 0*wMISTRUST_X03 + 0*wMISTRUST_X04 + 0*wMISTRUST_X05 + 0*wMISTRUST_X06 + 0*wMISTRUST_X07 + 0*wMISTRUST_X08
  RI_SCLK11 ~~ 0*wCREDULITY_X01 + 0*wCREDULITY_X02 + 0*wCREDULITY_X03 + 0*wCREDULITY_X04 + 0*wCREDULITY_X05 + 0*wCREDULITY_X06 + 0*wCREDULITY_X07 + 0*wCREDULITY_X08
  RI_SCLK11 ~~ 0*wSCLK11_X01 + 0*wSCLK11_X02 + 0*wSCLK11_X03 + 0*wSCLK11_X04 + 0*wSCLK11_X05 + 0*wSCLK11_X06 + 0*wSCLK11_X07 + 0*wSCLK11_X08


  # Autoregressive paths (equal over time)

  wTRUST_X02 ~ aT*wTRUST_X01
  wTRUST_X03 ~ aT*wTRUST_X02
  wTRUST_X04 ~ aT*wTRUST_X03
  wTRUST_X05 ~ aT*wTRUST_X04
  wTRUST_X06 ~ aT*wTRUST_X05
  wTRUST_X07 ~ aT*wTRUST_X06
  wTRUST_X08 ~ aT*wTRUST_X07

  wMISTRUST_X02 ~ aM*wMISTRUST_X01
  wMISTRUST_X03 ~ aM*wMISTRUST_X02
  wMISTRUST_X04 ~ aM*wMISTRUST_X03
  wMISTRUST_X05 ~ aM*wMISTRUST_X04
  wMISTRUST_X06 ~ aM*wMISTRUST_X05
  wMISTRUST_X07 ~ aM*wMISTRUST_X06
  wMISTRUST_X08 ~ aM*wMISTRUST_X07

  wCREDULITY_X02 ~ aC*wCREDULITY_X01
  wCREDULITY_X03 ~ aC*wCREDULITY_X02
  wCREDULITY_X04 ~ aC*wCREDULITY_X03
  wCREDULITY_X05 ~ aC*wCREDULITY_X04
  wCREDULITY_X06 ~ aC*wCREDULITY_X05
  wCREDULITY_X07 ~ aC*wCREDULITY_X06
  wCREDULITY_X08 ~ aC*wCREDULITY_X07

  wSCLK11_X02 ~ aS*wSCLK11_X01
  wSCLK11_X03 ~ aS*wSCLK11_X02
  wSCLK11_X04 ~ aS*wSCLK11_X03
  wSCLK11_X05 ~ aS*wSCLK11_X04
  wSCLK11_X06 ~ aS*wSCLK11_X05
  wSCLK11_X07 ~ aS*wSCLK11_X06
  wSCLK11_X08 ~ aS*wSCLK11_X07


  # Hypothesenbezogene zeitverzögerte Pfade mit Gleichsetzung über die Zeit
  # H2: ETMCQ -> later symptom burden
  wSCLK11_X02 ~ bT*wTRUST_X01 + bM*wMISTRUST_X01 + bC*wCREDULITY_X01
  wSCLK11_X03 ~ bT*wTRUST_X02 + bM*wMISTRUST_X02 + bC*wCREDULITY_X02
  wSCLK11_X04 ~ bT*wTRUST_X03 + bM*wMISTRUST_X03 + bC*wCREDULITY_X03
  wSCLK11_X05 ~ bT*wTRUST_X04 + bM*wMISTRUST_X04 + bC*wCREDULITY_X04
  wSCLK11_X06 ~ bT*wTRUST_X05 + bM*wMISTRUST_X05 + bC*wCREDULITY_X05
  wSCLK11_X07 ~ bT*wTRUST_X06 + bM*wMISTRUST_X06 + bC*wCREDULITY_X06
  wSCLK11_X08 ~ bT*wTRUST_X07 + bM*wMISTRUST_X07 + bC*wCREDULITY_X07



  # H3: symptom burden -> later ETMCQ
  wTRUST_X02 ~ cT*wSCLK11_X01
  wTRUST_X03 ~ cT*wSCLK11_X02
  wTRUST_X04 ~ cT*wSCLK11_X03
  wTRUST_X05 ~ cT*wSCLK11_X04
  wTRUST_X06 ~ cT*wSCLK11_X05
  wTRUST_X07 ~ cT*wSCLK11_X06
  wTRUST_X08 ~ cT*wSCLK11_X07

  wMISTRUST_X02 ~ cM*wSCLK11_X01
  wMISTRUST_X03 ~ cM*wSCLK11_X02
  wMISTRUST_X04 ~ cM*wSCLK11_X03
  wMISTRUST_X05 ~ cM*wSCLK11_X04
  wMISTRUST_X06 ~ cM*wSCLK11_X05
  wMISTRUST_X07 ~ cM*wSCLK11_X06
  wMISTRUST_X08 ~ cM*wSCLK11_X07

  wCREDULITY_X02 ~ cC*wSCLK11_X01
  wCREDULITY_X03 ~ cC*wSCLK11_X02
  wCREDULITY_X04 ~ cC*wSCLK11_X03
  wCREDULITY_X05 ~ cC*wSCLK11_X04
  wCREDULITY_X06 ~ cC*wSCLK11_X05
  wCREDULITY_X07 ~ cC*wSCLK11_X06
  wCREDULITY_X08 ~ cC*wSCLK11_X07
'
  )
}

riclpm_manifest_w1_w8_hyp <- make_riclpm_manifest_w1_w8_hyp(resid_fix_lines_27)


# Das multivariate Single-Indicator-RI-CLPM schätzen.

fit_riclpm_manifest_w1_w8_hyp <- lavaan.mi(
  model = riclpm_manifest_w1_w8_hyp,
  data = imp_list_27,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.y = FALSE
)


# Konvergenz, globale Modellpassung und mathematische Zulässigkeit prüfen.
# Da die Modelllösung mathematisch unzulässig war, werden anschließend Single-Indicator-Modelle ohne Random Intercepts geprüft.

print_mi_summary_if_complete(
  fit_riclpm_manifest_w1_w8_hyp,
  "Multivariates Single-Indicator-RI-CLPM"
)


# SCL-K11-Skalenwerte für das autoregressive Modell ohne Random Intercept vorbereiten.

sclk_vars_31 <- paste0("SCLK11_score_X", sprintf("%02d", 1:8))

imp_list_31 <- prepare_screening_data(sclk_vars_31)


# Reliabilität, Varianzen und feste Messfehlervarianzen festlegen.

rel_SCLK11_31 <- 0.91

obs_var_31 <- mean_observed_variances(imp_list_31)

err_var_31 <- setNames(
  (1 - rel_SCLK11_31) * obs_var_31[sclk_vars_31],
  sclk_vars_31
)

resid_fix_lines_31 <- paste0(
  "  ", sclk_vars_31, " ~~ ",
  sprintf("%.10f", err_var_31[sclk_vars_31]),
  "*", sclk_vars_31
)


# Single-Indicator-AR-Modell der SCL-K11 ohne Random Intercept spezifizieren.

make_sclk_ar_noRI_31 <- function(resid_fix_lines_31) {
  observed <- paste0("SCLK11_score_X", sprintf("%02d", 1:8))
  true_score <- paste0("sSCLK11_X", sprintf("%02d", 1:8))
  ar_labels <- paste0("aS", 1:7, 2:8)

  paste(c(
    paste0(true_score, " =~ 1*", observed),
    resid_fix_lines_31,
    paste0(true_score, " ~ 0*1"),
    paste0(true_score[2:8], " ~ ", ar_labels, "*", true_score[1:7])
  ), collapse = "\n")
}

sclk_ar_noRI_31 <- make_sclk_ar_noRI_31(resid_fix_lines_31)


# Das SCL-K11-Modell ohne Random Intercept schätzen.

fit_sclk_ar_noRI_31 <- lavaan.mi(
  model = sclk_ar_noRI_31,
  data = imp_list_31,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.y = FALSE
)


# Konvergenz, globale Modellpassung und mathematische Zulässigkeit prüfen.
# Da das Modell auswertbar und mathematisch zulässig war, wird dieselbe Modellform auf die ETMCQ-Subskalen angewendet.

print_mi_summary_if_complete(
  fit_sclk_ar_noRI_31,
  "SCL-K11 Single-Indicator-AR-Modell ohne Random Intercept"
)


# ETMCQ-Skalenwerte für univariate Single-Indicator-Modelle ohne Random Intercepts vorbereiten.

vars_32 <- c(
  paste0("TRUST_score_X", sprintf("%02d", 1:8)),
  paste0("MISTRUST_score_X", sprintf("%02d", 1:8)),
  paste0("CREDULITY_score_X", sprintf("%02d", 1:8))
)

imp_list_32 <- prepare_screening_data(vars_32)


# Reliabilitäten der ETMCQ-Subskalen festlegen.

rel_TRUST <- 0.81
rel_MISTRUST <- 0.66
rel_CREDULITY <- 0.81


# Varianzen der Skalenwerte und feste Messfehlervarianzen für jede Subskala berechnen.

obs_var_32 <- mean_observed_variances(imp_list_32)

err_var_TRUST_32 <- setNames(
  (1 - rel_TRUST) * obs_var_32[paste0("TRUST_score_X", sprintf("%02d", 1:8))],
  paste0("TRUST_score_X", sprintf("%02d", 1:8))
)

err_var_MISTRUST_32 <- setNames(
  (1 - rel_MISTRUST) * obs_var_32[paste0("MISTRUST_score_X", sprintf("%02d", 1:8))],
  paste0("MISTRUST_score_X", sprintf("%02d", 1:8))
)

err_var_CREDULITY_32 <- setNames(
  (1 - rel_CREDULITY) * obs_var_32[paste0("CREDULITY_score_X", sprintf("%02d", 1:8))],
  paste0("CREDULITY_score_X", sprintf("%02d", 1:8))
)


# lavaan-Syntax für die festgelegten Residualvarianzen jeder Subskala erzeugen.

resid_fix_TRUST_32 <- paste0(
  "  TRUST_score_X", sprintf("%02d", 1:8), " ~~ ",
  sprintf("%.10f", err_var_TRUST_32[paste0("TRUST_score_X", sprintf("%02d", 1:8))]),
  "*TRUST_score_X", sprintf("%02d", 1:8)
)

resid_fix_MISTRUST_32 <- paste0(
  "  MISTRUST_score_X", sprintf("%02d", 1:8), " ~~ ",
  sprintf("%.10f", err_var_MISTRUST_32[paste0("MISTRUST_score_X", sprintf("%02d", 1:8))]),
  "*MISTRUST_score_X", sprintf("%02d", 1:8)
)

resid_fix_CREDULITY_32 <- paste0(
  "  CREDULITY_score_X", sprintf("%02d", 1:8), " ~~ ",
  sprintf("%.10f", err_var_CREDULITY_32[paste0("CREDULITY_score_X", sprintf("%02d", 1:8))]),
  "*CREDULITY_score_X", sprintf("%02d", 1:8)
)


# Univariates Single-Indicator-AR-Modell für Trust ohne Random Intercept spezifizieren.

make_model_TRUST_32 <- function(resid_fix_TRUST_32) {
  observed <- paste0("TRUST_score_X", sprintf("%02d", 1:8))
  true_score <- paste0("sTRUST_X", sprintf("%02d", 1:8))
  ar_labels <- paste0("aT", 1:7, 2:8)

  paste(c(
    paste0(true_score, " =~ 1*", observed),
    resid_fix_TRUST_32,
    paste0(true_score, " ~ 0*1"),
    paste0(true_score[2:8], " ~ ", ar_labels, "*", true_score[1:7])
  ), collapse = "\n")
}

model_TRUST_32 <- make_model_TRUST_32(resid_fix_TRUST_32)


# Univariates Single-Indicator-AR-Modell für Mistrust ohne Random Intercept spezifizieren.

make_model_MISTRUST_32 <- function(resid_fix_MISTRUST_32) {
  observed <- paste0("MISTRUST_score_X", sprintf("%02d", 1:8))
  true_score <- paste0("sMISTRUST_X", sprintf("%02d", 1:8))
  ar_labels <- paste0("aM", 1:7, 2:8)

  paste(c(
    paste0(true_score, " =~ 1*", observed),
    resid_fix_MISTRUST_32,
    paste0(true_score, " ~ 0*1"),
    paste0(true_score[2:8], " ~ ", ar_labels, "*", true_score[1:7])
  ), collapse = "\n")
}

model_MISTRUST_32 <- make_model_MISTRUST_32(resid_fix_MISTRUST_32)


# Univariates Single-Indicator-AR-Modell für Credulity ohne Random Intercept spezifizieren.

make_model_CREDULITY_32 <- function(resid_fix_CREDULITY_32) {
  observed <- paste0("CREDULITY_score_X", sprintf("%02d", 1:8))
  true_score <- paste0("sCREDULITY_X", sprintf("%02d", 1:8))
  ar_labels <- paste0("aC", 1:7, 2:8)

  paste(c(
    paste0(true_score, " =~ 1*", observed),
    resid_fix_CREDULITY_32,
    paste0(true_score, " ~ 0*1"),
    paste0(true_score[2:8], " ~ ", ar_labels, "*", true_score[1:7])
  ), collapse = "\n")
}

model_CREDULITY_32 <- make_model_CREDULITY_32(resid_fix_CREDULITY_32)


# Die drei univariaten ETMCQ-Modelle ohne Random Intercepts schätzen.

fit_TRUST_32 <- lavaan.mi(
  model = model_TRUST_32,
  data = imp_list_32,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.y = FALSE
)

fit_MISTRUST_32 <- lavaan.mi(
  model = model_MISTRUST_32,
  data = imp_list_32,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.y = FALSE
)

fit_CREDULITY_32 <- lavaan.mi(
  model = model_CREDULITY_32,
  data = imp_list_32,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.y = FALSE
)


# Konvergenz, globale Modellpassung und mathematische Zulässigkeit prüfen.
# Da keine mathematisch zulässige ETMCQ-Modelllösung vorlag, wird kein Single-Indicator-Cross-Lagged-Modell ohne Random Intercepts aufgebaut.

print_mi_summary_if_complete(
  fit_TRUST_32,
  "Trust Single-Indicator-AR-Modell ohne Random Intercept"
)
print_mi_summary_if_complete(
  fit_MISTRUST_32,
  "Mistrust Single-Indicator-AR-Modell ohne Random Intercept"
)
print_mi_summary_if_complete(
  fit_CREDULITY_32,
  "Credulity Single-Indicator-AR-Modell ohne Random Intercept"
)
