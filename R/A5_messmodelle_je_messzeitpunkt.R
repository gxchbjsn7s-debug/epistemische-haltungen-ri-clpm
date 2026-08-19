# A.5 Messmodelle je Messzeitpunkt
# Arbeitsverzeichnis auf den Speicherort dieses Skripts setzen.

setwd(this.path::this.dir())


# Benötigte Pakete und Hilfsfunktionen für die gepoolten Modellschätzungen laden.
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

suppress_lavaan_observed_info <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      msg <- conditionMessage(w)
      if (grepl("observed.information for ALL test statistics is set to h1", msg, fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

summary_mi <- function(object, ...) {
  suppress_lavaan_observed_info(summary(object, ...))
}

fit_row <- function(fit, model) {
  fm <- suppress_lavaan_observed_info(
    fitMeasures(fit, fit.measures = "all", fm.args = list(rmsea.ci.level = 0.90))
  )

  data.frame(
    model = model,
    chisq = as.numeric(fm[["chisq.scaled"]]),
    df = as.numeric(fm[["df.scaled"]]),
    pvalue = as.numeric(fm[["pvalue.scaled"]]),
    cfi = as.numeric(fm[["cfi.robust"]]),
    rmsea = as.numeric(fm[["rmsea.robust"]]),
    srmr = as.numeric(fm[["srmr"]])
  )
}



# Die imputierten Datensätze laden und die Itemvariablen numerisch aufbereiten.
imp_list_file <- "imp_MAR_wide_completed_with_scores.rds"

if (!file.exists(imp_list_file)) {
  stop("imp_MAR_wide_completed_with_scores.rds fehlt. Bitte zuerst die Imputation laufen lassen.")
}

imp_list <- readRDS(imp_list_file)

imputation_scope <- paste0("acht Messzeitpunkte (T01 bis T08), ", length(imp_list), " imputierte Datensätze")

to_num <- function(x) as.numeric(as.character(x))


# Die dreifaktorielle ETMCQ-Messstruktur am ersten Messzeitpunkt schätzen. Dieselbe Struktur wird anschließend an den weiteren Messzeitpunkten geprüft.


etmcq_w1_vars <- c(
  "X01.ETMCQ.TRUST.001",
  "X01.ETMCQ.TRUST.002",
  "X01.ETMCQ.TRUST.012",
  "X01.ETMCQ.TRUST.013",
  "X01.ETMCQ.TRUST.018",
  "X01.ETMCQ.MISTRUST.009",
  "X01.ETMCQ.MISTRUST.014",
  "X01.ETMCQ.MISTRUST.015",
  "X01.ETMCQ.CREDULITY.007",
  "X01.ETMCQ.CREDULITY.010",
  "X01.ETMCQ.CREDULITY.016",
  "X01.ETMCQ.CREDULITY.017"
)

imp_list_etmcq_w1 <- lapply(imp_list, function(df) {
  out <- df[, etmcq_w1_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_etmcq_w1_nolte <- '
  trust =~ 
    X01.ETMCQ.TRUST.001 +
    X01.ETMCQ.TRUST.002 +
    X01.ETMCQ.TRUST.012 +
    X01.ETMCQ.TRUST.013 +
    X01.ETMCQ.TRUST.018

  mistrust =~ 
    X01.ETMCQ.MISTRUST.009 +
    X01.ETMCQ.MISTRUST.014 +
    X01.ETMCQ.MISTRUST.015

  credulity =~ 
    X01.ETMCQ.CREDULITY.007 +
    X01.ETMCQ.CREDULITY.010 +
    X01.ETMCQ.CREDULITY.016 +
    X01.ETMCQ.CREDULITY.017

  X01.ETMCQ.TRUST.001 ~~ X01.ETMCQ.TRUST.002
  X01.ETMCQ.TRUST.012 ~~ X01.ETMCQ.TRUST.013
  X01.ETMCQ.MISTRUST.014 ~~ X01.ETMCQ.MISTRUST.015
  X01.ETMCQ.CREDULITY.010 ~~ X01.ETMCQ.CREDULITY.017
'

fit_cfa_etmcq_w1_nolte <- cfa.mi(
  model = cfa_etmcq_w1_nolte,
  data = imp_list_etmcq_w1,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_etmcq_w1_nolte,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dieselbe dreifaktorielle ETMCQ-Messstruktur am zweiten Messzeitpunkt schätzen.

etmcq_w2_vars <- c(
  "X02.ETMCQ.TRUST.001",
  "X02.ETMCQ.TRUST.002",
  "X02.ETMCQ.TRUST.012",
  "X02.ETMCQ.TRUST.013",
  "X02.ETMCQ.TRUST.018",
  "X02.ETMCQ.MISTRUST.009",
  "X02.ETMCQ.MISTRUST.014",
  "X02.ETMCQ.MISTRUST.015",
  "X02.ETMCQ.CREDULITY.007",
  "X02.ETMCQ.CREDULITY.010",
  "X02.ETMCQ.CREDULITY.016",
  "X02.ETMCQ.CREDULITY.017"
)

imp_list_etmcq_w2 <- lapply(imp_list, function(df) {
  out <- df[, etmcq_w2_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_etmcq_w2_nolte <- '
  trust =~ 
    X02.ETMCQ.TRUST.001 +
    X02.ETMCQ.TRUST.002 +
    X02.ETMCQ.TRUST.012 +
    X02.ETMCQ.TRUST.013 +
    X02.ETMCQ.TRUST.018

  mistrust =~ 
    X02.ETMCQ.MISTRUST.009 +
    X02.ETMCQ.MISTRUST.014 +
    X02.ETMCQ.MISTRUST.015

  credulity =~ 
    X02.ETMCQ.CREDULITY.007 +
    X02.ETMCQ.CREDULITY.010 +
    X02.ETMCQ.CREDULITY.016 +
    X02.ETMCQ.CREDULITY.017

  X02.ETMCQ.TRUST.001 ~~ X02.ETMCQ.TRUST.002
  X02.ETMCQ.TRUST.012 ~~ X02.ETMCQ.TRUST.013
  X02.ETMCQ.MISTRUST.014 ~~ X02.ETMCQ.MISTRUST.015
  X02.ETMCQ.CREDULITY.010 ~~ X02.ETMCQ.CREDULITY.017
'

fit_cfa_etmcq_w2_nolte <- cfa.mi(
  model = cfa_etmcq_w2_nolte,
  data = imp_list_etmcq_w2,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_etmcq_w2_nolte,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dieselbe dreifaktorielle ETMCQ-Messstruktur am dritten Messzeitpunkt schätzen.

etmcq_w3_vars <- c(
  "X03.ETMCQ.TRUST.001",
  "X03.ETMCQ.TRUST.002",
  "X03.ETMCQ.TRUST.012",
  "X03.ETMCQ.TRUST.013",
  "X03.ETMCQ.TRUST.018",
  "X03.ETMCQ.MISTRUST.009",
  "X03.ETMCQ.MISTRUST.014",
  "X03.ETMCQ.MISTRUST.015",
  "X03.ETMCQ.CREDULITY.007",
  "X03.ETMCQ.CREDULITY.010",
  "X03.ETMCQ.CREDULITY.016",
  "X03.ETMCQ.CREDULITY.017"
)

imp_list_etmcq_w3 <- lapply(imp_list, function(df) {
  out <- df[, etmcq_w3_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_etmcq_w3_nolte <- '
  trust =~ 
    X03.ETMCQ.TRUST.001 +
    X03.ETMCQ.TRUST.002 +
    X03.ETMCQ.TRUST.012 +
    X03.ETMCQ.TRUST.013 +
    X03.ETMCQ.TRUST.018

  mistrust =~ 
    X03.ETMCQ.MISTRUST.009 +
    X03.ETMCQ.MISTRUST.014 +
    X03.ETMCQ.MISTRUST.015

  credulity =~ 
    X03.ETMCQ.CREDULITY.007 +
    X03.ETMCQ.CREDULITY.010 +
    X03.ETMCQ.CREDULITY.016 +
    X03.ETMCQ.CREDULITY.017

  X03.ETMCQ.TRUST.001 ~~ X03.ETMCQ.TRUST.002
  X03.ETMCQ.TRUST.012 ~~ X03.ETMCQ.TRUST.013
  X03.ETMCQ.MISTRUST.014 ~~ X03.ETMCQ.MISTRUST.015
  X03.ETMCQ.CREDULITY.010 ~~ X03.ETMCQ.CREDULITY.017
'

fit_cfa_etmcq_w3_nolte <- cfa.mi(
  model = cfa_etmcq_w3_nolte,
  data = imp_list_etmcq_w3,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_etmcq_w3_nolte,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dieselbe dreifaktorielle ETMCQ-Messstruktur am vierten Messzeitpunkt schätzen.

etmcq_w4_vars <- c(
  "X04.ETMCQ.TRUST.001",
  "X04.ETMCQ.TRUST.002",
  "X04.ETMCQ.TRUST.012",
  "X04.ETMCQ.TRUST.013",
  "X04.ETMCQ.TRUST.018",
  "X04.ETMCQ.MISTRUST.009",
  "X04.ETMCQ.MISTRUST.014",
  "X04.ETMCQ.MISTRUST.015",
  "X04.ETMCQ.CREDULITY.007",
  "X04.ETMCQ.CREDULITY.010",
  "X04.ETMCQ.CREDULITY.016",
  "X04.ETMCQ.CREDULITY.017"
)

imp_list_etmcq_w4 <- lapply(imp_list, function(df) {
  out <- df[, etmcq_w4_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_etmcq_w4_nolte <- '
  trust =~ 
    X04.ETMCQ.TRUST.001 +
    X04.ETMCQ.TRUST.002 +
    X04.ETMCQ.TRUST.012 +
    X04.ETMCQ.TRUST.013 +
    X04.ETMCQ.TRUST.018

  mistrust =~ 
    X04.ETMCQ.MISTRUST.009 +
    X04.ETMCQ.MISTRUST.014 +
    X04.ETMCQ.MISTRUST.015

  credulity =~ 
    X04.ETMCQ.CREDULITY.007 +
    X04.ETMCQ.CREDULITY.010 +
    X04.ETMCQ.CREDULITY.016 +
    X04.ETMCQ.CREDULITY.017

  X04.ETMCQ.TRUST.001 ~~ X04.ETMCQ.TRUST.002
  X04.ETMCQ.TRUST.012 ~~ X04.ETMCQ.TRUST.013
  X04.ETMCQ.MISTRUST.014 ~~ X04.ETMCQ.MISTRUST.015
  X04.ETMCQ.CREDULITY.010 ~~ X04.ETMCQ.CREDULITY.017
'

fit_cfa_etmcq_w4_nolte <- cfa.mi(
  model = cfa_etmcq_w4_nolte,
  data = imp_list_etmcq_w4,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_etmcq_w4_nolte,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dieselbe dreifaktorielle ETMCQ-Messstruktur am fünften Messzeitpunkt schätzen.

etmcq_w5_vars <- c(
  "X05.ETMCQ.TRUST.001",
  "X05.ETMCQ.TRUST.002",
  "X05.ETMCQ.TRUST.012",
  "X05.ETMCQ.TRUST.013",
  "X05.ETMCQ.TRUST.018",
  "X05.ETMCQ.MISTRUST.009",
  "X05.ETMCQ.MISTRUST.014",
  "X05.ETMCQ.MISTRUST.015",
  "X05.ETMCQ.CREDULITY.007",
  "X05.ETMCQ.CREDULITY.010",
  "X05.ETMCQ.CREDULITY.016",
  "X05.ETMCQ.CREDULITY.017"
)

imp_list_etmcq_w5 <- lapply(imp_list, function(df) {
  out <- df[, etmcq_w5_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_etmcq_w5_nolte <- '
  trust =~ 
    X05.ETMCQ.TRUST.001 +
    X05.ETMCQ.TRUST.002 +
    X05.ETMCQ.TRUST.012 +
    X05.ETMCQ.TRUST.013 +
    X05.ETMCQ.TRUST.018

  mistrust =~ 
    X05.ETMCQ.MISTRUST.009 +
    X05.ETMCQ.MISTRUST.014 +
    X05.ETMCQ.MISTRUST.015

  credulity =~ 
    X05.ETMCQ.CREDULITY.007 +
    X05.ETMCQ.CREDULITY.010 +
    X05.ETMCQ.CREDULITY.016 +
    X05.ETMCQ.CREDULITY.017

  X05.ETMCQ.TRUST.001 ~~ X05.ETMCQ.TRUST.002
  X05.ETMCQ.TRUST.012 ~~ X05.ETMCQ.TRUST.013
  X05.ETMCQ.MISTRUST.014 ~~ X05.ETMCQ.MISTRUST.015
  X05.ETMCQ.CREDULITY.010 ~~ X05.ETMCQ.CREDULITY.017
'

fit_cfa_etmcq_w5_nolte <- cfa.mi(
  model = cfa_etmcq_w5_nolte,
  data = imp_list_etmcq_w5,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_etmcq_w5_nolte,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dieselbe dreifaktorielle ETMCQ-Messstruktur am sechsten Messzeitpunkt schätzen.

etmcq_w6_vars <- c(
  "X06.ETMCQ.TRUST.001",
  "X06.ETMCQ.TRUST.002",
  "X06.ETMCQ.TRUST.012",
  "X06.ETMCQ.TRUST.013",
  "X06.ETMCQ.TRUST.018",
  "X06.ETMCQ.MISTRUST.009",
  "X06.ETMCQ.MISTRUST.014",
  "X06.ETMCQ.MISTRUST.015",
  "X06.ETMCQ.CREDULITY.007",
  "X06.ETMCQ.CREDULITY.010",
  "X06.ETMCQ.CREDULITY.016",
  "X06.ETMCQ.CREDULITY.017"
)

imp_list_etmcq_w6 <- lapply(imp_list, function(df) {
  out <- df[, etmcq_w6_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_etmcq_w6_nolte <- '
  trust =~ 
    X06.ETMCQ.TRUST.001 +
    X06.ETMCQ.TRUST.002 +
    X06.ETMCQ.TRUST.012 +
    X06.ETMCQ.TRUST.013 +
    X06.ETMCQ.TRUST.018

  mistrust =~ 
    X06.ETMCQ.MISTRUST.009 +
    X06.ETMCQ.MISTRUST.014 +
    X06.ETMCQ.MISTRUST.015

  credulity =~ 
    X06.ETMCQ.CREDULITY.007 +
    X06.ETMCQ.CREDULITY.010 +
    X06.ETMCQ.CREDULITY.016 +
    X06.ETMCQ.CREDULITY.017

  X06.ETMCQ.TRUST.001 ~~ X06.ETMCQ.TRUST.002
  X06.ETMCQ.TRUST.012 ~~ X06.ETMCQ.TRUST.013
  X06.ETMCQ.MISTRUST.014 ~~ X06.ETMCQ.MISTRUST.015
  X06.ETMCQ.CREDULITY.010 ~~ X06.ETMCQ.CREDULITY.017
'

fit_cfa_etmcq_w6_nolte <- cfa.mi(
  model = cfa_etmcq_w6_nolte,
  data = imp_list_etmcq_w6,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_etmcq_w6_nolte,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dieselbe dreifaktorielle ETMCQ-Messstruktur am siebten Messzeitpunkt schätzen.

etmcq_w7_vars <- c(
  "X07.ETMCQ.TRUST.001",
  "X07.ETMCQ.TRUST.002",
  "X07.ETMCQ.TRUST.012",
  "X07.ETMCQ.TRUST.013",
  "X07.ETMCQ.TRUST.018",
  "X07.ETMCQ.MISTRUST.009",
  "X07.ETMCQ.MISTRUST.014",
  "X07.ETMCQ.MISTRUST.015",
  "X07.ETMCQ.CREDULITY.007",
  "X07.ETMCQ.CREDULITY.010",
  "X07.ETMCQ.CREDULITY.016",
  "X07.ETMCQ.CREDULITY.017"
)

imp_list_etmcq_w7 <- lapply(imp_list, function(df) {
  out <- df[, etmcq_w7_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_etmcq_w7_nolte <- '
  trust =~ 
    X07.ETMCQ.TRUST.001 +
    X07.ETMCQ.TRUST.002 +
    X07.ETMCQ.TRUST.012 +
    X07.ETMCQ.TRUST.013 +
    X07.ETMCQ.TRUST.018

  mistrust =~ 
    X07.ETMCQ.MISTRUST.009 +
    X07.ETMCQ.MISTRUST.014 +
    X07.ETMCQ.MISTRUST.015

  credulity =~ 
    X07.ETMCQ.CREDULITY.007 +
    X07.ETMCQ.CREDULITY.010 +
    X07.ETMCQ.CREDULITY.016 +
    X07.ETMCQ.CREDULITY.017

  X07.ETMCQ.TRUST.001 ~~ X07.ETMCQ.TRUST.002
  X07.ETMCQ.TRUST.012 ~~ X07.ETMCQ.TRUST.013
  X07.ETMCQ.MISTRUST.014 ~~ X07.ETMCQ.MISTRUST.015
  X07.ETMCQ.CREDULITY.010 ~~ X07.ETMCQ.CREDULITY.017
'

fit_cfa_etmcq_w7_nolte <- cfa.mi(
  model = cfa_etmcq_w7_nolte,
  data = imp_list_etmcq_w7,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_etmcq_w7_nolte,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dieselbe dreifaktorielle ETMCQ-Messstruktur am achten Messzeitpunkt schätzen.

etmcq_w8_vars <- c(
  "X08.ETMCQ.TRUST.001",
  "X08.ETMCQ.TRUST.002",
  "X08.ETMCQ.TRUST.012",
  "X08.ETMCQ.TRUST.013",
  "X08.ETMCQ.TRUST.018",
  "X08.ETMCQ.MISTRUST.009",
  "X08.ETMCQ.MISTRUST.014",
  "X08.ETMCQ.MISTRUST.015",
  "X08.ETMCQ.CREDULITY.007",
  "X08.ETMCQ.CREDULITY.010",
  "X08.ETMCQ.CREDULITY.016",
  "X08.ETMCQ.CREDULITY.017"
)

imp_list_etmcq_w8 <- lapply(imp_list, function(df) {
  out <- df[, etmcq_w8_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_etmcq_w8_nolte <- '
  trust =~ 
    X08.ETMCQ.TRUST.001 +
    X08.ETMCQ.TRUST.002 +
    X08.ETMCQ.TRUST.012 +
    X08.ETMCQ.TRUST.013 +
    X08.ETMCQ.TRUST.018

  mistrust =~ 
    X08.ETMCQ.MISTRUST.009 +
    X08.ETMCQ.MISTRUST.014 +
    X08.ETMCQ.MISTRUST.015

  credulity =~ 
    X08.ETMCQ.CREDULITY.007 +
    X08.ETMCQ.CREDULITY.010 +
    X08.ETMCQ.CREDULITY.016 +
    X08.ETMCQ.CREDULITY.017

  X08.ETMCQ.TRUST.001 ~~ X08.ETMCQ.TRUST.002
  X08.ETMCQ.TRUST.012 ~~ X08.ETMCQ.TRUST.013
  X08.ETMCQ.MISTRUST.014 ~~ X08.ETMCQ.MISTRUST.015
  X08.ETMCQ.CREDULITY.010 ~~ X08.ETMCQ.CREDULITY.017
'

fit_cfa_etmcq_w8_nolte <- cfa.mi(
  model = cfa_etmcq_w8_nolte,
  data = imp_list_etmcq_w8,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_etmcq_w8_nolte,
  fit.measures = TRUE,
  standardized = TRUE
)



# Die ETMCQ-Modelle konvergierten und ergaben keine Hinweise auf mathematisch unzulässige Modelllösungen. Da ihre globale Modellpassung hinreichend war, wird die Messstruktur longitudinal geprüft.
cfa_fit_etmcq <- dplyr::bind_rows(
  fit_row(fit_cfa_etmcq_w1_nolte, "fit_cfa_etmcq_w1_nolte"),
  fit_row(fit_cfa_etmcq_w2_nolte, "fit_cfa_etmcq_w2_nolte"),
  fit_row(fit_cfa_etmcq_w3_nolte, "fit_cfa_etmcq_w3_nolte"),
  fit_row(fit_cfa_etmcq_w4_nolte, "fit_cfa_etmcq_w4_nolte"),
  fit_row(fit_cfa_etmcq_w5_nolte, "fit_cfa_etmcq_w5_nolte"),
  fit_row(fit_cfa_etmcq_w6_nolte, "fit_cfa_etmcq_w6_nolte"),
  fit_row(fit_cfa_etmcq_w7_nolte, "fit_cfa_etmcq_w7_nolte"),
  fit_row(fit_cfa_etmcq_w8_nolte, "fit_cfa_etmcq_w8_nolte")
)

# Ergänzend ein Ein-Faktor-Modell der SCL-K11 am ersten Messzeitpunkt schätzen. Dieselbe Struktur wird anschließend an den weiteren Messzeitpunkten geprüft.

sclk11_w1_vars <- paste0("X01.SCLK11.", sprintf("%03d", 1:11))

imp_list_sclk11_w1 <- lapply(imp_list, function(df) {
  out <- df[, sclk11_w1_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_sclk11_w1_1f <- '
  sclk11 =~ 
    X01.SCLK11.001 +
    X01.SCLK11.002 +
    X01.SCLK11.003 +
    X01.SCLK11.004 +
    X01.SCLK11.005 +
    X01.SCLK11.006 +
    X01.SCLK11.007 +
    X01.SCLK11.008 +
    X01.SCLK11.009 +
    X01.SCLK11.010 +
    X01.SCLK11.011
'

fit_cfa_sclk11_w1_1f <- cfa.mi(
  model = cfa_sclk11_w1_1f,
  data = imp_list_sclk11_w1,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_sclk11_w1_1f,
  fit.measures = TRUE,
  standardized = TRUE
)


# Dasselbe SCL-K11-Ein-Faktor-Modell am zweiten Messzeitpunkt schätzen.

sclk11_w2_vars <- paste0("X02.SCLK11.", sprintf("%03d", 1:11))

imp_list_sclk11_w2 <- lapply(imp_list, function(df) {
  out <- df[, sclk11_w2_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_sclk11_w2_1f <- '
  sclk11 =~ 
    X02.SCLK11.001 +
    X02.SCLK11.002 +
    X02.SCLK11.003 +
    X02.SCLK11.004 +
    X02.SCLK11.005 +
    X02.SCLK11.006 +
    X02.SCLK11.007 +
    X02.SCLK11.008 +
    X02.SCLK11.009 +
    X02.SCLK11.010 +
    X02.SCLK11.011
'

fit_cfa_sclk11_w2_1f <- cfa.mi(
  model = cfa_sclk11_w2_1f,
  data = imp_list_sclk11_w2,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_sclk11_w2_1f,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dasselbe SCL-K11-Ein-Faktor-Modell am dritten Messzeitpunkt schätzen.

sclk11_w3_vars <- paste0("X03.SCLK11.", sprintf("%03d", 1:11))

imp_list_sclk11_w3 <- lapply(imp_list, function(df) {
  out <- df[, sclk11_w3_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_sclk11_w3_1f <- '
  sclk11 =~ 
    X03.SCLK11.001 +
    X03.SCLK11.002 +
    X03.SCLK11.003 +
    X03.SCLK11.004 +
    X03.SCLK11.005 +
    X03.SCLK11.006 +
    X03.SCLK11.007 +
    X03.SCLK11.008 +
    X03.SCLK11.009 +
    X03.SCLK11.010 +
    X03.SCLK11.011
'

fit_cfa_sclk11_w3_1f <- cfa.mi(
  model = cfa_sclk11_w3_1f,
  data = imp_list_sclk11_w3,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_sclk11_w3_1f,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dasselbe SCL-K11-Ein-Faktor-Modell am vierten Messzeitpunkt schätzen.

sclk11_w4_vars <- paste0("X04.SCLK11.", sprintf("%03d", 1:11))

imp_list_sclk11_w4 <- lapply(imp_list, function(df) {
  out <- df[, sclk11_w4_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_sclk11_w4_1f <- '
  sclk11 =~ 
    X04.SCLK11.001 +
    X04.SCLK11.002 +
    X04.SCLK11.003 +
    X04.SCLK11.004 +
    X04.SCLK11.005 +
    X04.SCLK11.006 +
    X04.SCLK11.007 +
    X04.SCLK11.008 +
    X04.SCLK11.009 +
    X04.SCLK11.010 +
    X04.SCLK11.011
'

fit_cfa_sclk11_w4_1f <- cfa.mi(
  model = cfa_sclk11_w4_1f,
  data = imp_list_sclk11_w4,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_sclk11_w4_1f,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dasselbe SCL-K11-Ein-Faktor-Modell am fünften Messzeitpunkt schätzen.

sclk11_w5_vars <- paste0("X05.SCLK11.", sprintf("%03d", 1:11))

imp_list_sclk11_w5 <- lapply(imp_list, function(df) {
  out <- df[, sclk11_w5_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_sclk11_w5_1f <- '
  sclk11 =~ 
    X05.SCLK11.001 +
    X05.SCLK11.002 +
    X05.SCLK11.003 +
    X05.SCLK11.004 +
    X05.SCLK11.005 +
    X05.SCLK11.006 +
    X05.SCLK11.007 +
    X05.SCLK11.008 +
    X05.SCLK11.009 +
    X05.SCLK11.010 +
    X05.SCLK11.011
'

fit_cfa_sclk11_w5_1f <- cfa.mi(
  model = cfa_sclk11_w5_1f,
  data = imp_list_sclk11_w5,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_sclk11_w5_1f,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dasselbe SCL-K11-Ein-Faktor-Modell am sechsten Messzeitpunkt schätzen.

sclk11_w6_vars <- paste0("X06.SCLK11.", sprintf("%03d", 1:11))

imp_list_sclk11_w6 <- lapply(imp_list, function(df) {
  out <- df[, sclk11_w6_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_sclk11_w6_1f <- '
  sclk11 =~ 
    X06.SCLK11.001 +
    X06.SCLK11.002 +
    X06.SCLK11.003 +
    X06.SCLK11.004 +
    X06.SCLK11.005 +
    X06.SCLK11.006 +
    X06.SCLK11.007 +
    X06.SCLK11.008 +
    X06.SCLK11.009 +
    X06.SCLK11.010 +
    X06.SCLK11.011
'

fit_cfa_sclk11_w6_1f <- cfa.mi(
  model = cfa_sclk11_w6_1f,
  data = imp_list_sclk11_w6,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_sclk11_w6_1f,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dasselbe SCL-K11-Ein-Faktor-Modell am siebten Messzeitpunkt schätzen.

sclk11_w7_vars <- paste0("X07.SCLK11.", sprintf("%03d", 1:11))

imp_list_sclk11_w7 <- lapply(imp_list, function(df) {
  out <- df[, sclk11_w7_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_sclk11_w7_1f <- '
  sclk11 =~ 
    X07.SCLK11.001 +
    X07.SCLK11.002 +
    X07.SCLK11.003 +
    X07.SCLK11.004 +
    X07.SCLK11.005 +
    X07.SCLK11.006 +
    X07.SCLK11.007 +
    X07.SCLK11.008 +
    X07.SCLK11.009 +
    X07.SCLK11.010 +
    X07.SCLK11.011
'

fit_cfa_sclk11_w7_1f <- cfa.mi(
  model = cfa_sclk11_w7_1f,
  data = imp_list_sclk11_w7,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_sclk11_w7_1f,
  fit.measures = TRUE,
  standardized = TRUE
)



# Dasselbe SCL-K11-Ein-Faktor-Modell am achten Messzeitpunkt schätzen.

sclk11_w8_vars <- paste0("X08.SCLK11.", sprintf("%03d", 1:11))

imp_list_sclk11_w8 <- lapply(imp_list, function(df) {
  out <- df[, sclk11_w8_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

cfa_sclk11_w8_1f <- '
  sclk11 =~ 
    X08.SCLK11.001 +
    X08.SCLK11.002 +
    X08.SCLK11.003 +
    X08.SCLK11.004 +
    X08.SCLK11.005 +
    X08.SCLK11.006 +
    X08.SCLK11.007 +
    X08.SCLK11.008 +
    X08.SCLK11.009 +
    X08.SCLK11.010 +
    X08.SCLK11.011
'

fit_cfa_sclk11_w8_1f <- cfa.mi(
  model = cfa_sclk11_w8_1f,
  data = imp_list_sclk11_w8,
  estimator = "MLR",
  std.lv = TRUE
)

summary_mi(
  fit_cfa_sclk11_w8_1f,
  fit.measures = TRUE,
  standardized = TRUE
)



# Die SCL-K11-Ein-Faktor-Modelle konvergierten und ergaben keine Hinweise auf mathematisch unzulässige Modelllösungen. Da die globale Modellpassung nicht hinreichend war, wird kein longitudinales latentes SCL-K11-Itemmodell aufgebaut.
cfa_fit_sclk11_1f <- dplyr::bind_rows(
  fit_row(fit_cfa_sclk11_w1_1f, "fit_cfa_sclk11_w1_1f"),
  fit_row(fit_cfa_sclk11_w2_1f, "fit_cfa_sclk11_w2_1f"),
  fit_row(fit_cfa_sclk11_w3_1f, "fit_cfa_sclk11_w3_1f"),
  fit_row(fit_cfa_sclk11_w4_1f, "fit_cfa_sclk11_w4_1f"),
  fit_row(fit_cfa_sclk11_w5_1f, "fit_cfa_sclk11_w5_1f"),
  fit_row(fit_cfa_sclk11_w6_1f, "fit_cfa_sclk11_w6_1f"),
  fit_row(fit_cfa_sclk11_w7_1f, "fit_cfa_sclk11_w7_1f"),
  fit_row(fit_cfa_sclk11_w8_1f, "fit_cfa_sclk11_w8_1f")
)
