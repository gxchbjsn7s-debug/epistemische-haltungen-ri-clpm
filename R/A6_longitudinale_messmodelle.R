# 06. Longitudinale ETMCQ-Messmodelle __________________________________________ ####

setwd(this.path::this.dir())


# Pakete und Hilfsfunktionen ----------------------------------------------------

suppressWarnings(suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(lavaan)
  library(lavaan.mi)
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


# Imputierte Daten laden --------------------------------------------------------

imp_list_file <- "imp_MAR_wide_completed_with_scores.rds"

if (!file.exists(imp_list_file)) {
  stop("imp_MAR_wide_completed_with_scores.rds fehlt. Bitte zuerst die Imputation ausführen.")
}

imp_list <- readRDS(imp_list_file)
to_num <- function(x) as.numeric(as.character(x))


# Vollständige Spezifikation über acht Messzeitpunkte ---------------------------

# Die vollständige Schätzung über sämtliche Imputationen wird wegen des hohen
# Rechenaufwands nicht ausgeführt. Die vorgesehene Spezifikation bleibt dokumentiert.

# trust_items_8 <- c("TRUST.001", "TRUST.002", "TRUST.012", "TRUST.013", "TRUST.018")
# mistrust_items_8 <- c("MISTRUST.009", "MISTRUST.014", "MISTRUST.015")
# credulity_items_8 <- c("CREDULITY.007", "CREDULITY.010", "CREDULITY.016", "CREDULITY.017")
#
# waves_8 <- sprintf("%02d", 1:8)
#
# etmcq_long_vars_8 <- unlist(lapply(waves_8, function(w) {
#   c(
#     paste0("X", w, ".ETMCQ.", trust_items_8),
#     paste0("X", w, ".ETMCQ.", mistrust_items_8),
#     paste0("X", w, ".ETMCQ.", credulity_items_8)
#   )
# }))
#
# imp_list_etmcq_8 <- lapply(imp_list, function(df) {
#   out <- df[, etmcq_long_vars_8, drop = FALSE]
#   out[] <- lapply(out, to_num)
#   out
# })
#
# make_etmcq_long_8 <- function(waves) {
#   blocks <- lapply(waves, function(w) {
#     trust_vars <- paste0("X", w, ".ETMCQ.", trust_items_8)
#     mistrust_vars <- paste0("X", w, ".ETMCQ.", mistrust_items_8)
#     credulity_vars <- paste0("X", w, ".ETMCQ.", credulity_items_8)
#
#     paste0(
#       "# Messzeitpunkt ", w, "\n",
#       "trust_w", w, " =~ ", paste(trust_vars, collapse = " + "), "\n",
#       "mistrust_w", w, " =~ ", paste(mistrust_vars, collapse = " + "), "\n",
#       "credulity_w", w, " =~ ", paste(credulity_vars, collapse = " + "), "\n\n",
#       "# Residualkovarianzen innerhalb des Messzeitpunkts\n",
#       trust_vars[1], " ~~ ", trust_vars[2], "\n",
#       trust_vars[3], " ~~ ", trust_vars[4], "\n",
#       mistrust_vars[2], " ~~ ", mistrust_vars[3], "\n",
#       credulity_vars[2], " ~~ ", credulity_vars[4]
#     )
#   })
#
#   paste(blocks, collapse = "\n\n")
# }
#
# model_etmcq_8 <- make_etmcq_long_8(waves_8)
#
# fit_etmcq_8 <- cfa.mi(
#   model = model_etmcq_8,
#   data = imp_list_etmcq_8,
#   estimator = "MLR",
#   std.lv = TRUE,
#   auto.cov.lv.x = TRUE
# )
#
# summary_mi(
#   fit_etmcq_8,
#   fit.measures = TRUE,
#   standardized = TRUE
# )


# Diagnostische Spezifikationen vorbereiten ------------------------------------

# Wegen des hohen Rechenaufwands werden die folgenden diagnostischen Modelle mit
# einer reduzierten Zahl imputierter Datensätze geschätzt.

trust_items <- c("TRUST.001", "TRUST.002", "TRUST.012", "TRUST.013", "TRUST.018")
mistrust_items <- c("MISTRUST.009", "MISTRUST.014", "MISTRUST.015")
credulity_items <- c("CREDULITY.007", "CREDULITY.010", "CREDULITY.016", "CREDULITY.017")

waves_analysis <- sprintf("%02d", 1:8)

etmcq_long_vars_analysis <- unlist(lapply(waves_analysis, function(w) {
  c(
    paste0("X", w, ".ETMCQ.", trust_items),
    paste0("X", w, ".ETMCQ.", mistrust_items),
    paste0("X", w, ".ETMCQ.", credulity_items)
  )
}))

imp_list_etmcq_analysis <- lapply(imp_list[1:5], function(df) {
  out <- df[, etmcq_long_vars_analysis, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})

make_etmcq_long_base <- function(waves) {
  measurement_blocks <- lapply(waves, function(w) {
    trust_vars <- paste0("X", w, ".ETMCQ.", trust_items)
    mistrust_vars <- paste0("X", w, ".ETMCQ.", mistrust_items)
    credulity_vars <- paste0("X", w, ".ETMCQ.", credulity_items)

    paste0(
      "# Messzeitpunkt ", w, "\n",
      "trust_w", w, " =~ ", paste(trust_vars, collapse = " + "), "\n",
      "mistrust_w", w, " =~ ", paste(mistrust_vars, collapse = " + "), "\n",
      "credulity_w", w, " =~ ", paste(credulity_vars, collapse = " + "), "\n\n",
      "# Latente Kovarianzen innerhalb des Messzeitpunkts\n",
      "trust_w", w, " ~~ mistrust_w", w, "\n",
      "trust_w", w, " ~~ credulity_w", w, "\n",
      "mistrust_w", w, " ~~ credulity_w", w, "\n\n",
      "# Residualkovarianzen innerhalb des Messzeitpunkts\n",
      trust_vars[1], " ~~ ", trust_vars[2], "\n",
      trust_vars[3], " ~~ ", trust_vars[4], "\n",
      mistrust_vars[2], " ~~ ", mistrust_vars[3], "\n",
      credulity_vars[2], " ~~ ", credulity_vars[4]
    )
  })

  adjacent_residual_blocks <- lapply(seq_len(length(waves) - 1), function(i) {
    w1 <- waves[i]
    w2 <- waves[i + 1]

    vars_w1 <- c(
      paste0("X", w1, ".ETMCQ.", trust_items),
      paste0("X", w1, ".ETMCQ.", mistrust_items),
      paste0("X", w1, ".ETMCQ.", credulity_items)
    )
    vars_w2 <- c(
      paste0("X", w2, ".ETMCQ.", trust_items),
      paste0("X", w2, ".ETMCQ.", mistrust_items),
      paste0("X", w2, ".ETMCQ.", credulity_items)
    )

    paste0(
      "# Residualkovarianzen desselben Items zwischen Messzeitpunkt ", w1, " und ", w2, "\n",
      paste0(vars_w1, " ~~ ", vars_w2, collapse = "\n")
    )
  })

  paste(c(measurement_blocks, adjacent_residual_blocks), collapse = "\n\n")
}

make_adjacent_latent_covariances <- function(waves) {
  blocks <- lapply(seq_len(length(waves) - 1), function(i) {
    w1 <- waves[i]
    w2 <- waves[i + 1]

    paste0(
      "# Benachbarte latente Kovarianzen desselben Konstrukts\n",
      "trust_w", w1, " ~~ trust_w", w2, "\n",
      "mistrust_w", w1, " ~~ mistrust_w", w2, "\n",
      "credulity_w", w1, " ~~ credulity_w", w2
    )
  })

  paste(blocks, collapse = "\n\n")
}

model_etmcq_base <- make_etmcq_long_base(waves_analysis)
model_etmcq_adjacent <- paste(
  model_etmcq_base,
  make_adjacent_latent_covariances(waves_analysis),
  sep = "\n\n"
)


# Modell ohne messzeitpunktübergreifende latente Kovarianzen -------------------

fit_etmcq_restricted <- cfa.mi(
  model = model_etmcq_base,
  data = imp_list_etmcq_analysis,
  estimator = "MLR",
  std.lv = TRUE,
  auto.cov.lv.x = FALSE
)

summary_mi(
  fit_etmcq_restricted,
  fit.measures = TRUE,
  standardized = TRUE
)


# Modell mit benachbarten latenten Kovarianzen ---------------------------------

# Die globale Modellpassung war nicht hinreichend. Daher werden zusätzlich
# Kovarianzen desselben latenten Faktors zwischen benachbarten Messzeitpunkten zugelassen.

fit_etmcq_adjacent <- cfa.mi(
  model = model_etmcq_adjacent,
  data = imp_list_etmcq_analysis,
  estimator = "MLR",
  std.lv = TRUE,
  auto.cov.lv.x = FALSE
)

summary_mi(
  fit_etmcq_adjacent,
  fit.measures = TRUE,
  standardized = TRUE
)


# Modell mit frei geschätzten latenten Kovarianzen -----------------------------

# Die globale Modellpassung war weiterhin nicht hinreichend, und in einzelnen
# imputierten Datensätzen traten Hinweise auf mathematisch unzulässige Lösungen auf.
# Daher wird die latente Kovarianzstruktur weiter gelockert.

fit_etmcq_free <- cfa.mi(
  model = model_etmcq_base,
  data = imp_list_etmcq_analysis,
  estimator = "MLR",
  std.lv = TRUE,
  auto.cov.lv.x = TRUE
)

summary_mi(
  fit_etmcq_free,
  fit.measures = TRUE,
  standardized = TRUE
)


# Entscheidung -----------------------------------------------------------------

# Das Modell konvergierte, die Modelllösung war jedoch mathematisch unzulässig.
# Daher wird die longitudinale Itemstruktur nicht für die weiteren Analysen verwendet.
