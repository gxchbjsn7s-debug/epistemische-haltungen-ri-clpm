# Arbeitsumgebung -------------------------------------------------------------

# 09. Manifeste multivariate RI-CLPM-Modelle ___________________________________________________ ####

setwd(this.path::this.dir())


# Pakete und Hilfsfunktion ----------------------------------------------------

suppressWarnings(suppressPackageStartupMessages({
library(dplyr)
library(lavaan)
library(lavaan.mi)
}))

suppress_lavaan_h1_warning <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (grepl(
        "observed.information for ALL test statistics is set to h1",
        conditionMessage(w),
        fixed = TRUE
      )) {
        invokeRestart("muffleWarning")
      }
    }
  )
}


# Imputierte Daten laden ------------------------------------------------------

imp_list_file <- "imp_MAR_wide_completed_with_scores.rds"

if (!file.exists(imp_list_file)) {
  stop("imp_MAR_wide_completed_with_scores.rds fehlt. Bitte zuerst die Imputation laufen lassen.")
}

imp_list <- readRDS(imp_list_file)

to_num <- function(x) as.numeric(as.character(x))


# Beobachtete Skalenwerte vorbereiten -----------------------------------------

model_vars_09 <- c(
  paste0("TRUST_score_X", sprintf("%02d", 1:8)),
  paste0("MISTRUST_score_X", sprintf("%02d", 1:8)),
  paste0("CREDULITY_score_X", sprintf("%02d", 1:8)),
  paste0("SCLK11_score_X", sprintf("%02d", 1:8))
)

five_imputation_data_09 <- lapply(imp_list[1:5], function(df) {
  out <- df[, model_vars_09, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})


# Modellsyntax des RI-AR-Basismodells -----------------------------------------

# Das RI-AR-Basismodell trennt Random-Intercept-Faktoren von intraindividuellen
# Abweichungsvariablen und enthält noch keine Cross-Lagged-Pfade.

waves_09 <- sprintf("%02d", 1:8)

constructs_09 <- c("TRUST", "MISTRUST", "CREDULITY", "SCLK11")

abbreviations_09 <- c(
  TRUST = "T",
  MISTRUST = "M",
  CREDULITY = "C",
  SCLK11 = "S"
)

score_names_09 <- list(
  TRUST = paste0("TRUST_score_X", waves_09),
  MISTRUST = paste0("MISTRUST_score_X", waves_09),
  CREDULITY = paste0("CREDULITY_score_X", waves_09),
  SCLK11 = paste0("SCLK11_score_X", waves_09)
)

w_names_09 <- list(
  TRUST = paste0("wTRUST_X", waves_09),
  MISTRUST = paste0("wMISTRUST_X", waves_09),
  CREDULITY = paste0("wCREDULITY_X", waves_09),
  SCLK11 = paste0("wSCLK11_X", waves_09)
)

state_prefixes_09 <- c(
  TRUST = "wTRUST",
  MISTRUST = "wMISTRUST",
  CREDULITY = "wCREDULITY",
  SCLK11 = "wSCLK11"
)

ri_names_09 <- c(
  TRUST = "RI_TRUST",
  MISTRUST = "RI_MISTRUST",
  CREDULITY = "RI_CREDULITY",
  SCLK11 = "RI_SCLK11"
)

# Random-Intercept-Faktoren
ri_factor_lines_09 <- c(
  paste0(
    "  RI_TRUST =~ ",
    paste(paste0("1*", score_names_09$TRUST), collapse = " + ")
  ),
  paste0(
    "  RI_MISTRUST =~ ",
    paste(paste0("1*", score_names_09$MISTRUST), collapse = " + ")
  ),
  paste0(
    "  RI_CREDULITY =~ ",
    paste(paste0("1*", score_names_09$CREDULITY), collapse = " + ")
  ),
  paste0(
    "  RI_SCLK11 =~ ",
    paste(paste0("1*", score_names_09$SCLK11), collapse = " + ")
  )
)

# Intraindividuelle Abweichungsvariablen
state_factor_lines_09 <- unlist(lapply(names(score_names_09), function(con) {
  paste0("  ", w_names_09[[con]], " =~ 1*", score_names_09[[con]])
}))

# Auf null fixierte Residualvarianzen der beobachteten Skalenwerte
obs_resid_zero_lines_09 <- unlist(lapply(score_names_09, function(x) {
  paste0("  ", x, " ~~ 0*", x)
}))

# Kovarianzen der Random-Intercept-Faktoren
ri_pairs_09 <- combn(unname(ri_names_09), 2, simplify = FALSE)
ri_cov_lines_09 <- sapply(ri_pairs_09, function(x) {
  paste0("  ", x[1], " ~~ ", x[2])
})

# Orthogonalität zwischen Random-Intercept-Faktoren und intraindividuellen Abweichungsvariablen
orthog_lines_09 <- unlist(lapply(unname(ri_names_09), function(ri) {
  unlist(lapply(w_names_09, function(wvec) {
    paste0("  ", ri, " ~~ 0*", wvec)
  }))
}))

# Kovarianz T01 und Residualkovarianzen T02 bis T08
within_pairs_09 <- combn(unname(state_prefixes_09), 2, simplify = FALSE)

within_cov_lines_09 <- unlist(lapply(waves_09, function(w) {
  sapply(within_pairs_09, function(p) {
    paste0("  ", p[1], "_X", w, " ~~ ", p[2], "_X", w)
  })
}))

# Frei über die Messintervalle geschätzte autoregressive Pfade
previous_waves_09 <- waves_09[-length(waves_09)]
subsequent_waves_09 <- waves_09[-1]

ar_lines_09 <- c(
  paste0("  wTRUST_X", subsequent_waves_09, " ~ aT", subsequent_waves_09, "*wTRUST_X", previous_waves_09),
  paste0("  wMISTRUST_X", subsequent_waves_09, " ~ aM", subsequent_waves_09, "*wMISTRUST_X", previous_waves_09),
  paste0("  wCREDULITY_X", subsequent_waves_09, " ~ aC", subsequent_waves_09, "*wCREDULITY_X", previous_waves_09),
  paste0("  wSCLK11_X", subsequent_waves_09, " ~ aS", subsequent_waves_09, "*wSCLK11_X", previous_waves_09)
)

model_ri_ar_09 <- paste(
  "
  # Random Intercepts
  ",
  paste(ri_factor_lines_09, collapse = "\n"),
  "

  # Zeitpunktspezifische Abweichungsfaktoren
  ",
  paste(state_factor_lines_09, collapse = "\n"),
  "

  # Auf null fixierte Residualvarianzen der beobachteten Skalenwerte
  ",
  paste(obs_resid_zero_lines_09, collapse = "\n"),
  "

  # Kovarianzen der Random Intercepts
  ",
  paste(ri_cov_lines_09, collapse = "\n"),
  "

  # Kovarianzen der Abweichungsfaktoren innerhalb der Messzeitpunkte
  ",
  paste(within_cov_lines_09, collapse = "\n"),
  "

  # Orthogonalität zwischen Random Intercepts und Abweichungsfaktoren
  ",
  paste(orthog_lines_09, collapse = "\n"),
  "

  # Frei über die Messintervalle geschätzte autoregressive Pfade
  ",
  paste(ar_lines_09, collapse = "\n"),
  sep = "\n"
)


# RI-AR-Basismodell schätzen --------------------------------------------------

fit_ri_ar_5mi_09 <- lavaan.mi(
  model = model_ri_ar_09,
  data = five_imputation_data_09,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)


# Globale Modellpassung des RI-AR-Basismodells prüfen -------------------------

summary_ri_ar_5mi_09 <- suppress_lavaan_h1_warning(summary(
  fit_ri_ar_5mi_09,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_ri_ar_5mi_09


# Mathematische Zulässigkeit des RI-AR-Basismodells prüfen --------------------

pe_ri_ar_5mi_09 <- parameterEstimates.mi(
  fit_ri_ar_5mi_09,
  standardized = TRUE
)

# Gepoolte latente Varianzen
latent_var_ri_ar_5mi_09 <- pe_ri_ar_5mi_09 |>
  dplyr::filter(
    op == "~~",
    lhs == rhs,
    grepl("^(RI_|w)", lhs)
  ) |>
  dplyr::select(lhs, est, se, pvalue, std.all)

negative_var_ri_ar_5mi_09 <- latent_var_ri_ar_5mi_09 |>
  dplyr::filter(est < 0)

# Vollständig standardisierte latente Korrelationen
latent_cov_ri_ar_5mi_09 <- pe_ri_ar_5mi_09 |>
  dplyr::filter(
    op == "~~",
    lhs != rhs,
    grepl("^(RI_|w)", lhs),
    grepl("^(RI_|w)", rhs)
  ) |>
  dplyr::select(lhs, rhs, est, se, pvalue, std.all)

inadmissible_latent_cov_ri_ar_5mi_09 <- latent_cov_ri_ar_5mi_09 |>
  dplyr::filter(!is.na(std.all), abs(std.all) > 1)


# Vollständige Cross-Lagged-Struktur spezifizieren ----------------------------

# Das Basismodell konvergierte und ergab keine Hinweise auf eine mathematisch
# unzulässige Modelllösung oder relevante approximative globale Fehlanpassung.

# Frei über die Messintervalle geschätzte Cross-Lagged-Pfade
crosslag_lines_full_09 <- unlist(lapply(2:length(waves_09), function(i) {
  w_to <- waves_09[i]
  w_from <- waves_09[i - 1]

  unlist(lapply(constructs_09, function(outcome) {
    predictors <- setdiff(constructs_09, outcome)

    sapply(predictors, function(predictor) {
      paste0(
        "  ", state_prefixes_09[[outcome]], "_X", w_to,
        " ~ b", abbreviations_09[[outcome]], "_from_", abbreviations_09[[predictor]], "_", w_to,
        "*", state_prefixes_09[[predictor]], "_X", w_from
      )
    })
  }))
}))

model_full_ri_clpm_09 <- paste(
  model_ri_ar_09,
  "

  # Frei über die Messintervalle geschätzte Cross-Lagged-Pfade
  ",
  paste(crosslag_lines_full_09, collapse = "\n"),
  sep = "\n"
)


# Vollständiges RI-CLPM schätzen ----------------------------------------------

fit_full_ri_clpm_5mi_09 <- lavaan.mi(
  model = model_full_ri_clpm_09,
  data = five_imputation_data_09,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)


# Globale Modellpassung des vollständigen RI-CLPM prüfen ----------------------

summary_full_ri_clpm_5mi_09 <- suppress_lavaan_h1_warning(summary(
  fit_full_ri_clpm_5mi_09,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_full_ri_clpm_5mi_09


# Mathematische Zulässigkeit des vollständigen RI-CLPM prüfen -----------------

pe_full_ri_clpm_5mi_09 <- parameterEstimates.mi(
  fit_full_ri_clpm_5mi_09,
  standardized = TRUE
)

# Gepoolte latente Varianzen
latent_var_full_ri_clpm_5mi_09 <- pe_full_ri_clpm_5mi_09 |>
  dplyr::filter(
    op == "~~",
    lhs == rhs,
    grepl("^(RI_|w)", lhs)
  ) |>
  dplyr::select(lhs, est, se, pvalue, std.all)

negative_var_full_ri_clpm_5mi_09 <- latent_var_full_ri_clpm_5mi_09 |>
  dplyr::filter(est < 0)

# Gepoolte standardisierte latente Kovarianzen
latent_cov_full_ri_clpm_5mi_09 <- pe_full_ri_clpm_5mi_09 |>
  dplyr::filter(
    op == "~~",
    lhs != rhs,
    grepl("^(RI_|w)", lhs),
    grepl("^(RI_|w)", rhs)
  ) |>
  dplyr::select(lhs, rhs, est, se, pvalue, std.all)

inadmissible_latent_cov_full_ri_clpm_5mi_09 <- latent_cov_full_ri_clpm_5mi_09 |>
  dplyr::filter(!is.na(std.all), abs(std.all) > 1)


# Hypothesengeleitete Cross-Lagged-Struktur spezifizieren ---------------------

# Das vollständige Modell dient ausschließlich der diagnostischen Prüfung.
# Das Hypothesenmodell enthält nur die vorab abgeleiteten Cross-Lagged-Richtungen.

# Hypothesengeleitete Cross-Lagged-Pfade mit je Richtung gleichgesetzten Koeffizienten
crosslag_lines_hypothesis_09 <- c(
  paste0("  wTRUST_X", subsequent_waves_09, " ~ bT_from_S*wSCLK11_X", previous_waves_09),
  paste0("  wMISTRUST_X", subsequent_waves_09, " ~ bM_from_S*wSCLK11_X", previous_waves_09),
  paste0("  wCREDULITY_X", subsequent_waves_09, " ~ bC_from_S*wSCLK11_X", previous_waves_09),
  paste0("  wSCLK11_X", subsequent_waves_09, " ~ bS_from_T*wTRUST_X", previous_waves_09),
  paste0("  wSCLK11_X", subsequent_waves_09, " ~ bS_from_M*wMISTRUST_X", previous_waves_09),
  paste0("  wSCLK11_X", subsequent_waves_09, " ~ bS_from_C*wCREDULITY_X", previous_waves_09)
)

model_hypothesis_ri_clpm_09 <- paste(
  model_ri_ar_09,
  "

  # Hypothesengeleitete Cross-Lagged-Pfade mit je Richtung gleichgesetzten Koeffizienten
  ",
  paste(crosslag_lines_hypothesis_09, collapse = "\n"),
  sep = "\n"
)


# Hypothesengeleitetes RI-CLPM vorbereitend schätzen --------------------------

fit_hypothesis_ri_clpm_5mi_09 <- lavaan.mi(
  model = model_hypothesis_ri_clpm_09,
  data = five_imputation_data_09,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)


# Globale Modellpassung des hypothesengeleiteten RI-CLPM prüfen ---------------

summary_hypothesis_ri_clpm_5mi_09 <- suppress_lavaan_h1_warning(summary(
  fit_hypothesis_ri_clpm_5mi_09,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_hypothesis_ri_clpm_5mi_09


# Mathematische Zulässigkeit des hypothesengeleiteten RI-CLPM prüfen ----------

pe_hypothesis_ri_clpm_5mi_09 <- parameterEstimates.mi(
  fit_hypothesis_ri_clpm_5mi_09,
  standardized = TRUE
)

# Gepoolte latente Varianzen
latent_var_hypothesis_5mi_09 <- pe_hypothesis_ri_clpm_5mi_09 |>
  dplyr::filter(
    op == "~~",
    lhs == rhs,
    grepl("^(RI_|w)", lhs)
  ) |>
  dplyr::select(lhs, est, se, pvalue, std.all)

negative_var_hypothesis_5mi_09 <- latent_var_hypothesis_5mi_09 |>
  dplyr::filter(est < 0)

# Gepoolte standardisierte latente Kovarianzen
latent_cov_hypothesis_5mi_09 <- pe_hypothesis_ri_clpm_5mi_09 |>
  dplyr::filter(
    op == "~~",
    lhs != rhs,
    grepl("^(RI_|w)", lhs),
    grepl("^(RI_|w)", rhs)
  ) |>
  dplyr::select(lhs, rhs, est, se, pvalue, std.all)

inadmissible_latent_cov_hypothesis_5mi_09 <- latent_cov_hypothesis_5mi_09 |>
  dplyr::filter(!is.na(std.all), abs(std.all) > 1)


# Relativen Modellvergleich durchführen ---------------------------------------

# Der Modellvergleich prüft den gemeinsamen Beitrag der hypothesengeleiteten
# Cross-Lagged-Pfade gegenüber dem RI-AR-Basismodell.

lrt_ri_ar_vs_hypothesis_09 <- lavTestLRT.mi(
  fit_ri_ar_5mi_09,
  fit_hypothesis_ri_clpm_5mi_09,
  pool.method = "D4",
  asymptotic = TRUE
)

lrt_ri_ar_vs_hypothesis_09

lrt_ri_ar_vs_hypothesis_df_09 <- as.data.frame(lrt_ri_ar_vs_hypothesis_09)
lrt_ri_ar_vs_hypothesis_row_09 <- which(
  !is.na(lrt_ri_ar_vs_hypothesis_df_09[["Chisq diff"]])
)[1]
lrt_ri_ar_vs_hypothesis_chisq_09 <- lrt_ri_ar_vs_hypothesis_df_09[["Chisq diff"]][lrt_ri_ar_vs_hypothesis_row_09]
lrt_ri_ar_vs_hypothesis_df_diff_09 <- lrt_ri_ar_vs_hypothesis_df_09[["Df diff"]][lrt_ri_ar_vs_hypothesis_row_09]
lrt_ri_ar_vs_hypothesis_p_09 <- lrt_ri_ar_vs_hypothesis_df_09[["Pr(>Chisq)"]][lrt_ri_ar_vs_hypothesis_row_09]


# Vollständige imputierte Datenbasis vorbereiten ------------------------------

# Die zusätzlichen Pfade verbesserten die relative Modellpassung gemeinsam.
# Daher wird die hypothesengeleitete Spezifikation über alle Imputationen geschätzt.

all_imputation_data_09 <- lapply(imp_list, function(df) {
  out <- df[, model_vars_09, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})


# Finales hypothesengeleitetes RI-CLPM schätzen -------------------------------

fit_hypothesis_ri_clpm_allmi_09 <- lavaan.mi(
  model = model_hypothesis_ri_clpm_09,
  data = all_imputation_data_09,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.fix.first = FALSE,
  auto.fix.single = FALSE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)


# Globale Modellpassung des finalen RI-CLPM prüfen ----------------------------

summary_hypothesis_ri_clpm_allmi_09 <- suppress_lavaan_h1_warning(summary(
  fit_hypothesis_ri_clpm_allmi_09,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_hypothesis_ri_clpm_allmi_09


# Lokale Modellpassung anhand der Korrelationsresiduen prüfen -----------------

# Die lokale Modellpassung wird ergänzend anhand gepoolter Korrelationsresiduen
# zwischen beobachteten und modellimplizierten Korrelationen beurteilt.

pooled_fit_for_residuals_09 <- getFromNamespace(
  "mi2lavaan",
  "lavaan.mi"
)(
  fit_hypothesis_ri_clpm_allmi_09,
  rmr = TRUE
)

local_fit_09 <- lavaan::lavResiduals(
  pooled_fit_for_residuals_09,
  type = "cor",
  zstat = FALSE
)

res_cor_09 <- local_fit_09[["cov"]]
lower_idx_09 <- which(lower.tri(res_cor_09), arr.ind = TRUE)
res_values_09 <- res_cor_09[lower_idx_09]

local_fit_summary_09 <- data.frame(
  max_abs_residual = max(abs(res_values_09), na.rm = TRUE),
  n_abs_ge_10 = sum(abs(res_values_09) >= .10, na.rm = TRUE),
  prop_abs_ge_10 = mean(abs(res_values_09) >= .10, na.rm = TRUE),
  n_positive_ge_10 = sum(res_values_09 >= .10, na.rm = TRUE),
  n_negative_le_minus_10 = sum(res_values_09 <= -.10, na.rm = TRUE)
)

ord_09 <- order(abs(res_values_09), decreasing = TRUE)
largest_residuals_09 <- data.frame(
  variable_1 = rownames(res_cor_09)[lower_idx_09[ord_09, 1]],
  variable_2 = colnames(res_cor_09)[lower_idx_09[ord_09, 2]],
  residual = res_values_09[ord_09]
) |>
  head(10)

local_fit_summary_output_09 <- data.frame(
  Kennwert = c(
    "Größtes absolutes Korrelationsresiduum",
    "Absolute Korrelationsresiduen ab .10",
    "Anteil der absoluten Korrelationsresiduen ab .10",
    "Positive Korrelationsresiduen ab .10",
    "Negative Korrelationsresiduen bis −.10"
  ),
  Ergebnis = c(
    sprintf("%.3f", local_fit_summary_09$max_abs_residual),
    as.character(local_fit_summary_09$n_abs_ge_10),
    sprintf("%.1f %%", 100 * local_fit_summary_09$prop_abs_ge_10),
    as.character(local_fit_summary_09$n_positive_ge_10),
    as.character(local_fit_summary_09$n_negative_le_minus_10)
  )
)

largest_residuals_output_09 <- largest_residuals_09 |>
  dplyr::mutate(residual = sprintf("%.3f", residual)) |>
  dplyr::rename(
    `Variable 1` = variable_1,
    `Variable 2` = variable_2,
    Korrelationsresiduum = residual
  )

knitr::kable(
  local_fit_summary_output_09,
  caption = "Tabelle A18. Zusammenfassung der lokalen Passung des hypothesengeleiteten RI-CLPM."
)

knitr::kable(
  largest_residuals_output_09,
  caption = "Tabelle A19. Die zehn größten absoluten Korrelationsresiduen des hypothesengeleiteten RI-CLPM."
)


# Imputationsspezifische Zulässigkeit prüfen ----------------------------------

# Konvergenz, verfügbare Standardfehler und Heywood-Hinweise werden für jeden
# imputierten Datensatz getrennt erfasst.

a9_admissibility_by_imputation <- dplyr::bind_rows(lapply(
  seq_along(fit_hypothesis_ri_clpm_allmi_09@convergence),
  function(i) {
    info <- fit_hypothesis_ri_clpm_allmi_09@convergence[[i]]
    data.frame(
      Imputation = i,
      Konvergiert = isTRUE(info[["converged"]]),
      Standardfehler_verfügbar = isTRUE(info[["SE"]]),
      Heywood_lv = isTRUE(info[["Heywood.lv"]]),
      Heywood_ov = isTRUE(info[["Heywood.ov"]]),
      stringsAsFactors = FALSE
    )
  }
))


# Mathematische Zulässigkeit und erklärte Varianzanteile prüfen ---------------

# Die mathematische Zulässigkeit wird anhand latenter Varianzen und vollständig
# standardisierter latenter Korrelationen geprüft.

pe_hypothesis_allmi_09 <- parameterEstimates.mi(
  fit_hypothesis_ri_clpm_allmi_09,
  standardized = TRUE
)

# Gepoolte latente Varianzen
latent_var_hypothesis_allmi_09 <- pe_hypothesis_allmi_09 |>
  dplyr::filter(
    op == "~~",
    lhs == rhs,
    grepl("^(RI_|w)", lhs)
  ) |>
  dplyr::select(lhs, est, se, pvalue, std.all)

negative_var_hypothesis_allmi_09 <- latent_var_hypothesis_allmi_09 |>
  dplyr::filter(est < 0)

# Gepoolte standardisierte latente Kovarianzen
latent_names_09 <- c(
  unname(ri_names_09),
  unlist(w_names_09, use.names = FALSE)
)

latent_cov_hypothesis_allmi_09 <- pe_hypothesis_allmi_09 |>
  dplyr::filter(
    op == "~~",
    lhs != rhs,
    lhs %in% latent_names_09,
    rhs %in% latent_names_09
  ) |>
  dplyr::select(lhs, rhs, est, se, pvalue, std.all)

inadmissible_latent_cov_hypothesis_allmi_09 <- latent_cov_hypothesis_allmi_09 |>
  dplyr::filter(abs(std.all) > 1)

# Auf null fixierte Residualvarianzen der beobachteten Skalenwerte
fixed_zero_observed_residuals_09 <- pe_hypothesis_allmi_09 |>
  dplyr::filter(
    op == "~~",
    lhs == rhs,
    lhs %in% model_vars_09,
    abs(est) < .Machine$double.eps^0.5
  )

# Erklärte Varianzanteile der endogenen intraindividuellen Abweichungsvariablen
r2_hypothesis_allmi_09 <- parameterEstimates.mi(
  fit_hypothesis_ri_clpm_allmi_09,
  standardized = TRUE,
  rsquare = TRUE
) |>
  dplyr::filter(
    op == "r2",
    grepl("^w", lhs)
  ) |>
  dplyr::select(lhs, est)

r2_hypothesis_allmi_09


# Hypothesen unter Berücksichtigung multipler Tests prüfen --------------------

# Die primären Einzeltests werden als gemeinsame Testfamilie behandelt.
# Ihre p-Werte werden nach Holm korrigiert.

h1_tests_09 <- pe_hypothesis_allmi_09 |>
  dplyr::filter(
    op == "~~",
    rhs == "RI_SCLK11",
    lhs %in% c("RI_TRUST", "RI_MISTRUST", "RI_CREDULITY")
  ) |>
  dplyr::transmute(
    Test = dplyr::recode(
      lhs,
      RI_TRUST = "H1_Trust",
      RI_MISTRUST = "H1_Mistrust",
      RI_CREDULITY = "H1_Credulity"
    ),
    Hypothese = "H1",
    Parameter = dplyr::recode(
      lhs,
      RI_TRUST = "RI-Trust mit RI-SCL-K11",
      RI_MISTRUST = "RI-Mistrust mit RI-SCL-K11",
      RI_CREDULITY = "RI-Credulity mit RI-SCL-K11"
    ),
    b = est,
    SE = se,
    p = pvalue
  )

cross_lag_tests_09 <- pe_hypothesis_allmi_09 |>
  dplyr::filter(
    label %in% c(
      "bS_from_T", "bS_from_M", "bS_from_C",
      "bT_from_S", "bM_from_S", "bC_from_S"
    )
  ) |>
  dplyr::distinct(label, .keep_all = TRUE) |>
  dplyr::transmute(
    Test = dplyr::recode(
      label,
      bS_from_T = "H2_Trust",
      bS_from_M = "H2_Mistrust",
      bS_from_C = "H2_Credulity",
      bT_from_S = "H3_Trust",
      bM_from_S = "H3_Mistrust",
      bC_from_S = "H3_Credulity"
    ),
    Hypothese = ifelse(grepl("^bS_from_", label), "H2", "H3"),
    Parameter = dplyr::recode(
      label,
      bS_from_T = "wTrust auf nachfolgendes wSCL-K11",
      bS_from_M = "wMistrust auf nachfolgendes wSCL-K11",
      bS_from_C = "wCredulity auf nachfolgendes wSCL-K11",
      bT_from_S = "wSCL-K11 auf nachfolgendes wTrust",
      bM_from_S = "wSCL-K11 auf nachfolgendes wMistrust",
      bC_from_S = "wSCL-K11 auf nachfolgendes wCredulity"
    ),
    b = est,
    SE = se,
    p = pvalue
  )

hypothesis_test_order_09 <- c(
  "H1_Trust", "H1_Mistrust", "H1_Credulity",
  "H2_Trust", "H2_Mistrust", "H2_Credulity",
  "H3_Trust", "H3_Mistrust", "H3_Credulity"
)

hypothesis_tests_09 <- dplyr::bind_rows(h1_tests_09, cross_lag_tests_09) |>
  dplyr::mutate(
    Test = factor(Test, levels = hypothesis_test_order_09),
    p_Holm = stats::p.adjust(p, method = "holm")
  ) |>
  dplyr::arrange(Test)

format_p_09 <- function(x) {
  ifelse(x < .001, "< .001", sprintf("%.3f", x))
}

hypothesis_tests_output_09 <- hypothesis_tests_09 |>
  dplyr::transmute(
    Hypothese,
    Parameter,
    `Unstandardisierte Schätzung` = sprintf("%.3f", b),
    SE = sprintf("%.3f", SE),
    p = format_p_09(p),
    `p (Holm)` = format_p_09(p_Holm),
    Ergebnis = ifelse(p_Holm < .05, "statistisch signifikant", "nicht statistisch signifikant")
  )

knitr::kable(
  hypothesis_tests_output_09,
  caption = "Tabelle A22. Hypothesenbezogene unstandardisierte Parameterschätzungen mit Holm-korrigierten p-Werten."
)

holm_p_09 <- stats::setNames(hypothesis_tests_09$p_Holm, hypothesis_tests_09$Test)
