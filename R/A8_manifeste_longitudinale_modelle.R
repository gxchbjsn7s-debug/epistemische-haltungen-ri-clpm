# A.8 Manifeste longitudinale Modelle
# Arbeitsverzeichnis auf den Speicherort dieses Skripts setzen.

setwd(this.path::this.dir())


# Benötigte Pakete für die Modellschätzungen und Modellvergleiche laden.
suppressWarnings(suppressPackageStartupMessages({
library(dplyr)
library(lavaan)
library(lavaan.mi)
}))


# Die während der Imputation berechneten Skalenwerte laden. Sie gehen als manifeste Variablen in die Modelle ein und werden gemäß der festgelegten Konvention als beobachtete Skalenwerte bezeichnet.
imp_list_file <- "imp_MAR_wide_completed_with_scores.rds"

if (!file.exists(imp_list_file)) {
  stop("imp_MAR_wide_completed_with_scores.rds fehlt. Bitte zuerst die Imputation laufen lassen.")
}

imp_list <- readRDS(imp_list_file)

to_num <- function(x) as.numeric(as.character(x))


# Die beobachteten Trust- und SCL-K11-Skalenwerte für die bivariaten Modelle vorbereiten.

trust_sclk_vars <- c(
  paste0("TRUST_score_X", sprintf("%02d", 1:8)),
  paste0("SCLK11_score_X", sprintf("%02d", 1:8))
)

trust_sclk_data <- lapply(imp_list, function(df) {
  out <- df[, trust_sclk_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})


# Ein manifestes CLPM mit über die Messintervalle gleichgesetzten autoregressiven und Cross-Lagged-Koeffizienten spezifizieren.

clpm_manifest_trust_sclk_w1_w8 <- '
  # Autoregressive Pfade mit zeitlich gleichgesetzten Koeffizienten

  TRUST_score_X02  ~ aT*TRUST_score_X01
  TRUST_score_X03  ~ aT*TRUST_score_X02
  TRUST_score_X04  ~ aT*TRUST_score_X03
  TRUST_score_X05  ~ aT*TRUST_score_X04
  TRUST_score_X06  ~ aT*TRUST_score_X05
  TRUST_score_X07  ~ aT*TRUST_score_X06
  TRUST_score_X08  ~ aT*TRUST_score_X07

  SCLK11_score_X02 ~ aS*SCLK11_score_X01
  SCLK11_score_X03 ~ aS*SCLK11_score_X02
  SCLK11_score_X04 ~ aS*SCLK11_score_X03
  SCLK11_score_X05 ~ aS*SCLK11_score_X04
  SCLK11_score_X06 ~ aS*SCLK11_score_X05
  SCLK11_score_X07 ~ aS*SCLK11_score_X06
  SCLK11_score_X08 ~ aS*SCLK11_score_X07


  # Zeitverzögerte Pfade mit je Richtung gleichgesetzten Koeffizienten

  # Trust zu späterer Symptombelastung
  SCLK11_score_X02 ~ bTS*TRUST_score_X01
  SCLK11_score_X03 ~ bTS*TRUST_score_X02
  SCLK11_score_X04 ~ bTS*TRUST_score_X03
  SCLK11_score_X05 ~ bTS*TRUST_score_X04
  SCLK11_score_X06 ~ bTS*TRUST_score_X05
  SCLK11_score_X07 ~ bTS*TRUST_score_X06
  SCLK11_score_X08 ~ bTS*TRUST_score_X07

  # Symptombelastung zu späterem Trust
  TRUST_score_X02  ~ bST*SCLK11_score_X01
  TRUST_score_X03  ~ bST*SCLK11_score_X02
  TRUST_score_X04  ~ bST*SCLK11_score_X03
  TRUST_score_X05  ~ bST*SCLK11_score_X04
  TRUST_score_X06  ~ bST*SCLK11_score_X05
  TRUST_score_X07  ~ bST*SCLK11_score_X06
  TRUST_score_X08  ~ bST*SCLK11_score_X07


  # Kovarianzen innerhalb der Messzeitpunkte

  TRUST_score_X01 ~~ SCLK11_score_X01
  TRUST_score_X02 ~~ SCLK11_score_X02
  TRUST_score_X03 ~~ SCLK11_score_X03
  TRUST_score_X04 ~~ SCLK11_score_X04
  TRUST_score_X05 ~~ SCLK11_score_X05
  TRUST_score_X06 ~~ SCLK11_score_X06
  TRUST_score_X07 ~~ SCLK11_score_X07
  TRUST_score_X08 ~~ SCLK11_score_X08
'



# Das Trust-SCL-K11-Modell über die imputierten Datensätze schätzen.

fit_clpm_manifest_trust_sclk_w1_w8 <- lavaan.mi(
  model = clpm_manifest_trust_sclk_w1_w8,
  data = trust_sclk_data,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)



# Konvergenz, globale Modellpassung und mathematische Zulässigkeit des Modells getrennt prüfen.

summary_trust_equal_ar_08 <- suppressWarnings(summary(
  fit_clpm_manifest_trust_sclk_w1_w8,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_trust_equal_ar_08


# Das vorherige Modell konvergierte und ergab keine Hinweise auf mathematisch unzulässige Modelllösungen. Da die globale Modellpassung nicht hinreichend war, werden die autoregressiven Koeffizienten nun frei über die Messintervalle geschätzt.

clpm_manifest_trust_sclk_w1_w8_freeAR <- '
  # Frei über die Messintervalle geschätzte autoregressive Pfade

  TRUST_score_X02  ~ aT12*TRUST_score_X01
  TRUST_score_X03  ~ aT23*TRUST_score_X02
  TRUST_score_X04  ~ aT34*TRUST_score_X03
  TRUST_score_X05  ~ aT45*TRUST_score_X04
  TRUST_score_X06  ~ aT56*TRUST_score_X05
  TRUST_score_X07  ~ aT67*TRUST_score_X06
  TRUST_score_X08  ~ aT78*TRUST_score_X07

  SCLK11_score_X02 ~ aS12*SCLK11_score_X01
  SCLK11_score_X03 ~ aS23*SCLK11_score_X02
  SCLK11_score_X04 ~ aS34*SCLK11_score_X03
  SCLK11_score_X05 ~ aS45*SCLK11_score_X04
  SCLK11_score_X06 ~ aS56*SCLK11_score_X05
  SCLK11_score_X07 ~ aS67*SCLK11_score_X06
  SCLK11_score_X08 ~ aS78*SCLK11_score_X07


  # Zeitverzögerte Pfade mit je Richtung gleichgesetzten Koeffizienten

  # Trust zu späterer Symptombelastung
  SCLK11_score_X02 ~ bTS*TRUST_score_X01
  SCLK11_score_X03 ~ bTS*TRUST_score_X02
  SCLK11_score_X04 ~ bTS*TRUST_score_X03
  SCLK11_score_X05 ~ bTS*TRUST_score_X04
  SCLK11_score_X06 ~ bTS*TRUST_score_X05
  SCLK11_score_X07 ~ bTS*TRUST_score_X06
  SCLK11_score_X08 ~ bTS*TRUST_score_X07

  # Symptombelastung zu späterem Trust
  TRUST_score_X02  ~ bST*SCLK11_score_X01
  TRUST_score_X03  ~ bST*SCLK11_score_X02
  TRUST_score_X04  ~ bST*SCLK11_score_X03
  TRUST_score_X05  ~ bST*SCLK11_score_X04
  TRUST_score_X06  ~ bST*SCLK11_score_X05
  TRUST_score_X07  ~ bST*SCLK11_score_X06
  TRUST_score_X08  ~ bST*SCLK11_score_X07


  # Kovarianzen innerhalb der Messzeitpunkte

  TRUST_score_X01 ~~ SCLK11_score_X01
  TRUST_score_X02 ~~ SCLK11_score_X02
  TRUST_score_X03 ~~ SCLK11_score_X03
  TRUST_score_X04 ~~ SCLK11_score_X04
  TRUST_score_X05 ~~ SCLK11_score_X05
  TRUST_score_X06 ~~ SCLK11_score_X06
  TRUST_score_X07 ~~ SCLK11_score_X07
  TRUST_score_X08 ~~ SCLK11_score_X08
'



# Das Trust-SCL-K11-Modell mit freien autoregressiven Koeffizienten schätzen.

fit_clpm_manifest_trust_sclk_w1_w8_freeAR <- lavaan.mi(
  model = clpm_manifest_trust_sclk_w1_w8_freeAR,
  data = trust_sclk_data,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)



# Konvergenz, globale Modellpassung und mathematische Zulässigkeit der weniger restringierten Spezifikation getrennt prüfen.

summary_trust_free_ar_08 <- suppressWarnings(summary(
  fit_clpm_manifest_trust_sclk_w1_w8_freeAR,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_trust_free_ar_08


# Die beobachteten Mistrust- und SCL-K11-Skalenwerte für die bivariaten Modelle vorbereiten.

mistrust_sclk_vars <- c(
  paste0("MISTRUST_score_X", sprintf("%02d", 1:8)),
  paste0("SCLK11_score_X", sprintf("%02d", 1:8))
)

mistrust_sclk_data <- lapply(imp_list, function(df) {
  out <- df[, mistrust_sclk_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})


# Ein manifestes CLPM mit über die Messintervalle gleichgesetzten autoregressiven und Cross-Lagged-Koeffizienten spezifizieren.

clpm_manifest_mistrust_sclk_w1_w8 <- '
  # Autoregressive Pfade mit zeitlich gleichgesetzten Koeffizienten

  MISTRUST_score_X02  ~ aM*MISTRUST_score_X01
  MISTRUST_score_X03  ~ aM*MISTRUST_score_X02
  MISTRUST_score_X04  ~ aM*MISTRUST_score_X03
  MISTRUST_score_X05  ~ aM*MISTRUST_score_X04
  MISTRUST_score_X06  ~ aM*MISTRUST_score_X05
  MISTRUST_score_X07  ~ aM*MISTRUST_score_X06
  MISTRUST_score_X08  ~ aM*MISTRUST_score_X07

  SCLK11_score_X02    ~ aS*SCLK11_score_X01
  SCLK11_score_X03    ~ aS*SCLK11_score_X02
  SCLK11_score_X04    ~ aS*SCLK11_score_X03
  SCLK11_score_X05    ~ aS*SCLK11_score_X04
  SCLK11_score_X06    ~ aS*SCLK11_score_X05
  SCLK11_score_X07    ~ aS*SCLK11_score_X06
  SCLK11_score_X08    ~ aS*SCLK11_score_X07


  # Zeitverzögerte Pfade mit je Richtung gleichgesetzten Koeffizienten

  # Mistrust zu späterer Symptombelastung
  SCLK11_score_X02    ~ bMS*MISTRUST_score_X01
  SCLK11_score_X03    ~ bMS*MISTRUST_score_X02
  SCLK11_score_X04    ~ bMS*MISTRUST_score_X03
  SCLK11_score_X05    ~ bMS*MISTRUST_score_X04
  SCLK11_score_X06    ~ bMS*MISTRUST_score_X05
  SCLK11_score_X07    ~ bMS*MISTRUST_score_X06
  SCLK11_score_X08    ~ bMS*MISTRUST_score_X07

  # Symptombelastung zu späterem Mistrust
  MISTRUST_score_X02  ~ bSM*SCLK11_score_X01
  MISTRUST_score_X03  ~ bSM*SCLK11_score_X02
  MISTRUST_score_X04  ~ bSM*SCLK11_score_X03
  MISTRUST_score_X05  ~ bSM*SCLK11_score_X04
  MISTRUST_score_X06  ~ bSM*SCLK11_score_X05
  MISTRUST_score_X07  ~ bSM*SCLK11_score_X06
  MISTRUST_score_X08  ~ bSM*SCLK11_score_X07


  # Kovarianzen innerhalb der Messzeitpunkte

  MISTRUST_score_X01 ~~ SCLK11_score_X01
  MISTRUST_score_X02 ~~ SCLK11_score_X02
  MISTRUST_score_X03 ~~ SCLK11_score_X03
  MISTRUST_score_X04 ~~ SCLK11_score_X04
  MISTRUST_score_X05 ~~ SCLK11_score_X05
  MISTRUST_score_X06 ~~ SCLK11_score_X06
  MISTRUST_score_X07 ~~ SCLK11_score_X07
  MISTRUST_score_X08 ~~ SCLK11_score_X08
'



# Das Mistrust-SCL-K11-Modell über die imputierten Datensätze schätzen.

fit_clpm_manifest_mistrust_sclk_w1_w8 <- lavaan.mi(
  model = clpm_manifest_mistrust_sclk_w1_w8,
  data = mistrust_sclk_data,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)



# Konvergenz, globale Modellpassung und mathematische Zulässigkeit des Modells getrennt prüfen.

summary_mistrust_equal_ar_08 <- suppressWarnings(summary(
  fit_clpm_manifest_mistrust_sclk_w1_w8,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_mistrust_equal_ar_08


# Das vorherige Modell konvergierte und ergab keine Hinweise auf mathematisch unzulässige Modelllösungen. Da die globale Modellpassung nicht hinreichend war, werden die autoregressiven Koeffizienten nun frei über die Messintervalle geschätzt.

clpm_manifest_mistrust_sclk_w1_w8_freeAR <- '
  # Frei über die Messintervalle geschätzte autoregressive Pfade

  MISTRUST_score_X02  ~ aM12*MISTRUST_score_X01
  MISTRUST_score_X03  ~ aM23*MISTRUST_score_X02
  MISTRUST_score_X04  ~ aM34*MISTRUST_score_X03
  MISTRUST_score_X05  ~ aM45*MISTRUST_score_X04
  MISTRUST_score_X06  ~ aM56*MISTRUST_score_X05
  MISTRUST_score_X07  ~ aM67*MISTRUST_score_X06
  MISTRUST_score_X08  ~ aM78*MISTRUST_score_X07

  SCLK11_score_X02    ~ aS12*SCLK11_score_X01
  SCLK11_score_X03    ~ aS23*SCLK11_score_X02
  SCLK11_score_X04    ~ aS34*SCLK11_score_X03
  SCLK11_score_X05    ~ aS45*SCLK11_score_X04
  SCLK11_score_X06    ~ aS56*SCLK11_score_X05
  SCLK11_score_X07    ~ aS67*SCLK11_score_X06
  SCLK11_score_X08    ~ aS78*SCLK11_score_X07


  # Zeitverzögerte Pfade mit je Richtung gleichgesetzten Koeffizienten

  # Mistrust zu späterer Symptombelastung
  SCLK11_score_X02    ~ bMS*MISTRUST_score_X01
  SCLK11_score_X03    ~ bMS*MISTRUST_score_X02
  SCLK11_score_X04    ~ bMS*MISTRUST_score_X03
  SCLK11_score_X05    ~ bMS*MISTRUST_score_X04
  SCLK11_score_X06    ~ bMS*MISTRUST_score_X05
  SCLK11_score_X07    ~ bMS*MISTRUST_score_X06
  SCLK11_score_X08    ~ bMS*MISTRUST_score_X07

  # Symptombelastung zu späterem Mistrust
  MISTRUST_score_X02  ~ bSM*SCLK11_score_X01
  MISTRUST_score_X03  ~ bSM*SCLK11_score_X02
  MISTRUST_score_X04  ~ bSM*SCLK11_score_X03
  MISTRUST_score_X05  ~ bSM*SCLK11_score_X04
  MISTRUST_score_X06  ~ bSM*SCLK11_score_X05
  MISTRUST_score_X07  ~ bSM*SCLK11_score_X06
  MISTRUST_score_X08  ~ bSM*SCLK11_score_X07


  # Kovarianzen innerhalb der Messzeitpunkte

  MISTRUST_score_X01 ~~ SCLK11_score_X01
  MISTRUST_score_X02 ~~ SCLK11_score_X02
  MISTRUST_score_X03 ~~ SCLK11_score_X03
  MISTRUST_score_X04 ~~ SCLK11_score_X04
  MISTRUST_score_X05 ~~ SCLK11_score_X05
  MISTRUST_score_X06 ~~ SCLK11_score_X06
  MISTRUST_score_X07 ~~ SCLK11_score_X07
  MISTRUST_score_X08 ~~ SCLK11_score_X08
'



# Das Mistrust-SCL-K11-Modell mit freien autoregressiven Koeffizienten schätzen.

fit_clpm_manifest_mistrust_sclk_w1_w8_freeAR <- lavaan.mi(
  model = clpm_manifest_mistrust_sclk_w1_w8_freeAR,
  data = mistrust_sclk_data,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)



# Konvergenz, globale Modellpassung und mathematische Zulässigkeit der weniger restringierten Spezifikation getrennt prüfen.

summary_mistrust_free_ar_08 <- suppressWarnings(summary(
  fit_clpm_manifest_mistrust_sclk_w1_w8_freeAR,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_mistrust_free_ar_08


# Die beobachteten Credulity- und SCL-K11-Skalenwerte für die bivariaten Modelle vorbereiten.

credulity_sclk_vars <- c(
  paste0("CREDULITY_score_X", sprintf("%02d", 1:8)),
  paste0("SCLK11_score_X", sprintf("%02d", 1:8))
)

credulity_sclk_data <- lapply(imp_list, function(df) {
  out <- df[, credulity_sclk_vars, drop = FALSE]
  out[] <- lapply(out, to_num)
  out
})


# Ein manifestes CLPM mit über die Messintervalle gleichgesetzten autoregressiven und Cross-Lagged-Koeffizienten spezifizieren.

clpm_manifest_credulity_sclk_w1_w8 <- '
  # Autoregressive Pfade mit zeitlich gleichgesetzten Koeffizienten

  CREDULITY_score_X02 ~ aC*CREDULITY_score_X01
  CREDULITY_score_X03 ~ aC*CREDULITY_score_X02
  CREDULITY_score_X04 ~ aC*CREDULITY_score_X03
  CREDULITY_score_X05 ~ aC*CREDULITY_score_X04
  CREDULITY_score_X06 ~ aC*CREDULITY_score_X05
  CREDULITY_score_X07 ~ aC*CREDULITY_score_X06
  CREDULITY_score_X08 ~ aC*CREDULITY_score_X07

  SCLK11_score_X02    ~ aS*SCLK11_score_X01
  SCLK11_score_X03    ~ aS*SCLK11_score_X02
  SCLK11_score_X04    ~ aS*SCLK11_score_X03
  SCLK11_score_X05    ~ aS*SCLK11_score_X04
  SCLK11_score_X06    ~ aS*SCLK11_score_X05
  SCLK11_score_X07    ~ aS*SCLK11_score_X06
  SCLK11_score_X08    ~ aS*SCLK11_score_X07


  # Zeitverzögerte Pfade mit je Richtung gleichgesetzten Koeffizienten

  # Credulity zu späterer Symptombelastung
  SCLK11_score_X02    ~ bCS*CREDULITY_score_X01
  SCLK11_score_X03    ~ bCS*CREDULITY_score_X02
  SCLK11_score_X04    ~ bCS*CREDULITY_score_X03
  SCLK11_score_X05    ~ bCS*CREDULITY_score_X04
  SCLK11_score_X06    ~ bCS*CREDULITY_score_X05
  SCLK11_score_X07    ~ bCS*CREDULITY_score_X06
  SCLK11_score_X08    ~ bCS*CREDULITY_score_X07

  # Symptombelastung zu späterer Credulity
  CREDULITY_score_X02 ~ bSC*SCLK11_score_X01
  CREDULITY_score_X03 ~ bSC*SCLK11_score_X02
  CREDULITY_score_X04 ~ bSC*SCLK11_score_X03
  CREDULITY_score_X05 ~ bSC*SCLK11_score_X04
  CREDULITY_score_X06 ~ bSC*SCLK11_score_X05
  CREDULITY_score_X07 ~ bSC*SCLK11_score_X06
  CREDULITY_score_X08 ~ bSC*SCLK11_score_X07


  # Kovarianzen innerhalb der Messzeitpunkte

  CREDULITY_score_X01 ~~ SCLK11_score_X01
  CREDULITY_score_X02 ~~ SCLK11_score_X02
  CREDULITY_score_X03 ~~ SCLK11_score_X03
  CREDULITY_score_X04 ~~ SCLK11_score_X04
  CREDULITY_score_X05 ~~ SCLK11_score_X05
  CREDULITY_score_X06 ~~ SCLK11_score_X06
  CREDULITY_score_X07 ~~ SCLK11_score_X07
  CREDULITY_score_X08 ~~ SCLK11_score_X08
'



# Das Credulity-SCL-K11-Modell über die imputierten Datensätze schätzen.

fit_clpm_manifest_credulity_sclk_w1_w8 <- lavaan.mi(
  model = clpm_manifest_credulity_sclk_w1_w8,
  data = credulity_sclk_data,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)



# Konvergenz, globale Modellpassung und mathematische Zulässigkeit des Modells getrennt prüfen.

summary_credulity_equal_ar_08 <- suppressWarnings(summary(
  fit_clpm_manifest_credulity_sclk_w1_w8,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_credulity_equal_ar_08


# Das vorherige Modell konvergierte und ergab keine Hinweise auf mathematisch unzulässige Modelllösungen. Da die globale Modellpassung nicht hinreichend war, werden die autoregressiven Koeffizienten nun frei über die Messintervalle geschätzt.

clpm_manifest_credulity_sclk_w1_w8_freeAR <- '
  # Frei über die Messintervalle geschätzte autoregressive Pfade

  CREDULITY_score_X02 ~ aC12*CREDULITY_score_X01
  CREDULITY_score_X03 ~ aC23*CREDULITY_score_X02
  CREDULITY_score_X04 ~ aC34*CREDULITY_score_X03
  CREDULITY_score_X05 ~ aC45*CREDULITY_score_X04
  CREDULITY_score_X06 ~ aC56*CREDULITY_score_X05
  CREDULITY_score_X07 ~ aC67*CREDULITY_score_X06
  CREDULITY_score_X08 ~ aC78*CREDULITY_score_X07

  SCLK11_score_X02    ~ aS12*SCLK11_score_X01
  SCLK11_score_X03    ~ aS23*SCLK11_score_X02
  SCLK11_score_X04    ~ aS34*SCLK11_score_X03
  SCLK11_score_X05    ~ aS45*SCLK11_score_X04
  SCLK11_score_X06    ~ aS56*SCLK11_score_X05
  SCLK11_score_X07    ~ aS67*SCLK11_score_X06
  SCLK11_score_X08    ~ aS78*SCLK11_score_X07


  # Zeitverzögerte Pfade mit je Richtung gleichgesetzten Koeffizienten

  # Credulity zu späterer Symptombelastung
  SCLK11_score_X02    ~ bCS*CREDULITY_score_X01
  SCLK11_score_X03    ~ bCS*CREDULITY_score_X02
  SCLK11_score_X04    ~ bCS*CREDULITY_score_X03
  SCLK11_score_X05    ~ bCS*CREDULITY_score_X04
  SCLK11_score_X06    ~ bCS*CREDULITY_score_X05
  SCLK11_score_X07    ~ bCS*CREDULITY_score_X06
  SCLK11_score_X08    ~ bCS*CREDULITY_score_X07

  # Symptombelastung zu späterer Credulity
  CREDULITY_score_X02 ~ bSC*SCLK11_score_X01
  CREDULITY_score_X03 ~ bSC*SCLK11_score_X02
  CREDULITY_score_X04 ~ bSC*SCLK11_score_X03
  CREDULITY_score_X05 ~ bSC*SCLK11_score_X04
  CREDULITY_score_X06 ~ bSC*SCLK11_score_X05
  CREDULITY_score_X07 ~ bSC*SCLK11_score_X06
  CREDULITY_score_X08 ~ bSC*SCLK11_score_X07


  # Kovarianzen innerhalb der Messzeitpunkte

  CREDULITY_score_X01 ~~ SCLK11_score_X01
  CREDULITY_score_X02 ~~ SCLK11_score_X02
  CREDULITY_score_X03 ~~ SCLK11_score_X03
  CREDULITY_score_X04 ~~ SCLK11_score_X04
  CREDULITY_score_X05 ~~ SCLK11_score_X05
  CREDULITY_score_X06 ~~ SCLK11_score_X06
  CREDULITY_score_X07 ~~ SCLK11_score_X07
  CREDULITY_score_X08 ~~ SCLK11_score_X08
'



# Das Credulity-SCL-K11-Modell mit freien autoregressiven Koeffizienten schätzen.

fit_clpm_manifest_credulity_sclk_w1_w8_freeAR <- lavaan.mi(
  model = clpm_manifest_credulity_sclk_w1_w8_freeAR,
  data = credulity_sclk_data,
  estimator = "MLR",
  meanstructure = TRUE,
  int.ov.free = TRUE,
  int.lv.free = FALSE,
  fixed.x = FALSE,
  auto.var = TRUE,
  auto.cov.lv.x = FALSE,
  auto.cov.y = FALSE
)



# Konvergenz, globale Modellpassung und mathematische Zulässigkeit der weniger restringierten Spezifikation getrennt prüfen.

summary_credulity_free_ar_08 <- suppressWarnings(summary(
  fit_clpm_manifest_credulity_sclk_w1_w8_freeAR,
  fit.measures = TRUE,
  standardized = TRUE
))

summary_credulity_free_ar_08


# Mit D4-Tests prüfen, ob die Gleichsetzung der autoregressiven Koeffizienten die relative Modellpassung verschlechtert. Diese Tests beurteilen nicht die globale Modellpassung.

lrt_trust_equalAR_vs_freeAR <- lavTestLRT.mi(
  fit_clpm_manifest_trust_sclk_w1_w8,
  fit_clpm_manifest_trust_sclk_w1_w8_freeAR,
  pool.method = "D4",
  asymptotic = TRUE
)

lrt_mistrust_equalAR_vs_freeAR <- lavTestLRT.mi(
  fit_clpm_manifest_mistrust_sclk_w1_w8,
  fit_clpm_manifest_mistrust_sclk_w1_w8_freeAR,
  pool.method = "D4",
  asymptotic = TRUE
)

lrt_credulity_equalAR_vs_freeAR <- lavTestLRT.mi(
  fit_clpm_manifest_credulity_sclk_w1_w8,
  fit_clpm_manifest_credulity_sclk_w1_w8_freeAR,
  pool.method = "D4",
  asymptotic = TRUE
)

extract_d4_row <- function(test, comparison) {
  test_df <- as.data.frame(test)
  test_row <- which(!is.na(test_df[["Chisq diff"]]))[1]

  data.frame(
    Vergleich = comparison,
    `D4-Chi-Quadrat-Differenz` = test_df[["Chisq diff"]][test_row],
    `df-Differenz` = test_df[["Df diff"]][test_row],
    p = test_df[["Pr(>Chisq)"]][test_row],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

pooled_lrt_overview_08 <- dplyr::bind_rows(
  extract_d4_row(
    lrt_trust_equalAR_vs_freeAR,
    "Trust: gleichgesetzte versus freie autoregressive Pfade"
  ),
  extract_d4_row(
    lrt_mistrust_equalAR_vs_freeAR,
    "Mistrust: gleichgesetzte versus freie autoregressive Pfade"
  ),
  extract_d4_row(
    lrt_credulity_equalAR_vs_freeAR,
    "Credulity: gleichgesetzte versus freie autoregressive Pfade"
  )
)

# Die Gleichsetzung der autoregressiven Koeffizienten verschlechterte die relative Modellpassung, während keines der bivariaten CLPMs eine hinreichende globale Modellpassung aufwies. Deshalb werden die autoregressiven Koeffizienten in der folgenden multivariaten Modellreihe zunächst frei geschätzt.
