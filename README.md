# Auswertungssyntax zu epistemischen Haltungen und allgemeiner Symptomlast

Dieses Repository enthält die R-Skripte zu der Masterarbeit *Einfluss der Veränderung des epistemischen Vertrauens auf die Symptomlast in der stationären Psychotherapie* von Leonardo Stuff. Die Skripte dokumentieren die Datenaufbereitung, die Behandlung fehlender Werte, die psychometrischen Prüfungen, die Entwicklung der Längsschnittmodelle, das finale Random-Intercept Cross-Lagged Panel Model (RI-CLPM) und die RMSEA-basierte Poweranalyse.

## Umfang der Veröffentlichung

Veröffentlicht wird ausschließlich die Auswertungssyntax. Das Repository enthält insbesondere keine:

- klinischen Rohdaten oder demografischen Daten,
- imputierten oder aufbereiteten Datensätze,
- HTML-Anhänge oder QMD-Dateien,
- erzeugten Tabellen, Abbildungen oder Modelloutputs,
- personenbezogenen Fallkennungen.

Die klinischen Daten können aus datenschutzrechtlichen und vertraglichen Gründen nicht öffentlich bereitgestellt werden. Die Skripte dokumentieren daher die Analyseschritte, können ohne die geschützten Eingabedateien jedoch nicht vollständig ausgeführt werden. Aus dem Repository ergibt sich kein Anspruch auf Zugang zu den Daten.

## Technische Voraussetzungen

Die Skripte wurden mit R 4.6.1 erstellt. Benötigt werden folgende zusätzliche R-Pakete:

```r
install.packages(c(
  "this.path",
  "dplyr",
  "tidyr",
  "tibble",
  "stringr",
  "readxl",
  "ggplot2",
  "knitr",
  "mice",
  "lavaan",
  "lavaan.mi",
  "moments",
  "semTools"
))
```

Die Skripte setzen ihr Arbeitsverzeichnis mit `this.path::this.dir()` auf den eigenen Speicherort. Geschützte Eingabedateien und erzeugte Zwischendateien werden deshalb im Verzeichnis `R/` erwartet. Die `.gitignore` verhindert, dass übliche Daten- und Ergebnisdateien versehentlich versioniert werden.

Die Dateien sind UTF-8-kodiert. Unter Windows ist deshalb eine UTF-8-fähige Locale erforderlich. Falls R nicht bereits mit einer solchen Locale gestartet wird, kann ein Skript beispielsweise aus einer laufenden R-Sitzung folgendermaßen eingelesen werden:

```r
Sys.setlocale("LC_CTYPE", "German_Germany.utf8")
source("R/A1_datenimport_und_aufbereitung.R", encoding = "UTF-8")
```

## Reihenfolge der Skripte

| Skript | Funktion |
|---|---|
| `A1_datenimport_und_aufbereitung.R` | Importiert und vereinheitlicht die klinischen Exporte, Mappingtabellen und demografischen Daten. Es erzeugt die aufbereiteten Ausgangsobjekte für die nachfolgenden Analysen. |
| `A2_deskriptive_statistik.R` | Berechnet deskriptive Stichproben- und Skalenkennwerte, Reliabilitäten sowie deskriptive Korrelationen. |
| `A3_voranalyse_fehlender_werte.R` | Untersucht Itemfehlwerte, fehlende Skalenwerte und Ausfallverläufe. Es bereitet außerdem die Variablen und Hilfsinformationen für die multiple Imputation vor. |
| `A4_multiple_imputation.R` | Spezifiziert und berechnet die multiple Imputation und erzeugt die vollständigen Analysedatensätze einschließlich passiv berechneter Skalenwerte. |
| `A5_messmodelle_je_messzeitpunkt.R` | Prüft die ETMCQ- und SCL-K11-Messmodelle getrennt für die vorgesehenen Messzeitpunkte. |
| `A6_longitudinale_messmodelle.R` | Prüft longitudinale ETMCQ-Messmodelle mit unterschiedlichen Kovarianzspezifikationen. Der besonders rechenintensive Vollmodellblock ist im Skript dokumentiert, aber auskommentiert. |
| `A7_single_indicator_modelle.R` | Prüft Single-Indicator-Modelle mit festgelegten Messfehlervarianzen, jeweils mit und ohne Random Intercept. |
| `A8_manifeste_longitudinale_modelle.R` | Prüft bivariate manifeste Längsschnittmodelle für die drei ETMCQ-Subskalen und die SCL-K11. |
| `A9_manifestes_multivariates_ri_clpm.R` | Spezifiziert und schätzt das finale multivariate RI-CLPM und berechnet die zugehörigen Modell- und Parameterdiagnostiken. |
| `A10_rmsea_basierte_poweranalyse.R` | Berechnet die RMSEA-basierte Power der festgelegten Tests der globalen Modellpassung. Das Skript ist von den geschützten klinischen Eingabedaten unabhängig. |

Für den vollständigen Analyseablauf sind A.1 bis A.9 in der nummerierten Reihenfolge auszuführen. A.10 kann unabhängig davon ausgeführt werden. Abhängig von Rechnerausstattung und Zahl der Imputationen können insbesondere die Imputations- und Strukturgleichungsmodelle erhebliche Rechenzeit und Arbeitsspeicher beanspruchen.

## Ergebnisse und Reproduzierbarkeit

Die Skripte enthalten keine eingebetteten numerischen Ergebnisse. Bei Ausführung mit den geschützten Eingabedaten erzeugen beziehungsweise zeigen sie jedoch Analyseobjekte, Diagnostiken, Tabellen und Abbildungen an. Diese erzeugten Dateien sind nicht Bestandteil der Veröffentlichung.

Die in der Masterarbeit berichteten Ergebnisse beziehen sich auf die dort dokumentierte Datengrundlage und Analysespezifikation. Ohne dieselben geschützten Eingabedaten ist eine numerisch identische Reproduktion nicht möglich.

## Zitieren

Die maschinenlesbaren Zitationsangaben stehen in `CITATION.cff`. Der aktuelle Quellcode wird unter [github.com/gxchbjsn7s-debug/epistemische-haltungen-ri-clpm](https://github.com/gxchbjsn7s-debug/epistemische-haltungen-ri-clpm) bereitgestellt. Nach der Veröffentlichung eines versionierten Releases wird in der Masterarbeit zusätzlich der versionsspezifische Zenodo-DOI angegeben.

## Lizenz

Die Inhalte dieses Repositorys werden, soweit nicht anders angegeben, unter der Lizenz [Creative Commons Namensnennung–Nicht kommerziell 4.0 International](https://creativecommons.org/licenses/by-nc/4.0/) (`CC-BY-NC-4.0`) veröffentlicht. Die Inhalte dürfen unter Namensnennung geteilt und bearbeitet, jedoch nicht für kommerzielle Zwecke verwendet werden. Der vollständige Lizenzhinweis steht in `LICENSE`.
