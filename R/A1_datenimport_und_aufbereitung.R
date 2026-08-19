# Datenimport und Aufbereitung

# Das Arbeitsverzeichnis wird auf den Speicherort des Skripts gesetzt.
setwd(this.path::this.dir())

# Die für Datenaufbereitung und nachfolgende Analysen benötigten Pakete werden geladen.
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

# Hilfsfunktionen vereinheitlichen Speicherpfade und das Speichern der Zwischendateien.
path_out <- function(...) file.path(getwd(), ...)

save_object <- function(x, file) {
  saveRDS(x, path_out(file))
  invisible(path_out(file))
}

# Die Rohdatenexporte, Mappingtabellen und demografischen Daten werden festgelegt und auf Verfügbarkeit geprüft.
raw_files <- list(
  AKM = c(
    "AKM und Tagesklinik AKM_clinicaldata.csv",
    "Neu_AKM und Tagesklinik AKM_clinicaldata.csv"
  ),
  MITSCH = c(
    "Mitscherlich und Tagesklinik Mitscherlich_clinicaldata.csv",
    "Neu_Mitscherlich und Tagesklinik Mitscherlich_clinicaldata.csv"
  )
)

meta_files <- list(
  AKM = "ZuordnungAKM.xlsx",
  MITSCH = "ZuordnungMITSCH.xlsx"
)

admin_file <- "KENNZAHLEN.csv"

required_files <- c(unlist(raw_files), unlist(meta_files), admin_file)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "Required input files are missing in the current working directory: ",
    paste(missing_files, collapse = "; "),
    call. = FALSE
  )
}

data.frame(
  input = c(
    paste0("AKM_raw_", seq_along(raw_files$AKM)),
    paste0("MITSCH_raw_", seq_along(raw_files$MITSCH)),
    "AKM_meta", "MITSCH_meta", "KENNZAHLEN"
  ),
  file = basename(c(raw_files$AKM, raw_files$MITSCH, meta_files$AKM, meta_files$MITSCH, admin_file))
)

# Hilfsfunktionen vereinheitlichen den Import, die Spaltennamen und die Auswahl der benötigten Variablen.
to_num <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA
  x <- gsub(",", ".", x)
  suppressWarnings(as.numeric(x))
}

read_semicolon_csv <- function(file, encoding = "Latin1") {
  utils::read.csv2(
    file,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fileEncoding = encoding,
    colClasses = "character",
    na.strings = c("", "NA")
  )
}

read_comma_csv <- function(file, encoding = "Latin1") {
  utils::read.csv(
    file,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fileEncoding = encoding,
    colClasses = "character",
    na.strings = c("", "NA")
  )
}

check_csv_import <- function(data, file_label) {
  if (ncol(data) == 1) {
    stop(
      file_label,
      " wurde nur als eine Spalte eingelesen. Bitte Trennzeichen der CSV prüfen. ",
      "Gefundener Spaltenname: ",
      names(data)[1],
      call. = FALSE
    )
  }
  invisible(data)
}

repair_raw_header_names <- function(raw_data) {
  raw_data <- as.data.frame(raw_data, stringsAsFactors = FALSE, check.names = FALSE)
  new_names <- trimws(names(raw_data))
  new_names[new_names == "" | is.na(new_names)] <- paste0("X", which(new_names == "" | is.na(new_names)))
  names(raw_data) <- make.unique(new_names, sep = "_")
  raw_data
}

read_raw_site <- function(files, station) {
  dplyr::bind_rows(lapply(files, function(file) {
    raw_part <- read_comma_csv(file, encoding = "Latin1")
    check_csv_import(raw_part, paste0(station, ": ", basename(file)))
    repair_raw_header_names(raw_part) |>
      dplyr::mutate(source_file = basename(file))
  }))
}

prepare_raw <- function(raw_data) {
  raw_data <- repair_raw_header_names(raw_data)

  if (!"Subject" %in% names(raw_data) && all(paste0("X", 1:5) %in% names(raw_data))) {
    names(raw_data)[match(paste0("X", 1:5), names(raw_data))] <- c(
      "Subject",
      "RepeatKey",
      "PatientID",
      "Creation_Date",
      "Creation_Time"
    )
  }

  if (!"Subject" %in% names(raw_data)) {
    stop(
      "Die Rohdaten enthalten keine Spalte 'Subject'. Erste Spaltennamen: ",
      paste(head(names(raw_data), 25), collapse = " | "),
      call. = FALSE
    )
  }

  raw_data |>
    dplyr::filter(is.na(RepeatKey) | trimws(as.character(RepeatKey)) %in% c("", "1", "1.0"))
}

select_keep_columns <- function(raw_data, meta, station) {
  meta_keep <- meta |>
    dplyr::filter(keep == "yes") |>
    dplyr::pull(Bezeichnung) |>
    as.character()

  meta_key <- make.names(meta_keep)
  raw_key <- make.names(names(raw_data))

  keep_cols <- names(raw_data)[raw_key %in% meta_key]
  id_cols <- intersect(
    c("Subject", "RepeatKey", "PatientID", "Creation_Date", "Creation_Time", "source_file"),
    names(raw_data)
  )
  keep_cols <- unique(c(id_cols, keep_cols))

  missing_key_values <- setdiff(meta_key, raw_key)

  missing_keys <- data.frame(
    station = rep(station, length(missing_key_values)),
    missing_key = missing_key_values,
    stringsAsFactors = FALSE
  )

  list(
    data = raw_data |> dplyr::select(dplyr::all_of(keep_cols)),
    missing_keys = missing_keys,
    keep_column_count = length(keep_cols)
  )
}

# Die stationsinterne Gruppenzuordnung wird aus den verfügbaren EDE-Q8-Angaben abgeleitet.
derive_group <- function(raw_data, meta) {
  edeq8_names <- meta |>
    dplyr::mutate(Skala_clean = toupper(stringr::str_trim(as.character(Skala)))) |>
    dplyr::filter(Skala_clean == "EDEQ8") |>
    dplyr::pull(Bezeichnung) |>
    as.character() |>
    unique()

  edeq8_key <- make.names(edeq8_names)
  raw_key <- make.names(names(raw_data))
  edeq8_cols <- names(raw_data)[raw_key %in% edeq8_key]

  if (length(edeq8_cols) == 0) {
    stop("Keine EDE-Q8-Spalten im Rohdatensatz gefunden.", call. = FALSE)
  }

  edeq8_sum <- rowSums(
    as.data.frame(lapply(raw_data[, edeq8_cols, drop = FALSE], to_num)),
    na.rm = TRUE
  )

  list(
    group = ifelse(edeq8_sum > 0, "ED", "S"),
    edeq8_sum = edeq8_sum,
    edeq8_cols = edeq8_cols
  )
}

# Technisch duplizierte SE-Variablen werden auf eine gemeinsame Inhaltsvariable zurückgeführt.
first_non_na <- function(df, cols) {
  out <- df[[cols[1]]]
  if (length(cols) > 1) {
    for (j in cols[-1]) out <- dplyr::coalesce(out, df[[j]])
  }
  out
}

merge_se_duplicates <- function(df) {
  nms <- names(df)
  se_cols <- grep("__SE\\.[0-9]+$", nms, value = TRUE)
  if (length(se_cols) == 0) return(df)

  base <- sub("__SE\\.[0-9]+$", "", se_cols)
  groups <- split(se_cols, base)

  for (b in names(groups)) {
    cols <- groups[[b]]
    if (length(cols) > 1) {
      df[[b]] <- first_non_na(df, cols)
      df[cols] <- NULL
    } else {
      names(df)[match(cols, names(df))] <- b
    }
  }

  df
}

# Demografische Angaben werden über eine einheitliche Subjektkennung aufbereitet.
read_admin_data <- function(file) {
  admin <- read_semicolon_csv(file, encoding = "Latin1")
  admin_names <- trimws(names(admin))
  empty_admin_names <- admin_names == "" | is.na(admin_names)
  admin_names[empty_admin_names] <- paste0("unnamed_admin_col_", which(empty_admin_names))
  names(admin) <- make.unique(admin_names, sep = "_")

  admin <- admin |>
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ trimws(as.character(.x))))

  if (!"Fall" %in% names(admin)) {
    stop("Die administrative Datei enthält keine Spalte 'Fall'.", call. = FALSE)
  }

  admin_selected <- admin |>
    dplyr::transmute(
      Subject_raw = stringr::str_pad(Fall, width = 10, pad = "0"),
      has_admin_match = TRUE,
      Alter = to_num(Alter),
      Geschlecht = as.character(Geschl),
      Verweildauer = to_num(.data[["Verweild."]]),
      Anz_Diagnosen = to_num(.data[["Anz.Diag."]])
    )

  duplicate_admin_keys <- admin_selected |>
    dplyr::count(Subject_raw) |>
    dplyr::filter(n > 1)

  if (nrow(duplicate_admin_keys) > 0) {
    stop(
      "Die administrative Datei enthält doppelte Fallkennungen nach der zehnstelligen Formatierung: ",
      nrow(duplicate_admin_keys),
      " doppelte Kennung(en).",
      call. = FALSE
    )
  }

  admin_selected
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

# Die Variablennamen der Stationsexporte werden mithilfe der Mappingtabellen vereinheitlicht.
build_mapping <- function(meta) {
  meta |>
    dplyr::transmute(
      Bezeichnung = as.character(Bezeichnung),
      T = stringr::str_trim(as.character(T)),
      Skala = stringr::str_trim(as.character(Skala)),
      Subskala = stringr::str_trim(as.character(Subskala)),
      Itemnr = as.character(Itemnr),
      SE_code = stringr::str_extract(as.character(Bezeichnung), "^SE\\.[0-9]+")
    ) |>
    dplyr::mutate(
      Subskala = ifelse(Subskala == "#WERT!" | Subskala == "" | is.na(Subskala), NA, Subskala),
      Itemnr_str = as.character(Itemnr),
      T_clean = ifelse(
        stringr::str_detect(T, "^X\\d+$"),
        paste0("X", stringr::str_pad(sub("^X", "", T), 2, pad = "0")),
        T
      ),
      base_name = ifelse(
        is.na(Subskala),
        paste(T_clean, Skala, Itemnr, sep = "."),
        paste(T_clean, Skala, Subskala, Itemnr, sep = ".")
      ),
      base_name = make.names(base_name),
      new_name = paste0(base_name, "__", SE_code)
    ) |>
    dplyr::select(Bezeichnung, new_name)
}

rename_by_mapping <- function(data, meta, station) {
  mapping <- build_mapping(meta)

  old_names <- names(data)
  old_key <- make.names(old_names)
  map_key <- make.names(mapping$Bezeichnung)

  mapping_match <- mapping[map_key %in% old_key, ]
  from <- old_names[match(make.names(mapping_match$Bezeichnung), old_key)]
  to <- mapping_match$new_name

  names(data)[match(from, names(data))] <- to

  se_cols <- grep("__SE\\.[0-9]+$", names(data), value = TRUE)

  duplicate_log <- data.frame(
    station = rep(station, length(se_cols)),
    base_name = sub("__SE\\.[0-9]+$", "", se_cols),
    original_name = se_cols,
    stringsAsFactors = FALSE
  )

  list(
    data = merge_se_duplicates(data),
    mapping = mapping,
    matched_mapping = mapping_match,
    duplicate_log = duplicate_log
  )
}

# Die Zielitems und potenziellen Hilfsvariablen werden für die weiteren Analyseschritte festgelegt.
build_main_item_cols <- function() {
  etmcq_keep <- list(
    TRUST = c(1, 2, 12, 13, 18),
    MISTRUST = c(9, 14, 15),
    CREDULITY = c(7, 10, 16, 17)
  )

  etmcq_cols <- c()
  sclk11_cols <- c()

  for (tp in 1:8) {
    tp_tag <- sprintf("X%02d", tp)

    etmcq_cols <- c(
      etmcq_cols,
      paste(tp_tag, "ETMCQ", "TRUST", sprintf("%03d", etmcq_keep$TRUST), sep = "."),
      paste(tp_tag, "ETMCQ", "MISTRUST", sprintf("%03d", etmcq_keep$MISTRUST), sep = "."),
      paste(tp_tag, "ETMCQ", "CREDULITY", sprintf("%03d", etmcq_keep$CREDULITY), sep = ".")
    )

    sclk11_cols <- c(
      sclk11_cols,
      paste(tp_tag, "SCLK11", sprintf("%03d", 1:11), sep = ".")
    )
  }

  c(etmcq_cols, sclk11_cols)
}

build_aux_cols <- function(data_names) {
  weekly_patterns_aux <- c(
    "^X0[1-8]\\.GAD2\\.",
    "^X0[1-8]\\.PHQ2\\.",
    "^X0[1-8]\\.WAISR\\."
  )

  data_names[
    Reduce(`|`, lapply(weekly_patterns_aux, function(p) grepl(p, data_names)))
  ]
}

# Die Rohdatenexporte, Mappingtabellen und demografischen Daten werden eingelesen und technisch geprüft.
raw_file_dimensions <- dplyr::bind_rows(lapply(names(raw_files), function(station) {
  dplyr::bind_rows(lapply(raw_files[[station]], function(file) {
    raw_part <- read_comma_csv(file, encoding = "Latin1")
    check_csv_import(raw_part, paste0(station, ": ", basename(file)))
    data.frame(
      station = station,
      file = basename(file),
      rows = nrow(raw_part),
      columns = ncol(raw_part),
      stringsAsFactors = FALSE
    )
  }))
}))

AKM_raw <- read_raw_site(raw_files$AKM, "AKM")
MITSCH_raw <- read_raw_site(raw_files$MITSCH, "MITSCH")
AKM_meta <- readxl::read_excel(meta_files$AKM, col_types = "text")
MITSCH_meta <- readxl::read_excel(meta_files$MITSCH, col_types = "text")
admin_data <- read_admin_data(admin_file)

raw_file_dimensions

data.frame(
  file = c("AKM_raw", "MITSCH_raw", "AKM_meta", "MITSCH_meta", "KENNZAHLEN"),
  rows = c(nrow(AKM_raw), nrow(MITSCH_raw), nrow(AKM_meta), nrow(MITSCH_meta), nrow(admin_data)),
  columns = c(ncol(AKM_raw), ncol(MITSCH_raw), ncol(AKM_meta), ncol(MITSCH_meta), ncol(admin_data))
)

data.frame(
  file = c("AKM_raw", "MITSCH_raw"),
  first_columns = c(
    paste(head(names(AKM_raw), 10), collapse = " | "),
    paste(head(names(MITSCH_raw), 10), collapse = " | ")
  )
)

# Die Stationsdateien werden getrennt vorbereitet, relevante Spalten ausgewählt und Gruppenzuordnungen ergänzt.
AKM_prepared <- prepare_raw(AKM_raw)
MITSCH_prepared <- prepare_raw(MITSCH_raw)

data.frame(
  station = c("AKM", "MITSCH"),
  rows = c(nrow(AKM_prepared), nrow(MITSCH_prepared)),
  columns = c(ncol(AKM_prepared), ncol(MITSCH_prepared))
)

data.frame(
  station = c("AKM", "MITSCH"),
  has_subject = c("Subject" %in% names(AKM_prepared), "Subject" %in% names(MITSCH_prepared)),
  has_repeatkey = c("RepeatKey" %in% names(AKM_prepared), "RepeatKey" %in% names(MITSCH_prepared)),
  unique_subjects = c(
    dplyr::n_distinct(AKM_prepared$Subject),
    dplyr::n_distinct(MITSCH_prepared$Subject)
  )
)

AKM_keep <- select_keep_columns(AKM_prepared, AKM_meta, "AKM")
MITSCH_keep <- select_keep_columns(MITSCH_prepared, MITSCH_meta, "MITSCH")

data.frame(
  station = c("AKM", "MITSCH"),
  n_missing_keys = c(nrow(AKM_keep$missing_keys), nrow(MITSCH_keep$missing_keys)),
  kept_columns = c(AKM_keep$keep_column_count, MITSCH_keep$keep_column_count)
)

AKM_group <- derive_group(AKM_prepared, AKM_meta)
MITSCH_group <- derive_group(MITSCH_prepared, MITSCH_meta)

AKM_tidy <- AKM_keep$data |>
  dplyr::mutate(EDEQ8_sum = AKM_group$edeq8_sum, Group = AKM_group$group)

MITSCH_tidy <- MITSCH_keep$data |>
  dplyr::mutate(EDEQ8_sum = MITSCH_group$edeq8_sum, Group = MITSCH_group$group)

dplyr::bind_rows(
  AKM_tidy |> dplyr::count(Group, name = "n") |> dplyr::mutate(station = "AKM", .before = 1),
  MITSCH_tidy |> dplyr::count(Group, name = "n") |> dplyr::mutate(station = "MITSCH", .before = 1)
)

# Die Variablennamen werden harmonisiert, technische Duplikate zusammengeführt und die Stationsdatensätze verbunden.
AKM_renamed <- rename_by_mapping(AKM_tidy, AKM_meta, "AKM")
MITSCH_renamed <- rename_by_mapping(MITSCH_tidy, MITSCH_meta, "MITSCH")

data.frame(
  station = c("AKM", "MITSCH"),
  n_duplicate_log_rows = c(nrow(AKM_renamed$duplicate_log), nrow(MITSCH_renamed$duplicate_log))
)

AKM_wide_all <- AKM_renamed$data |>
  dplyr::mutate(Station = "AKM", .before = 1)

MITSCH_wide_all <- MITSCH_renamed$data |>
  dplyr::mutate(Station = "MITSCH", .before = 1)

dat_wide_all <- dplyr::bind_rows(AKM_wide_all, MITSCH_wide_all)

dim(dat_wide_all)

# Der Analysedatensatz wird auf Identifikationsvariablen, Zielitems und potenzielle Hilfsvariablen begrenzt.
info_cols <- c("Station", "Subject", "RepeatKey", "Creation_Date", "Creation_Time", "Group")
technical_cols <- "source_file"
item_cols_main <- build_main_item_cols()
weekly_cols_aux <- build_aux_cols(names(dat_wide_all))

data.frame(
  info_cols = length(info_cols),
  technical_cols = length(technical_cols),
  main_items = length(item_cols_main),
  weekly_aux = length(weekly_cols_aux)
)

dat_wide_filtered <- dat_wide_all |>
  dplyr::select(dplyr::all_of(c(info_cols, technical_cols, item_cols_main, weekly_cols_aux)))

dat_wide_filtered$n_obs <- rowSums(!is.na(dat_wide_filtered[, item_cols_main, drop = FALSE]))

empty_main_rows <- dat_wide_filtered |>
  dplyr::filter(n_obs == 0) |>
  dplyr::select(dplyr::all_of(info_cols), n_obs)

dat_wide_filtered <- dat_wide_filtered |>
  dplyr::filter(n_obs > 0) |>
  dplyr::select(-n_obs)

nrow(empty_main_rows)
dim(dat_wide_filtered)

# Überlappende Exportstände werden datenbasiert bereinigt und stationsübergreifende Doppelungen eindeutig gekennzeichnet.
dat_wide_filtered <- dat_wide_filtered |>
  dplyr::mutate(
    n_observed = rowSums(!is.na(dplyr::across(dplyr::all_of(item_cols_main)))),
    source_generation = dplyr::if_else(grepl("^Neu_", source_file), "neu", "bisherig"),
    source_generation_rank = dplyr::if_else(source_generation == "neu", 2L, 1L)
  )

dup_subjects_before <- dat_wide_filtered |>
  dplyr::count(Subject, name = "n_rows") |>
  dplyr::filter(n_rows > 1)

dup_subject_station_before <- dat_wide_filtered |>
  dplyr::count(Subject, Station, name = "n_rows") |>
  dplyr::filter(n_rows > 1)

dup_overview_summary <- data.frame(
  n_duplicate_subjects_before_cleanup = nrow(dup_subjects_before),
  n_duplicate_rows_before_cleanup = sum(dup_subjects_before$n_rows),
  n_within_station_duplicate_subjects = nrow(dup_subject_station_before)
)

dup_overview_by_station <- dat_wide_filtered |>
  dplyr::semi_join(dup_subjects_before, by = "Subject") |>
  dplyr::count(Station, Group, source_generation, name = "n_rows") |>
  dplyr::arrange(Station, Group, source_generation)

dup_information_by_source <- dat_wide_filtered |>
  dplyr::semi_join(dup_subject_station_before, by = c("Subject", "Station")) |>
  dplyr::group_by(Station, source_generation) |>
  dplyr::summarise(
    n_rows = dplyr::n(),
    mean_observed_target_items = mean(n_observed, na.rm = TRUE),
    min_observed_target_items = min(n_observed, na.rm = TRUE),
    max_observed_target_items = max(n_observed, na.rm = TRUE),
    .groups = "drop"
  )

dup_overview_summary
dup_overview_by_station
dup_information_by_source

rows_before_within_station_cleanup <- nrow(dat_wide_filtered)

dat_wide_filtered <- dat_wide_filtered |>
  dplyr::group_by(Subject, Station) |>
  dplyr::arrange(
    dplyr::desc(n_observed),
    dplyr::desc(source_generation_rank),
    .by_group = TRUE
  ) |>
  dplyr::slice(1) |>
  dplyr::ungroup()

within_station_cleanup_summary <- data.frame(
  rows_before_within_station_cleanup = rows_before_within_station_cleanup,
  rows_after_within_station_cleanup = nrow(dat_wide_filtered),
  rows_removed_by_within_station_cleanup = rows_before_within_station_cleanup - nrow(dat_wide_filtered)
)

cross_station_duplicates <- dat_wide_filtered |>
  dplyr::count(Subject, name = "n_rows") |>
  dplyr::filter(n_rows > 1)

dat_wide_filtered <- dat_wide_filtered |>
  dplyr::group_by(Subject) |>
  dplyr::mutate(is_cross_station_duplicate = dplyr::n() > 1) |>
  dplyr::mutate(Subject = dplyr::if_else(is_cross_station_duplicate, paste0(Subject, "_", Station), Subject)) |>
  dplyr::ungroup() |>
  dplyr::select(-n_observed, -source_generation, -source_generation_rank, -is_cross_station_duplicate, -source_file)

duplicate_check <- dat_wide_filtered |>
  dplyr::count(Subject) |>
  dplyr::filter(n > 1)

within_station_cleanup_summary
data.frame(n_cross_station_duplicate_subjects_before_suffix = nrow(cross_station_duplicates))
data.frame(n_duplicate_subjects_after_cleanup = nrow(duplicate_check))

# Die finale Analysestichprobe wird zunächst nach Station beschrieben.
station_counts <- dat_wide_filtered |>
  dplyr::count(Station, name = "n_patienten")

station_counts

# Demografische Angaben werden verknüpft und Fälle ohne zuordenbaren Eintrag ausgeschlossen.
final_ids <- dat_wide_filtered |>
  dplyr::select(Subject, Station) |>
  dplyr::distinct() |>
  dplyr::mutate(Subject_raw = sub("_(AKM|MITSCH)$", "", Subject))

admin_join <- final_ids |>
  dplyr::left_join(admin_data, by = "Subject_raw") |>
  dplyr::mutate(has_admin_match = dplyr::coalesce(has_admin_match, FALSE))

admin_join_summary <- data.frame(
  n_final = nrow(final_ids),
  n_with_admin_match = sum(admin_join$has_admin_match),
  n_without_admin_match = sum(!admin_join$has_admin_match),
  n_after_admin_filter = sum(admin_join$has_admin_match)
)

admin_join_summary

admin_subjects_keep <- admin_join |>
  dplyr::filter(has_admin_match) |>
  dplyr::pull(Subject)

dat_wide_filtered <- dat_wide_filtered |>
  dplyr::filter(Subject %in% admin_subjects_keep) |>
  dplyr::left_join(
    admin_join |>
      dplyr::filter(has_admin_match) |>
      dplyr::select(Subject, Alter, Geschlecht, Verweildauer, Anz_Diagnosen),
    by = "Subject"
  )

# Alter und Geschlecht werden für die finale Analysestichprobe deskriptiv zusammengefasst.
age_summary <- dat_wide_filtered |>
  dplyr::summarise(
    n_mit_alter = sum(!is.na(Alter)),
    mittelwert = mean(Alter, na.rm = TRUE),
    sd = stats::sd(Alter, na.rm = TRUE),
    minimum = min(Alter, na.rm = TRUE),
    maximum = max(Alter, na.rm = TRUE)
  )

age_summary

gender_counts_total <- dat_wide_filtered |>
  dplyr::mutate(Geschlecht_label = label_gender(Geschlecht)) |>
  dplyr::count(Geschlecht_label, name = "n") |>
  dplyr::arrange(Geschlecht_label)

gender_counts_total

gender_counts_by_station <- dat_wide_filtered |>
  dplyr::mutate(Geschlecht_label = label_gender(Geschlecht)) |>
  dplyr::count(Station, Geschlecht_label, name = "n") |>
  dplyr::arrange(Station, Geschlecht_label)

gender_counts_by_station

# Der vorbereitete Datensatz und die benötigten Variablenlisten werden für die folgenden Analysen gespeichert.
save_object(dat_wide_filtered, "dat_wide_filtered.rds")
save_object(item_cols_main, "item_cols_main.rds")
save_object(weekly_cols_aux, "weekly_cols_aux.rds")
save_object(info_cols, "info_cols.rds")
save_object(c("Alter", "Geschlecht", "Verweildauer", "Anz_Diagnosen"), "admin_cols.rds")
