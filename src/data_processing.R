build_temp <- function(rast_temp, adm_shapes) {
  df_temp <- (
    rast_temp
    %>% exactextractr::exact_extract(
      adm_shapes,
      fun = "max",
      # fun = "weighted_mean",
      # weights = "area",
      max_cells_in_memory = 176067000,
      append_cols = c("country", "adm_code", "adm_name")
    )
  )
  colnames(df_temp) <- c("country", "adm_code", "adm_name", as.character(terra::time(rast_temp)))
  
  df_temp <- (
    df_temp
    %>% pivot_longer(
      cols = -c("country", "adm_code", "adm_name"),
      names_to = "date",
      values_to = "temp_2m_max"
    )
    %>% mutate(
      date = as.Date(date, format = "%Y-%m-%d"),
      temp_2m_max = temp_2m_max - 273.15
    )
  )
  df_temp
}

build_weighted_temp <- function(country_map, rast_temp, rast_pop, adm_pop, adm_shapes) {
  rast_temp_country <- rast_temp %>% terra::crop(terra::vect(adm_shapes))
  dfs_temp_daily <- list()
  times <- terra::time(rast_temp_country)
  thresholds <- round(quantile(seq_along(times), probs = c(0, 0.25, 0.5, 0.75, 1)))
  for (i in seq_along(times)) {
    if (i %in% thresholds) {
      thresh_idx <- which(thresholds == i)
      print(paste0(names(thresh_idx), " complete"))
    }
    rast_temp_fine <- terra::resample(rast_temp[[i]], rast_pop)
    rast_temp_weighted <- rast_temp_fine * rast_pop
    dfs_temp_daily[[i]] <- (
      rast_temp_weighted
      %>% exactextractr::exact_extract(
        adm_shapes,
        fun = function(values, coverage_fraction) sum(values * coverage_fraction, na.rm = TRUE),
        max_cells_in_memory = 176067000,
        append_cols = c("country", "adm_code"),
        progress = FALSE
      )
      %>% merge(
        adm_pop,
        by = "adm_code",
        all.x = TRUE
      )
      %>% mutate(
        date = as.Date(times[i], format = "%Y-%m-%d"),
        temp_2m_max = (result / pop) - 273.15
      )
    )
  }
  df_temp <- (
    bind_rows(dfs_temp_daily)
    %>% select(-c(pop, result))
    %>% relocate(country)
  )
  df_temp
}


build_utci <- function(data_dir, adm_shapes) {
  print(paste0("Starting UTCI data processing"))
  rast_files <- list.files(data_dir, pattern = "^ECMWF_utci_daily_stats", full.names = TRUE, recursive = TRUE)
  thresholds <- round(quantile(seq_along(rast_files), probs = c(0, 0.25, 0.5, 0.75, 1)))
  dfs_utci_daily <- list()
  for (i in seq_along(rast_files)) {
    if (i %in% thresholds) {
      thresh_idx <- which(thresholds == i)
      print(paste0(names(thresh_idx), " complete"))
    }
    rast_utci <- terra::rast(rast_files[[i]])["utci_daily_max"]
    date <- str_split_i(terra::time(rast_utci)[[1]], " ", 1)
    dfs_utci_daily[[i]] <- (
      rast_utci
      %>% exactextractr::exact_extract(
        adm_shapes,
        # fun = "weighted_mean",
        # weights = "area",
        fun = "max",
        max_cells_in_memory = 176067000,
        append_cols = c("district"),
        progress = FALSE
      )
      %>% mutate(
        date = as.Date(date, format = "%Y-%m-%d"),
        utci_max = max - 273.15
      )
    )
  }
  df_utci <- (
    bind_rows(dfs_utci_daily)
    %>% select(-max)
  )
  df_utci
}

build_weighted_utci <- function(data_dir, rast_pop, adm_pop, adm_shapes, age_disag = FALSE) {
  if (age_disag) {
    file_name = "age_weighted_utci_max_daily_by_adm2"
  } else {
    file_name = "weighted_utci_max_daily_by_adm2"
  }
  dfs_utci_daily <- lst()
  rast_files <- list.files(data_dir, pattern = "^ECMWF_utci_daily_stats", full.names = TRUE, recursive = TRUE)
  thresholds <- round(quantile(seq_along(rast_files), probs = c(0, 0.25, 0.5, 0.75, 1)))
  for (i in seq_along(rast_files)) {
    if (i %in% thresholds) {
      thresh_idx <- which(thresholds == i)
      print(paste0(names(thresh_idx), " complete"))
    }
    rast_utci <- terra::rast(rast_files[[i]])["utci_daily_max"]
    date <- terra::time(rast_utci)[[1]]
    rast_utci_fine <- terra::resample(rast_utci, rast_pop)
    rast_utci_weighted <- rast_utci_fine * rast_pop
    dfs_utci_daily[[i]] <- (
      rast_utci_weighted
      %>% exactextractr::exact_extract(
        adm_shapes,
        fun = function(values, coverage_fraction) sum(values * coverage_fraction, na.rm = TRUE),
        max_cells_in_memory = 176067000,
        append_cols = c("district"),
        progress = FALSE
      )
      %>% merge(
        adm_pop,
        by = c("district"),
        all.x = TRUE
      )
      %>% mutate(
        date = as.Date(date, format = "%Y-%m-%d"),
        utci_max = (result / pop) - 273.15
      )
    )
  }
  df_utci <- (
    bind_rows(dfs_utci_daily)
    %>% select(-c(pop, result))
  )
  df_utci
}

build_spei <- function(rast_spei, adm_shapes, start_date) {
  print(paste0("Starting SPEI data processing"))
  rast_times <- terra::time(rast_spei)
  ids <- which(rast_times >= start_date)
  rast_spei <- rast_spei %>% terra::subset(ids)
  dates <- as.character(terra::time(rast_spei))
  df_spei <- (
    rast_spei
    %>% exactextractr::exact_extract(
      adm_shapes,
      # fun = "weighted_mean",
      # weights = "area",
      fun = "min",
      max_cells_in_memory = 176067000,
      append_cols = c("district"),
      progress = FALSE
    )
  )
  colnames(df_spei) <- c("district", dates)
  df_spei <- (
    df_spei
    %>% pivot_longer(
      cols = -c("district"),
      names_to = "date",
      values_to = "spei"
    )
    %>% mutate(
      date = as.Date(date, format = "%Y-%m-%d")
    )
  )
  df_spei %>% write_csv(file.path(proc_data_dir, "spei_by_adm2.csv"))
  df_spei
}

build_weighted_spei <- function(
    rast_spei, 
    rast_pop, 
    adm_pop,
    adm_shapes, 
    start_date, 
    age_disag = FALSE
) {
  if (age_disag) {
    file_name = "age_weighted_spei_by_adm2"
  } else {
    file_name = "weighted_spei_by_adm2"
  }
  dfs_spei_times <- list()
  rast_times <- terra::time(rast_spei)
  ids <- which(rast_times >= start_date)
  start_id <- ids[1]
  rast_times <- rast_times[ids]
  thresholds <- round(quantile(seq_along(rast_times), probs = c(0, 0.25, 0.5, 0.75, 1)))
  for (i in seq_along(rast_times)) {
    if (i %in% thresholds) {
      thresh_idx <- which(thresholds == i)
      print(paste0(names(thresh_idx), " complete"))
    }
    rast_spei_time  <- (
      rast_spei[[paste0("spei_", start_id + i - 1)]]
      %>% terra::crop(terra::ext(country_coords))
    )
    rast_spei_time_fine <- terra::resample(rast_spei_time, rast_pop)
    rast_spei_weighted <- rast_spei_time_fine * rast_pop
    dfs_spei_times[[i]] <- (
      rast_spei_weighted
      %>% exactextractr::exact_extract(
        adm_shapes,
        fun = function(values, coverage_fraction) sum(values * coverage_fraction, na.rm = TRUE),
        max_cells_in_memory = 176067000,
        append_cols = c("district"),
        progress = FALSE
      )
      %>% merge(
        adm_pop,
        by = c("district"),
        all.x = TRUE
      )
      %>% mutate(
        date = as.Date(rast_times[[i]], format = "%Y-%m-%d"),
        spei = (result / pop)
      )
    )
  }
  df_spei <- (
    bind_rows(dfs_spei_times)
    %>% select(-c(pop, result))
  )
  df_spei %>% write_csv(file.path(proc_data_dir, paste0(file_name, ".csv")))
  df_spei
}

build_rainfall <- function(rast_rain, adm_shapes) {
  print(paste0("Starting rainfall data processing"))
  rast_times <- as.character(terra::time(rast_rain))
  df_rain <- (
    rast_rain
    %>% exactextractr::exact_extract(
      adm_shapes,
      fun = function(values, coverage_fraction) sum(values * coverage_fraction, na.rm = TRUE),
      stack_apply = TRUE,
      max_cells_in_memory = 176067000,
      append_cols = c("district"),
      progress = FALSE
    )
  )
  colnames(df_rain) <- c("district", rast_times)
  df_rain <- (
    df_rain
    %>% pivot_longer(
      cols = -c("district"),
      names_to = "date",
      values_to = "rainfall"
    )
    %>% mutate(
      date = as.Date(date, format = "%Y-%m-%d")
    )
  )
  df_rain %>% write_csv(file.path(proc_data_dir, "rainfall_by_adm2.csv"))
  df_rain
}

build_weighted_rainfall <- function(
    rast_rain, 
    rast_pop, 
    adm_pop,
    adm_shapes, 
    age_disag = FALSE
) {
  if (age_disag) {
    file_name = "age_weighted_rainfall_by_adm2"
  } else {
    file_name = "weighted_rainfall_by_adm2"
  }
  dfs_rain_times <- list()
  rast_times <- terra::time(rast_rain)
  thresholds <- round(quantile(seq_along(rast_times), probs = c(0, 0.25, 0.5, 0.75, 1)))
  for (i in seq_along(rast_times)) {
    if (i %in% thresholds) {
      thresh_idx <- which(thresholds == i)
      print(paste0(names(thresh_idx), " complete"))
    }
    rast_rain_time  <- (
      rast_rain[[paste0("precipitation_amount_", i)]]
      %>% terra::crop(terra::ext(country_coords))
    )
    rast_rain_time_fine <- terra::resample(rast_rain_time, rast_pop)
    rast_rain_weighted <- rast_rain_time_fine * rast_pop
    dfs_rain_times[[i]] <- (
      rast_rain_weighted
      %>% exactextractr::exact_extract(
        adm_shapes,
        fun = function(values, coverage_fraction) sum(values * coverage_fraction, na.rm = TRUE),
        max_cells_in_memory = 176067000,
        append_cols = c("district"),
        progress = FALSE
      )
      %>% merge(
        adm_pop,
        by = c("district"),
        all.x = TRUE
      )
      %>% mutate(
        date = as.Date(rast_times[[i]], format = "%Y-%m-%d"),
        rainfall = (result / pop)
      )
    )
  }
  df_rain <- (
    bind_rows(dfs_rain_times)
    %>% select(-c(pop, result))
  )
  df_rain %>% write_csv(file.path(proc_data_dir, paste0(file_name, ".csv")))
  df_rain
}

calculate_temp_12m_stats <- function(df_temp_daily, roll = FALSE, roll_days = 3) {
  variable_name = "temp"
  if (roll) {
    df_temp_daily <- (
      df_temp_daily
      %>% arrange(country, adm_code, adm_name, date)
      %>% group_by(country, adm_code, adm_name)
      %>% mutate(
        temp_2m_max = slider::slide_index_dbl(
          .x = temp_2m_max,
          .i = date,
          .f = ~ mean(.x, na.rm = TRUE),
          .before = ~ .x %m-% days(roll_days),
          .complete = TRUE
        )
      )
      %>% ungroup()
    )
    variable_name = paste0(variable_name, "_roll")
  }
  df_temp_12m <- (
    df_temp_daily
    %>% group_by(country, adm_code, adm_name)
    %>% mutate(
      hist_mean = mean(temp_2m_max, na.rm = TRUE),
      hist_sd = sd(temp_2m_max, na.rm = TRUE),
    )
    %>% ungroup()
    %>% mutate(
      sd_temp = (temp_2m_max - hist_mean) / hist_sd,
      above_1sd = as.numeric(sd_temp > 1)
    )
    %>% select(-c(hist_mean, hist_sd, sd_temp))
    %>% arrange(country, adm_code, adm_name, date)
    %>% group_by(country, adm_code, adm_name)
    %>% mutate(
      across(
        -c(date, temp_2m_max),
        ~ (
          slider::slide_index_dbl(
            .x = (.),
            .i = date,
            .f = ~ sum(.x, na.rm = TRUE),
            .before = ~ .x %m-% months(12),
            .complete = TRUE
          )
        ),
        .names = "{.col}_12m"
      ),
      max_12m = slider::slide_index_dbl(
        .x = temp_2m_max,
        .i = date,
        .f = ~ max(.x, na.rm = TRUE),
        .before = ~ .x %m-% months(12),
        .complete = TRUE
      )
    )
    %>% ungroup()
    %>% select(country, adm_code, adm_name, date, contains("12m"))
    %>% filter(!is.na(above_1sd_12m))
    %>% pivot_longer(
      cols = -c(country, adm_code, adm_name, date),
      names_to = "variable",
      values_to = "value"
    ) 
    %>% group_by(country, adm_code, adm_name, variable)
    %>% mutate(
      mean_value = mean(value, na.rm = TRUE),
      sd_value = sd(value, na.rm = TRUE)
    )
    %>% ungroup()
    %>% mutate(
      dev_value = if_else(
        sd_value == 0,
        0,
        (value - mean_value) / sd_value
      ),
      variable = paste0(variable_name, "_", variable)
    )
    %>% filter(!is.na(value))
    %>% pivot_wider(
      id_cols = c(country, adm_code, adm_name, date),
      names_from = "variable",
      values_from = c(value, dev_value)
    )
  )
  df_temp_12m
}


calculate_utci_12m_stats <- function(df_utci_daily, roll = FALSE, roll_days = 3) {
  variable_name = "utci"
  if (roll) {
    df_utci_daily <- (
      df_utci_daily
      %>% arrange(country, adm_code, adm_name, date)
      %>% group_by(country, adm_code, adm_name)
      %>% mutate(
        utci_max = slider::slide_index_dbl(
          .x = utci_max,
          .i = date,
          .f = ~ mean(.x, na.rm = TRUE),
          .before = ~ .x %m-% days(roll_days),
          .complete = TRUE
        )
      )
      %>% ungroup()
    )
    variable_name = paste0(variable_name, "_roll")
  } 
  df_utci_12m <- (
    df_utci_daily
    %>% mutate(
      above_32 = as.numeric(utci_max > 32)
    )
    %>% arrange(country, adm_code, adm_name, date)
    %>% group_by(country, adm_code, adm_name)
    %>% mutate(
      across(
        -c(date, utci_max),
        ~ (
          slider::slide_index_dbl(
            .x = (.),
            .i = date,
            .f = ~ sum(.x, na.rm = TRUE),
            .before = ~ .x %m-% months(12),
            .complete = TRUE
          )
        ),
        .names = "{.col}_12m"
      ),
      max_12m = slider::slide_index_dbl(
        .x = utci_max,
        .i = date,
        .f = ~ max(.x, na.rm = TRUE),
        .before = ~ .x %m-% months(12),
        .complete = TRUE
      )
    )
    %>% ungroup()
    %>% select(country, adm_code, adm_name, date, contains("12m"))
    %>% filter(!is.na(above_32_12m))
    %>% pivot_longer(
      cols = -c(country, adm_code, adm_name, date),
      names_to = "variable",
      values_to = "value"
    ) 
    %>% group_by(country, adm_code, adm_name, variable)
    %>% mutate(
      mean_value = mean(value, na.rm = TRUE),
      sd_value = sd(value, na.rm = TRUE)
    )
    %>% ungroup()
    %>% mutate(
      dev_value = if_else(
        sd_value == 0,
        0,
        (value - mean_value) / sd_value
      ),
      variable = paste0(variable_name, "_", variable)
    )
    %>% filter(!is.na(value))
    %>% pivot_wider(
      id_cols = c(country, adm_code, adm_name, date),
      names_from = "variable",
      values_from = c(value, dev_value)
    )
  )
  df_utci_12m
}

## DHIS2

clean_column_name <- function(cols) {
  cols <- tolower(cols)
  cols <- gsub("[.:,'()-/?]", "", cols)
  cols <- str_squish(cols)
  for (i in 1:length(cols)) {
    cols[i] <- paste0(unlist(strsplit(cols[i], " ")), collapse = "_")
  }
  cols
}

clean_age_column_name <- function(cols) {
  cols <- tolower(cols)
  cols <- gsub("-", "", cols)
  cols <- gsub("\\+", "plus", cols)
  cols <- str_squish(cols)
  for (i in 1:length(cols)) {
    cols[i] <- paste0(unlist(strsplit(cols[i], " ")), collapse = "_")
  }
  cols
}

load_dhis_viol_data <- function(data_dir, filename) {
  filepath <- file.path(data_dir, filename)
  sheet_names <- excel_sheets(filepath)
  dfs <- list()
  for (i in 1:length(sheet_names)) {
    dhis_raw <- read_xlsx(
      file.path(dhis_data_dir, filename),
      sheet = sheet_names[i],
      col_names = FALSE,
      .name_repair = "unique_quiet"
    )
    headers <- as_tibble(t(zoo::na.locf(t(dhis_raw[1:4, 1:(dim(dhis_raw)[2] -1)]))))
    combined_names <- apply(headers, 2, function(x) paste(x, collapse = "_"))
    
    df_dhis <- (
      read_xlsx(
        file.path(dhis_data_dir, filename),
        sheet = sheet_names[i],
        skip = 5,
        col_names = FALSE,
        .name_repair = "unique_quiet"
      )
      %>% select(-last_col())
      %>% head(-1)
    )
    colnames(df_dhis) <- combined_names
    
    dfs[[i]] <- (
      df_dhis
      %>% rename(
        district = 1
      )
      %>% pivot_longer(
        cols = -district,
        names_to = c("variable", "month", "sex", "age_bracket"),
        names_sep = "_",
        values_to = "cases"
      )
      %>% mutate(
        year = sheet_names[i],
        sex = if_else(
          variable == "Abortions due to Gender-Based Violence",
          "Female",
          sex
        )
      )
    )
  }
  (
    bind_rows(dfs)
    %>% mutate(
      district = str_squish(str_remove_all(district, "District")),
      date = lubridate::ceiling_date(
        as.Date(paste(year, month, "01", sep="-"), "%Y-%B-%d"),
        "month"
      ) - lubridate::days(1),
      cases = replace_na(cases, 0)
    )
    %>% mutate(
      district = case_when(
        district == "Madi-Okollo" ~ "Madi Okollo",
        district == "Sembabule" ~ "Ssembabule",
        .default = district
      )
    )
    %>% select(-c("month", "year"))
    %>% arrange(district, date, variable, sex, age_bracket)
  )
}

load_dhis_maln_data <- function(data_dir, filename) {
  filepath <- file.path(data_dir, filename)
  sheet_names <- excel_sheets(filepath)
  dfs <- list()
  for (i in 1:length(sheet_names)) {
    dhis_raw <- read_xlsx(
      file.path(dhis_data_dir, filename),
      sheet = sheet_names[i],
      col_names = FALSE,
      .name_repair = "unique_quiet"
    )
    headers <- as_tibble(t(zoo::na.locf(t(dhis_raw[1:2, 1:(dim(dhis_raw)[2] -1)]))))
    combined_names <- apply(headers, 2, function(x) paste(x, collapse = "_"))
    
    df_dhis <- (
      read_xlsx(
        file.path(dhis_data_dir, filename),
        sheet = sheet_names[i],
        skip = 2,
        col_names = FALSE,
        .name_repair = "unique_quiet"
      )
      %>% select(-last_col())
    )
    colnames(df_dhis) <- combined_names
    
    dfs[[i]] <- (
      df_dhis
      %>% rename(
        district = "Data element_District/Month"
      )
      %>% pivot_longer(
        cols = -district,
        names_to = c("variable", "month"),
        names_sep = "_",
        values_to = "cases"
      )
      %>% mutate(
        year = sheet_names[i],
      )
    )
  }
  (
    bind_rows(dfs)
    %>% mutate(
      district = str_squish(str_remove_all(district, "District")),
      date = lubridate::ceiling_date(
        as.Date(paste(year, month, "01", sep="-"), "%Y-%B-%d"),
        "month"
      ) - lubridate::days(1),
      cases = replace_na(cases, 0)
    )
    %>% mutate(
      district = case_when(
        district == "Madi-Okollo" ~ "Madi Okollo",
        district == "Sembabule" ~ "Ssembabule",
        .default = district
      )
    )
    %>% arrange(district, date, variable)
  )
}
