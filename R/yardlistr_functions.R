#' Extract time from lubridate datetime
#'
#' @param time A vector of date-time values
#' @returns A vector of times stored as number of seconds since 00:00:00. See `hms::hms()`
#' @keywords internal
get_time <- function(time = lubridate::now()) {
  time |>
    stringr::str_split(" ") |>
    purrr::map_chr(2) |>
    lubridate::hms()
}

#' Calculate tetrad from a datetime
#'
#' A tetrad is one of four parts of a month. Since most months are not
#' a multiple of a week long (except for February in non-leap years),
#' tetrads do not have the same length in days.
#'
#' @param x Vector of datetimes.
#' @param method Method to calculate tetrad.
#'   * `ebird` (the default): The "ebird" method takes day 1-7 as tetrad 1, 8-14 as tetrad 2, 15-21 as tetrad 3 and >21 as tetrad 4. This method is employed by the Cornell Lab of Ornithology in their bar charts on the eBird platform
#'   * `fourths`: the "fourths" method divides a month into four tetrads that are as close to equal in length as possible. A month with 30 days will consists of tetrads of length 7, 8, 7 and 8 in this order. A month with 28 days will consist of tetrads of length 7
#' @returns Vector of tetrad assignments
#' @export
tetrad <- function(x, method = "ebird") {
  # calculate tetrad according to chosen method
  if (method == "fourths") {
    tetrads <- ceiling(lubridate::day(x) / (lubridate::days_in_month(x) / 4))
  } else {
    tetrads <- ceiling(lubridate::day(x) / 7) |> (\(x) replace(x, x == 5, 4))()
  }
}

#' Clean raw data as extracted from eBird file
#'
#' @param dat_ebird (data.table) Table containing raw data read from
#' eBird export file
#' @param call The environment from which the function is called
#'
#' @returns Tibble in tidy data format
#'
#' @export
clean_ebird_data <- function(dat_ebird, call = rlang::caller_env()) {
  # filter data by location and sort by datetime
  dat_cleaned <- dat_ebird |>
    dplyr::rename(
      "location" = "Location",
      "common" = "Common Name",
      "scientific" = "Scientific Name",
      "taxon" = "Taxonomic Order",
      "complete" = "All Obs Reported"
    ) |>
    dplyr::filter_out(
      stringr::str_detect(.data$scientific, "sp.") | # filter out spuhs
        stringr::str_detect(.data$scientific, "/") # filter out slashes
    ) |>
    tidyr::drop_na(tidyselect::any_of(c("Date", "Time"))) |>
    tidyr::unite("datetime", "Date":"Time", sep = " ") |>
    dplyr::arrange(.data$datetime) |>
    select(c(
      "location",
      "common",
      "scientific",
      "taxon",
      "datetime",
      "complete"
    )) |>
    mutate(
      datetime = .data$datetime |> lubridate::ymd_hms(),
      week = lubridate::isoweek(.data$datetime),
      tetrad = tetrad(.data$datetime),
      month = lubridate::month(.data$datetime),
      scientific = stringr::str_replace(.data$scientific, " \\(.*\\)", ""),
      species = stringr::str_glue("{.data$common} \u2014 *{.data$scientific}*"),
      complete = as.logical(.data$complete)
    ) |>
    tidyr::unite("month_tetrad", c("month", "tetrad"), remove = FALSE)
}
