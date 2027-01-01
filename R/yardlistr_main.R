#' Main yardlistr functions for reading, analysing and plotting eBird data
#'
#' @param locations (character, list) Character vector or list of locations
#' to be processed. If named, names will be used in plots instead of the strings
#' found in the data.
#'
#' If no locations are provided (NULL), yardlistr will automatically select
#' the top three most frequented locations from data for analysis.
#' @param file_dat,dir_dat (character) Path to csv file exported from eBird or
#' folder containing at least one such file.
#'
#' Either `file_dat` or `dir_dat` have to be provided.
#' The former takes takes precedence over the latter if both arguments are set.
#' @param dir_img (character) Relative or absolute path to directory to which
#' plots should be saved
#' @param suggest (logical) Print table of 10 most frequented locations
#' as suggestion for analysis
#'
#' @return A list containing the tibbles used to generate plots for
#' each location
#' @export
#'
#' @examples
#' \dontrun{
#'   yardlistr(
#'     locations = "My Location",
#'     dir_dat = "./Data",
#'     dir_img = "./Plots"
#'   )
#' }
yardlistr <- function(
  locations = NULL,
  file_dat = NULL,
  dir_dat = NULL,
  dir_img = fs::path("plots"),
  suggest = TRUE
) {
  if (!rlang::is_logical(suggest)) {
    cli::cli_abort(c(
      "!" = "{.arg suggest} has to be {.cls logical}",
      "x" = "You provided {.cls {class(suggest)}}"
    ))
  }

  # select file for data import
  if (rlang::is_null(file_dat)) {
    if (rlang::is_null(dir_dat)) {
      cli::cli_abort(c(
        "x" = "Either {.arg file_dat} or {.arg dir_dat} have to be set."
      ))
    } else {
      dir_dat <- dir_dat |> fs::as_fs_path()
      if (!(fs::dir_exists(dir_dat))) {
        cli::cli_abort(c(
          "x" = "Input directory does not exist: {.file {dir_dat}}"
        ))
      }
      file_dat <- fs::dir_ls(dir_dat, type = "file", glob = "*.csv") |>
        utils::tail(n = 1)
    }
  } else {
    file_dat <- file_dat |> fs::as_fs_path()
  }

  # create output directory if necessary
  dir_img <- dir_img |> fs::as_fs_path()
  if (!fs::dir_exists(dir_img)) {
    fs::dir_create(dir_img)
  }

  # import ebird data
  dat_ebird <- file_dat |>
    readr::read_csv(show_col_types = FALSE) |>
    clean_ebird_data() |>
    suppressWarnings()

  # print most frequented locations and select them for analysis
  # if user doesn not provide locations
  if (suggest || rlang::is_null(locations)) {
    dat_suggestions <- dat_ebird |>
      filter(.data$complete) |>
      dplyr::distinct(.data$location, .data$datetime) |>
      dplyr::count(.data$location, name = "checklists") |>
      dplyr::arrange(-.data$checklists) |>
      filter(.data$checklists >= 20) |>
      utils::head(10)

    cli::cli_rule(left = "{.pkg yardlistr} suggestions")
    print(dat_suggestions)

    if (rlang::is_null(locations)) {
      cli::cli_inform(c(
        "!" = paste(
          "Analysing up to three most frequented locations with more than",
          "20 checklists because no locations were provided."
        )
      ))
      locations <- dat_suggestions |>
        utils::head(3) |>
        dplyr::pull(.data$location)
    }
  }

  # set missing location names
  if (is.null(names(locations))) {
    loc_names <- character(length(locations))
  } else {
    loc_names <- names(locations)
  }
  for (i in seq_along(loc_names)) {
    if (!nzchar(loc_names[i])) {
      if (length(locations[[i]]) > 1) {
        loc_names[i] <- paste("Location", i)
      } else {
        loc_names[i] <- locations[[i]]
      }
    }
  }
  names(locations) <- loc_names

  cli::cli_rule(left = "{.pkg yardlistr} analysis")

  # loop through locations and run analysis pipeline on them one by one
  lst_data <- locations |>
    purrr::map(\(loc) dat_ebird |> filter(.data$location %in% loc)) |>
    purrr::imap(
      \(dat, name) {
        process_yardlist(
          dat_location = dat,
          location = name,
          dir_img = dir_img
        )
      }
    )
}

#' Process a single location from the eBird export file
#'
#' @param dat_location (data.table) Table containing cleaned eBird data
#' for a single location
#' @param location A string containing the exact name of the location
#' @param dir_img (character) Relative or absolute path to directory to which
#' plots should be saved
#'
#' @return A list containing the tibbles used to generate individual plots
#'
#' @keywords internal
process_yardlist <- function(dat_location, location, dir_img) {
  # basic data wrangling ----------------------------------------------------

  if (length(dat_location$location) == 0) {
    cli::cli_abort("Location {.val {location}} not found in eBird data")
  }

  # list of unique checklist
  checklists <- dat_location |>
    select("datetime", "complete") |>
    dplyr::distinct()
  complete <- checklists |>
    filter(.data$complete == 1)
  # tibble to store count by timepoint
  yardcount <- tibble::tibble(
    observation = seq_len(dim(checklists)[1]),
    datetime = lubridate::floor_date(checklists$datetime, unit = "day"),
    species_num = numeric(dim(checklists)[1]),
    complete = checklists$complete
  )

  # yardlist ----------------------------------------------------------------

  # tibble to store observed species
  yardlist <- tibble::tibble(
    species = character(),
    taxon = numeric()
  )

  # loop through checklists and calculate number of new species
  for (i in seq_len(dim(checklists)[1])) {
    # get list of species' at current timepoint
    current_species <- dat_location |>
      filter(.data$datetime == tibble::deframe(checklists[i, "datetime"])) |>
      select(c("species", "taxon")) |>
      dplyr::distinct()
    # check if any of them have not been seen before
    new_species <- current_species |>
      dplyr::anti_join(yardlist, by = c("species", "taxon"))
    # add new species to life list
    yardlist <- yardlist |>
      dplyr::bind_rows(new_species)

    # add number of new species to previous yard count
    if (i == 1) {
      yardcount[i, "species_num"] <- dim(new_species)[1]
    } else {
      yardcount[i, "species_num"] <- yardcount[i - 1, "species_num"] +
        dim(new_species)[1]
    }
  }

  # heatmap -----------------------------------------------------------------

  # list of time units
  n_timeunits <- 48
  timeunits <- tibble::tibble(
    month = rep(seq_len(12), each = 4),
    tetrad = rep(seq_len(4), 12),
    n = rep(NA, n_timeunits)
  ) |>
    tidyr::unite("month_tetrad", c("month", "tetrad"), remove = FALSE)

  # count checklists for each timeunit
  checklists_per_timeunit <- dat_location |>
    select("datetime", "month_tetrad") |>
    dplyr::group_by(.data$month_tetrad) |>
    dplyr::distinct() |>
    dplyr::count() |>
    dplyr::ungroup()
  checklists_per_timeunit <- checklists_per_timeunit |>
    dplyr::full_join(
      dplyr::anti_join(
        x = timeunits,
        y = checklists_per_timeunit,
        by = dplyr::join_by("month_tetrad")
      ),
      by = c("month_tetrad", "n")
    ) |>
    mutate(frequency = .data$n / max(.data$n, na.rm = TRUE)) |>
    dplyr::arrange(.data$month_tetrad) |>
    select(c("month_tetrad", "frequency")) |>
    tidyr::pivot_wider(
      names_from = "month_tetrad",
      values_from = "frequency"
    ) |>
    tibble::add_column(
      species = c("**Checklists**"),
      taxon = c(0)
    ) |>
    dplyr::relocate(
      c("species", "taxon"),
      .before = tidyselect::everything()
    )

  # count species frequency per tetrad
  frequency_per_timeunit <- yardlist |>
    dplyr::bind_cols(
      matrix(NA, nrow = dim(yardlist)[1], ncol = n_timeunits)
    ) |>
    dplyr::arrange(.data$taxon) |>
    suppressMessages()

  # rename columns to numbers
  columns_kept <- c("species", "taxon")
  names(frequency_per_timeunit) <- c(columns_kept, timeunits$month_tetrad)

  # loop through all timeunits and tally bird sightings
  for (i in seq_along(timeunits$month_tetrad)) {
    # filter out current timeunits's data
    dat_timeunit <- dat_location |>
      filter(
        .data$month_tetrad == tibble::deframe(timeunits[i, "month_tetrad"])
      )

    # count number of checklists during timeunit
    n_checklists <- dat_timeunit |>
      select("datetime") |>
      dplyr::distinct() |>
      tibble::deframe() |>
      sort() |>
      length()

    # normalize species frequency to checklist number
    dat_timeunit <- dat_timeunit |>
      dplyr::add_count(.data$species) |>
      mutate(frequency = .data$n / n_checklists) |>
      select(c("species", "taxon", "frequency")) |>
      dplyr::distinct()

    # add species not seen in current tetrad
    dat_timeunit <- dat_timeunit |>
      dplyr::full_join(
        yardlist |> dplyr::anti_join(dat_timeunit, by = c("species", "taxon")),
        by = dplyr::join_by("species", "taxon")
      ) |>
      dplyr::arrange(.data$taxon)

    # convert NAs to 0 if at least one checklist present in current tetrad
    if (n_checklists > 0) {
      dat_timeunit <- dat_timeunit |>
        mutate(frequency = tidyr::replace_na(.data$frequency, 0))
    }

    frequency_per_timeunit[, i + length(columns_kept)] <- dat_timeunit |>
      select("frequency") |>
      tibble::deframe()
  }

  # merge two tibbles
  frequency_per_timeunit <- checklists_per_timeunit |>
    rbind(frequency_per_timeunit) |>
    tidyr::pivot_longer(
      cols = (length(columns_kept) + 1):(n_timeunits + length(columns_kept)),
      names_to = "month_tetrad",
      values_to = "frequency"
    ) |>
    dplyr::arrange(.data$taxon) |>
    mutate(
      species = .data$species |> forcats::as_factor() |> forcats::fct_rev(),
      frequency = as.numeric(.data$frequency)
    ) |>
    dplyr::left_join(timeunits, by = c("month_tetrad")) |>
    select(-c("n"))

  # frequency ranking -------------------------------------------------------

  # get overall frequency
  frequency_year <- dat_location |>
    filter(complete == 1) |>
    dplyr::count(.data$species, .data$taxon) |>
    dplyr::full_join(yardlist, by = dplyr::join_by("species", "taxon")) |>
    tidyr::replace_na(list(n = 0)) |>
    dplyr::arrange(dplyr::desc(.data$n), .data$taxon) |>
    mutate(
      species = .data$species |> forcats::as_factor() |> forcats::fct_rev(),
      frequency = .data$n /
        complete |>
          select("datetime") |>
          tibble::deframe() |>
          length()
    )

  # plotting parameters -----------------------------------------------------

  # define common theme used for all plots if user has not set global theme
  no_theme_set <- all.equal(ggplot2::theme_get(), ggplot2::theme_grey())
  if (is.logical(no_theme_set) && isTRUE(no_theme_set)) {
    ggplot2::theme_light(13) |> ggplot2::theme_set()
  }

  # get colors from theme
  plot_theme <- ggplot2::theme_get()
  clr_text <- purrr::pluck(plot_theme, "axis.text", "colour")
  clr_axes <- purrr::pluck(plot_theme, "panel.border", "colour")

  # get continuous coulour palette from theme and fall back to grey palette
  plt <- purrr::pluck(
    plot_theme,
    "palette.colour.continuous",
    .default = scales::pal_grey(start = 0.9, end = 0.1)
  )
  if (rlang::is_function(plt)) {
    clrs <- plt(255)
  } else {
    clrs <- plt
  }

  # plot dimensions in pixels, some of which scale with data
  plot_height <- 1500
  plot_height_species <- 330 + 50 * nrow(yardlist)
  plot_width <- 2400
  max_label_length <- yardlist |>
    dplyr::pull(.data$species) |>
    as.character() |>
    stringr::str_length() |>
    max()
  plot_width_species <- max_label_length * 24

  # process location name
  location_words <- stringr::str_split(location, stringr::boundary("word"))[[1]]
  location_file <- location_words[1:min(3, length(location_words))] |>
    paste(collapse = " ") |>
    stringr::str_to_lower() |>
    stringr::str_to_snake()

  # plotting ----------------------------------------------------------------

  plot_count_time <- yardcount |>
    ggplot2::ggplot(aes(x = .data$datetime, y = .data$species_num)) +
    ggplot2::geom_step(
      aes(colour = ggplot2::from_theme(accent)),
      linewidth = 1
    ) +
    ggplot2::scale_y_continuous(
      breaks = glebrt::breaks_limits(yardcount$species_num)
    ) +
    ggplot2::labs(
      title = paste0("Yard list at ", location),
      x = "Date",
      y = "Species"
    ) +
    ggplot2::theme(
      panel.grid = ggplot2::element_line(colour = "#ebebeb"),
      panel.grid.minor = element_blank()
    )
  ggplot2::ggsave(
    filename = fs::path(
      dir_img,
      paste0(location_file, "_time"),
      ext = "png"
    ),
    plot = plot_count_time,
    device = ragg::agg_png,
    width = plot_width,
    height = plot_height,
    units = "px",
    dpi = 300
  )

  plot_count_lists <- yardcount |>
    ggplot2::ggplot(aes(x = .data$observation, y = .data$species_num)) +
    ggplot2::geom_step(
      aes(colour = ggplot2::from_theme(accent)),
      linewidth = 1
    ) +
    ggplot2::scale_x_continuous(
      breaks = glebrt::breaks_limits(c(0, yardcount$observation))
    ) +
    ggplot2::scale_y_continuous(
      breaks = glebrt::breaks_limits(yardcount$species_num)
    ) +
    ggplot2::labs(
      title = paste0("Yard list at ", location),
      x = "Checklists",
      y = "Species"
    ) +
    ggplot2::theme(
      panel.grid.minor = element_blank()
    )
  ggplot2::ggsave(
    filename = fs::path(
      dir_img,
      paste0(location_file, "_lists"),
      ext = "png"
    ),
    plot = plot_count_lists,
    device = ragg::agg_png,
    width = plot_width,
    height = plot_height,
    units = "px",
    dpi = 300
  )

  plot_time_of_day <- checklists |>
    mutate(time = get_time(.data$datetime)) |>
    ggplot2::ggplot(aes(x = .data$time)) +
    ggplot2::stat_bin(
      geom = "bar",
      boundary = 0,
      closed = "left",
      binwidth = 3600,
      color = "grey13"
    ) +
    ggplot2::scale_x_time(
      limits = c(lubridate::hms("00:00:00"), lubridate::hms("24:00:00")),
      date_breaks = "4 hours",
      date_minor_breaks = "2 hours",
      labels = scales::label_time(format = "%H:%M"),
      expand = ggplot2::expansion(mult = 0.02),
      guide = ggplot2::guide_axis(minor.ticks = TRUE)
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0, 0.05)),
      guide = ggplot2::guide_axis(minor.ticks = TRUE)
    ) +
    ggplot2::labs(
      x = "Time of Day",
      y = "Checklists",
      title = paste0("Checklist times at ", location)
    ) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(
        colour = clr_axes,
        linewidth = ggplot2::rel(0.6)
      )
    )
  ggplot2::ggsave(
    filename = fs::path(
      dir_img,
      paste0(location_file, "_time-of-day"),
      ext = "png"
    ),
    plot = plot_time_of_day,
    device = ragg::agg_png,
    width = plot_width,
    height = plot_height,
    units = "px",
    dpi = 300
  )

  # plot heatmap
  plot_heatmap <- frequency_per_timeunit |>
    mutate(
      month_label = lubridate::month(.data$month, label = TRUE) |>
        forcats::as_factor()
    ) |>
    ggplot2::ggplot(
      aes(x = .data$tetrad, y = .data$species, fill = .data$frequency)
    ) +
    ggplot2::facet_grid(
      cols = ggplot2::vars(.data$month_label),
      scales = "free_x",
      switch = "x"
    ) +
    ggplot2::geom_raster() +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::scale_fill_gradientn(colours = clrs, na.value = "transparent") +
    ggplot2::labs(
      x = "Tetrad",
      fill = "Frequency",
      title = "Species occurence by tetrad",
      subtitle = location
    ) +
    ggplot2::theme(
      panel.border = element_blank(),
      panel.spacing = grid::unit(0, "null"),
      panel.grid.major = element_blank(),
      panel.grid.minor.x = element_blank(),
      strip.background = element_blank(),
      strip.placement = "outside",
      strip.text = ggplot2::element_text(
        size = 11,
        color = clr_text
      ),
      legend.position = "right",
      axis.ticks = element_blank(),
      axis.text.y = ggtext::element_markdown(colour = clr_text),
      axis.text.x = element_blank(),
      axis.title = element_blank()
    )
  ggplot2::ggsave(
    filename = fs::path(
      dir_img,
      paste0(location_file, "_heatmap"),
      ext = "png"
    ),
    plot = plot_heatmap,
    device = ragg::agg_png,
    width = 1600 + plot_width_species,
    height = plot_height_species,
    units = "px",
    dpi = 300
  )

  # expand axis limits beyond 100% to accomodate text, if necessary
  plot_frequency_xlim <- c(0, max(1, max(frequency_year$frequency + 0.2)))

  # frequency plot
  plot_frequency <- frequency_year |>
    ggplot2::ggplot(aes(x = .data$frequency, y = .data$species)) +
    ggplot2::scale_x_continuous(
      position = "top",
      limits = plot_frequency_xlim,
      breaks = seq(0, 1, 0.25),
      labels = scales::percent,
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    ggplot2::geom_col() +
    ggplot2::geom_text(
      aes(label = scales::label_percent(accuracy = 0.01)(.data$frequency)),
      nudge_x = 0.1,
      color = "grey30"
    ) +
    ggplot2::labs(
      title = "Species frequency in complete checklists",
      subtitle = location
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 1),
      plot.subtitle = ggplot2::element_text(hjust = 1),
      panel.grid = element_blank(),
      axis.title = element_blank(),
      axis.text.y = ggtext::element_markdown(colour = clr_text),
      axis.ticks.y = element_blank()
    )
  ggplot2::ggsave(
    filename = fs::path(
      dir_img,
      paste0(location_file, "_frequency"),
      ext = "png"
    ),
    plot = plot_frequency,
    device = ragg::agg_png,
    width = 1300 + plot_width_species,
    height = plot_height_species,
    units = "px",
    dpi = 300
  )

  # inform user about data import and analysis
  cli::cli_alert_success("Analysed data for {.strong {location}}")

  # return tibbles used for plotting
  list_plot_data <- list(
    "yardcount" = yardcount,
    "checklists" = checklists,
    "frequency_per_timeunit" = frequency_per_timeunit,
    "frequency_year" = frequency_year
  )
}
