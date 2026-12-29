test_that("a data file alone selects a frequent location and saves all plots", {
  folder <- tempfile()
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  previous <- ggplot2::theme_set(ggplot2::theme_grey())
  on.exit(ggplot2::theme_set(previous), add = TRUE)

  file <- file.path(folder, "birds.csv")
  data.frame(
    Location = rep(c("Meadow", "Pond"), c(20, 19)),
    "Common Name" = rep(c("Bluebird", "Wren"), length.out = 39),
    "Scientific Name" = rep(c("Ficta prima", "Ficta secunda"), length.out = 39),
    "Taxonomic Order" = rep(1:2, length.out = 39),
    "All Obs Reported" = 1,
    Date = as.Date("2000-01-01") + 1:39,
    Time = "08:30:00",
    check.names = FALSE
  ) |>
    utils::write.csv(file, row.names = FALSE)

  result <- yardlistr(file_dat = file, dir_img = folder)
  expect_length(result, 1)
  expect_equal(nrow(result[[1]]$checklists), 20)
  expect_length(list.files(folder, pattern = "[.]png$"), 5)
})
