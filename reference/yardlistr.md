# Main yardlistr functions for reading, analysing and plotting eBird data

Main yardlistr functions for reading, analysing and plotting eBird data

## Usage

``` r
yardlistr(
  locations = NULL,
  file_dat = NULL,
  dir_dat = NULL,
  dir_img = fs::path("plots"),
  suggest = TRUE
)
```

## Arguments

- locations:

  (character, list) Character vector or list of locations to be
  processed. If named, names will be used in plots instead of the
  strings found in the data.

  If no locations are provided (NULL), yardlistr will automatically
  select the top three most frequented locations from data for analysis.

- file_dat, dir_dat:

  (character) Path to csv file exported from eBird or folder containing
  at least one such file.

  Either `file_dat` or `dir_dat` have to be provided. The former takes
  takes precedence over the latter if both arguments are set.

- dir_img:

  (character) Relative or absolute path to directory to which plots
  should be saved

- suggest:

  (logical) Print table of 10 most frequented locations as suggestion
  for analysis

## Value

A list containing the tibbles used to generate plots for each location

## Examples

``` r
if (FALSE) { # \dontrun{
  yardlistr(
    locations = "My Location",
    dir_dat = "./Data",
    dir_img = "./Plots"
  )
} # }
```
