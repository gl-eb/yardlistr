# Process a single location from the eBird export file

Process a single location from the eBird export file

## Usage

``` r
process_yardlist(dat_location, location, dir_img)
```

## Arguments

- dat_location:

  (data.table) Table containing cleaned eBird data for a single location

- location:

  A string containing the exact name of the location

- dir_img:

  (character) Relative or absolute path to directory to which plots
  should be saved

## Value

A list containing the tibbles used to generate individual plots
