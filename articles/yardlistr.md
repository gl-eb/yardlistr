# Using yardlistr

## eBird Data

First of all, you will need to [export your eBird
data](https://ebird.org/downloadMyData). You will receive an email with
a zip file, which contains your data in a comma-separated file (.csv).

You can either directly point
[`yardlistr::yardlistr()`](https://www.gl-eb.me/yardlistr/reference/yardlistr.md)
to the `csv` file using the `file_dat` argument, or the last .csv file
in the provided data directory (`dir_dat`) in ascending alphanumeric
order will be chosen.

This example illustrates file selection. Say you have the following
three files in your data directory:

    2022-08-02_ebird.csv
    2022-06-01_ebird.csv
    2021-04-16_ebird.csv

In ascending alphanumeric order, file `2022-08-02_ebird.csv` is last and
will thus be used by yardlistr.

## Plotting Data

Once your data is in place, you can run yardlistr. The location name
must be exactly the same as on eBird, but if your location vector or
list has names, those will be used to refer to locations in plots.

``` r

library(yardlistr)

yardlistr(
  locations = c(
     "Gleb's Yard" = "My Yard, City",
     "Gleb's Local Park" = "Local Park, City"
  ),
  file_dat = "data/MyEBirdData.csv",
  dir_img = "plots/"
)
```

Yardlistr respects the global ggplot2 theme as much as possible. Colours
are taken directly from the theme and can be changed by setting `ink`,
`accent`, and `palette.colour.continuous`.

``` r

ggplot2::theme_light(ink = "#c83f4c") |> ggplot2::set_theme()
ggplot2::update_theme(
  palette.colour.continuous = scales::pal_grey(start = 0.9, end = 0.1)
)
```

### Species frequency

The frequency plot lists all observed species at the specified location
in descending order with a bar representing the percentage of complete
checklists that a particular species occurs in. Species only observed in
incidental checklists have a frequency of 0.0%.

![](location_frequency.png)

### Heatmap

The heatmap plot is closely modeled after eBird’s bar chart. For a given
species, it displays the percentage of checklists (complete and
incidental) that species occurs in for each tetrad of the year. The
higher the frequency of a species in a certain tetrad is, the darker the
colour will be. Each month consists of four tetrads that comprise the
following days of the month: 1st - 7th, 8th - 14th, 15th - 21st, 22nd -
last.

![](location_heatmap.png)

### Species per list

The species per list plot showcases the trajectory of number of species
on your location life list versus number of checklists at the location.
In some ways, it resembles a rarefaction curve.

![](location_lists.png)

### Species over time

This plot is similar to the species per list plot but instead shows how
the number of species on your location life list developed over time.
Depending on how regularly you observe birds at the location, the two
plots can look more or less similar.

![](location_time.png)

### Time of day

The time of day plot shows the distribution of checklists throughout the
day.

![](location_time-of-day.png)
