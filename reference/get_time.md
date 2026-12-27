# Extract time from lubridate datetime

Extract time from lubridate datetime

## Usage

``` r
get_time(time = lubridate::now())
```

## Arguments

- time:

  A vector of date-time values

## Value

A vector of times stored as number of seconds since 00:00:00. See
[`hms::hms()`](https://hms.tidyverse.org/reference/hms.html)
