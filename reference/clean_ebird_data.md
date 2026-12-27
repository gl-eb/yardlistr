# Clean raw data as extracted from eBird file

Clean raw data as extracted from eBird file

## Usage

``` r
clean_ebird_data(dat_ebird, call = rlang::caller_env())
```

## Arguments

- dat_ebird:

  (data.table) Table containing raw data read from eBird export file

- call:

  The environment from which the function is called

## Value

Tibble in tidy data format
