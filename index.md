# yardlistr

The yardlistr package reads exported eBird data and produces a number of
plots for a specified location, e.g. your yard (hence the package name)

## Installation

You can install yardlistr from this repository with:

``` r

# install.packages("pak")
pak::pkg_install("gl-eb/yardlistr")
```

## How to Use

Most of the time you will just call the main function:

``` r

yardlistr::yardlistr(
    locations = c("My Yard", "Local Park"),
    file_dat = "data/MyEBirdData.csv",
    dir_img = "plots/"
)
```

See
[`vignette("yardlistr")`](https://www.gl-eb.me/yardlistr/articles/yardlistr.md)
for further details.
