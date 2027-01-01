# Changelog

## yardlistr 0.5.0

- Allow analysing multiple eBird locations as one (e.g. garden and front
  yard)
- Improve handling of location names
  - Label unnamed locations
  - Include first three words of location name in output file names
- Fall back to grey palette if none set in global ggplot2 theme
- Fix cli messages

## yardlistr 0.4.0

- Rewrite of
  [`yardlistr::yardlistr()`](https://www.gl-eb.me/yardlistr/reference/yardlistr.md)
  - `locations` can now be a list or vector of location names. If named,
    names are used in output
  - The path to a data file can now be passed directly using `file_dat`
    instead of a directory using `dir_dat`
  - Suggest
- Plotting
  - Use ggplot2 ≥ 4.0.0
  - Change how species names are printed on plot axes
  - Use colours from global ggplot2 theme
  - Improve plot dimensions and style
  - Fix time of day histogram

## yardlistr 0.3.1

- Require ggplot2 3.5.2 (or lower) until `yardlistr` is compatible with
  ggplot2 \>= 4.0.0

## yardlistr 0.3.0

- Improve plots
- Use globally set ggplot2 theme (see
  [`ggplot2::theme_set()`](https://ggplot2.tidyverse.org/reference/get_theme.html)).
  Fall back to
  [`ggplot2::theme_minimal()`](https://ggplot2.tidyverse.org/reference/ggtheme.html)
  if none set
- Refactor code

## yardlistr 0.2.0

- Export
  [`clean_ebird_data()`](https://www.gl-eb.me/yardlistr/reference/clean_ebird_data.md)
  and [`tetrad()`](https://www.gl-eb.me/yardlistr/reference/tetrad.md)
- Behind-the-scenes improvements
- Expanded function documentation
- Move usage instructions from README to `vignette(yardlistr)`
- Add pkgdown website

## yardlistr 0.1.0

- Initial release
