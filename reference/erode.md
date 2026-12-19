# Erode a spar object

Morphological erosion: removes boundary cells, shrinking objects and
eliminating small detail/noise. Operates in place.

## Usage

``` r
erode(x, gen = diamond)
```

## Arguments

- x:

  A `spar` object (binary mask).

- gen:

  The structuring element: a 3D array of 0s and 1s with odd dimensions.
  Defaults to
  [diamond](https://sbegueria.github.io/spar/reference/diamond.md).

## Details

Cells that are missing (`NA`) or outside the array are neutral. Along a
dimension declared periodic with
[`periodic()`](https://sbegueria.github.io/spar/reference/periodic.md),
the element wraps around instead.
