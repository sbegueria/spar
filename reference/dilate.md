# Dilate a spar object

Morphological dilation: adds boundary cells, expanding objects and
bridging small gaps. Operates in place.

## Usage

``` r
dilate(x, gen = diamond)
```

## Arguments

- x:

  A `spar` object (binary mask).

- gen:

  The structuring element (see
  [`erode()`](https://sbegueria.github.io/spar/reference/erode.md)).
  Defaults to
  [diamond](https://sbegueria.github.io/spar/reference/diamond.md).
