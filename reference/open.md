# Morphological opening

Erosion followed by dilation. Removes small objects and thin protrusions
while roughly preserving the size of larger objects. Operates in place.

## Usage

``` r
open(x, gen = diamond)
```

## Arguments

- x:

  A `spar` object (binary mask).

- gen:

  The structuring element (see
  [`erode()`](https://sbegueria.github.io/spar/reference/erode.md)).
  Defaults to
  [diamond](https://sbegueria.github.io/spar/reference/diamond.md).
