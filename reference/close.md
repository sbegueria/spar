# Morphological closing

Dilation followed by erosion. Fills small holes and gaps while roughly
preserving the size of objects. Operates in place. Used after
[`open()`](https://sbegueria.github.io/spar/reference/open.md) in the
segmentation pipeline to clean the thresholded field before labelling.

## Usage

``` r
close(x, gen = diamond)
```

## Arguments

- x:

  A `spar` object (binary mask).

- gen:

  The structuring element (see
  [`erode()`](https://sbegueria.github.io/spar/reference/erode.md)).
  Defaults to
  [diamond](https://sbegueria.github.io/spar/reference/diamond.md).
