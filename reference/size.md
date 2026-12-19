# Memory footprint of a spar object

Reports the amount of memory used by the block-sparse storage.

## Usage

``` r
size(x, units = "B", show.units = TRUE, ...)

# S4 method for class 'spar'
size(x, units = "B", show.units = TRUE)
```

## Arguments

- x:

  A `spar` object.

- units:

  One of `'B'` (bytes), `'b'` (bits), `'KB'`, `'MB'`, `'GB'`, `'TB'`.

- show.units:

  Logical; append the unit label to the returned string.

- ...:

  Unused.

## Value

A character string with the size (and optionally its unit).
