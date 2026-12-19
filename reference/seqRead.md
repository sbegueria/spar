# Sequential read of a spar object

Reads the cube's values in linear (sequential) storage order, between
linear positions `i` and `j`. Useful for streaming large objects without
materializing them.

## Usage

``` r
seqRead(x, i, j)
```

## Arguments

- x:

  A `spar` object.

- i, j:

  Linear start and end positions (1-based, within the cube), with
  `i <= j`. Position `p` is the cell `x[, , ][p]`.

## Value

An integer vector with the `j - i + 1` values.
