# Duplicate a spar object

Returns an independent copy of the object, with the same values (missing
cells included), block size and periodic boundaries. Because `spar`
objects are modified in place, `y <- x` does not copy the data.

## Usage

``` r
spar.duplicate(x)
```

## Arguments

- x:

  A `spar` object.

## Value

A new `spar` object.
