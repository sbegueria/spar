# Replace values in a spar object

Assign into a `spar` cube with `x[i, j, k] <- value`. Handles single
points, contiguous blocks and arbitrary index sets. `value` must have as
many elements as the selected region
(`length(i) * length(j) * length(k)`). The write is performed in place
on the underlying C++ object.

## Usage

``` r
# S4 method for class 'spar'
x[i, j, k] <- value
```

## Arguments

- x:

  A `spar` object.

- i, j, k:

  Indices along the three dimensions (any may be missing).

- value:

  Replacement values.

## Value

The modified `spar` object.
