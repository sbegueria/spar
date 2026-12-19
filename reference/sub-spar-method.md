# Extract values from a spar object

Subset a `spar` cube with the usual `x[i, j, k]` syntax. Supports:

- missing indices (whole dimension), positive, negative (drop) and
  logical subscripts;

- a single point (returns a scalar);

- a contiguous block (fast path via `sparGetBlock`/`sparExtractBlock`);

- arbitrary, non-contiguous index sets.

By default a base R array is returned; set `as.spar=TRUE` to return a
new `spar` object instead. The `which.i/j/k` flags return the resolved
1-based indices for that dimension instead of data (used internally by
`[<-`).

## Usage

``` r
# S4 method for class 'spar'
`[`(
  x,
  i,
  j,
  k,
  which.i = FALSE,
  which.j = FALSE,
  which.k = FALSE,
  as.spar = FALSE,
  ...,
  drop = TRUE
)
```

## Arguments

- x:

  A `spar` object.

- i, j, k:

  Indices along the three dimensions (any may be missing).

- which.i, which.j, which.k:

  Logical; if `TRUE`, return the resolved indices for that dimension
  instead of the data.

- as.spar:

  Logical; return a `spar` object instead of a base array.

- ...:

  Unused.

- drop:

  Unused (kept for signature compatibility).

## Value

A scalar, a base R array, or a `spar` object.
