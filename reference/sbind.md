# Append data to a spar object along a dimension

Binds `new` onto `x` along dimension `along` (default 3, the time axis),
analogous to `abind`. The non-binding dimensions must match. Modifies
`x` in place. Lets a cube be assembled slice-by-slice when it cannot be
read into RAM all at once.

## Usage

``` r
sbind(x, new, along = 3, ...)
```

## Arguments

- x:

  A `spar` object.

- new:

  A `spar` object or an array coercible to one.

- along:

  Dimension along which to append (1, 2 or 3; default 3).

- ...:

  Unused.
