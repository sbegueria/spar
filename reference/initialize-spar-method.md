# Initialize a spar object

S4 `initialize` method backing the
[`spar()`](https://sbegueria.github.io/spar/reference/spar.md)
constructor. It validates the inputs, allocates the C++ object via
`sparInit`, and (if `data` is supplied) copies the data into it.

## Usage

``` r
# S4 method for class 'spar'
initialize(.Object, data = NULL, dim = NULL, bs = NULL, def = NA)
```

## Arguments

- .Object:

  The object being initialized (supplied by `new()`).

- data:

  Optional `array`, `matrix` or `vector` with the values to store. A 2D
  matrix is treated as a single time slice (third dimension = 1).

- dim:

  Integer length-3 vector with the cube dimensions. Required when `data`
  is `NULL` or a bare vector; inferred from `data` otherwise.

- bs:

  Integer block size (side of the cubic storage blocks). Defaults to 4
  when `NULL`.

- def:

  The default (background) value; cells equal to it cost no memory.
  Defaults to `NA`.

## Value

The initialized `spar` object.
