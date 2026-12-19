# Create a spar object

User-facing constructor for
[spar](https://sbegueria.github.io/spar/reference/spar-class.md)
objects. Note that numeric data are stored as integers by the backend,
so to keep decimal precision the caller should pre-scale the data (e.g.
multiply a z-index field by 1000 before construction, as done in the
segmentation pipeline).

## Usage

``` r
spar(data = NULL, dim = NULL, bs = 4, def = NA)
```

## Arguments

- data:

  Optional `array`/`matrix`/`vector` of values (see
  [initialize,spar-method](https://sbegueria.github.io/spar/reference/initialize-spar-method.md)).

- dim:

  Integer length-3 vector of dimensions (required if `data` is `NULL`).

- bs:

  Integer block size; defaults to 4.

- def:

  Default/background value; defaults to `NA`.

## Value

A `spar` object.

## Examples

``` r
# x <- spar(array(rnorm(1000), c(10,10,10)))
```
