# Periodic boundaries of a spar object

Sets or reads the dimensions along which the array wraps around. The
setting is stored on the object and is used by the morphological
operators
([`erode()`](https://sbegueria.github.io/spar/reference/erode.md),
[`dilate()`](https://sbegueria.github.io/spar/reference/dilate.md),
[`open()`](https://sbegueria.github.io/spar/reference/open.md),
[`close()`](https://sbegueria.github.io/spar/reference/close.md)) and by
[`segment()`](https://sbegueria.github.io/spar/reference/segment.md).
Objects are not periodic when created. The argument `is.periodic` of
[`segment()`](https://sbegueria.github.io/spar/reference/segment.md)
defaults to the setting stored on the object and replaces it when given.

## Usage

``` r
periodic(x, is.periodic)
```

## Arguments

- x:

  A `spar` object.

- is.periodic:

  Logical length-3 vector marking which dimensions wrap around. If
  missing, the current setting is returned and nothing changes.

## Value

The logical length-3 vector of periodic dimensions (invisibly when it is
set).

## Examples

``` r
x <- spar(array(c(1L, 0L, 0L, 1L), c(4, 1, 1)))
periodic(x)
#> [1] FALSE FALSE FALSE
periodic(x, c(TRUE, FALSE, FALSE))
```
