# Optimize the block size of a spar object

Returns a new spar object with a block size chosen by the backend to
minimize memory use for the current data distribution. The input object
is left unchanged and remains valid.

## Usage

``` r
optimize_bs(.Object)

# S4 method for class 'spar'
optimize_bs(.Object)
```

## Arguments

- .Object:

  A `spar` object.

## Value

A new, block-size-optimized `spar` object.

## Details

Named `optimize_bs` rather than `optim`: an S4 generic called `optim`
would sit on the search path ahead of
[`stats::optim()`](https://rdrr.io/r/stats/optim.html) and mask it,
breaking any code attached after spar that relies on the base optimizer
(e.g. poweRlaw's maximum-likelihood fits).
