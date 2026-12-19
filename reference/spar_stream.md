# Stream-construct a sparse binary mask, one slice at a time (out-of-core)

Builds a binary event mask from a cube that is *never held densely in
RAM*. For each z-slice, `slice_fun(z)` returns an `nx x ny` numeric
matrix (e.g. one time step read from a NetCDF hyperslab); cells passing
the threshold are marked foreground (`1`), the other valid cells stay
background (`0`) and missing cells are stored as `NA`, as in the in-core
path ([`spar()`](https://sbegueria.github.io/spar/reference/spar.md)
followed by
[`spar.thres()`](https://sbegueria.github.io/spar/reference/spar.thres.md)),
so that both paths give the same result after morphology and
[`segment()`](https://sbegueria.github.io/spar/reference/segment.md).
Blocks that hold a single value are not allocated. Peak memory is
therefore one dense 2D slice plus the accumulating sparse object - the
full cube is never materialized. This is the out-of-core ingestion path;
contrast the in-core
[`spar()`](https://sbegueria.github.io/spar/reference/spar.md)
constructor, which needs the whole dense array at once (and so caps the
tractable cube at what fits densely in RAM).

## Usage

``` r
spar_stream(dim, slice_fun, thr, bs = 4, lower = TRUE)
```

## Arguments

- dim:

  Integer length-3 vector `c(nx, ny, nz)`.

- slice_fun:

  Function of one integer `z`, returning an `nx x ny` matrix.

- thr:

  Threshold value (in the slice's own units).

- bs:

  Integer block size.

- lower:

  Logical; if `TRUE` (default) foreground is `slice <= thr`, else
  `slice >= thr`.

## Value

A binary `spar` mask (foreground `1`, background `0`, missing `NA`).

## Details

Events are the cells at or below `thr` (the drought convention, matching
[`spar.thres()`](https://sbegueria.github.io/spar/reference/spar.thres.md));
set `lower=FALSE` to keep cells at or above `thr` instead. The returned
object is already a binary mask, ready for morphology and
[`segment()`](https://sbegueria.github.io/spar/reference/segment.md).
