# Changelog

## spar 0.2.0

First release as an R package. The previous public state of this
repository was the stand-alone C library (`spar.h`), last updated in
2013.

### New

- R package with an S4 class `spar` that wraps the C++ storage, with `[`
  and `[<-` methods, [`dim()`](https://rdrr.io/r/base/dim.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`size()`](https://sbegueria.github.io/spar/reference/size.md) and
  [`bsize()`](https://sbegueria.github.io/spar/reference/bsize.md).
- In-place thresholding
  ([`spar.thres()`](https://sbegueria.github.io/spar/reference/spar.thres.md)),
  binary morphology
  ([`erode()`](https://sbegueria.github.io/spar/reference/erode.md),
  [`dilate()`](https://sbegueria.github.io/spar/reference/dilate.md),
  [`open()`](https://sbegueria.github.io/spar/reference/open.md),
  [`close()`](https://sbegueria.github.io/spar/reference/close.md)) with
  an arbitrary structuring element, and three-dimensional
  connected-component labelling
  ([`segment()`](https://sbegueria.github.io/spar/reference/segment.md))
  with optional periodic boundaries on each axis.
- [`spar_stream()`](https://sbegueria.github.io/spar/reference/spar_stream.md)
  builds a binary mask one slice at a time, so that the dense cube is
  never held in memory.
- [`spar.save()`](https://sbegueria.github.io/spar/reference/spar.save.md)
  and
  [`spar.load()`](https://sbegueria.github.io/spar/reference/spar.load.md)
  write and read the object in a binary format.

### Changes

- Morphology treats missing cells as neutral. `NA` cells stay `NA`, they
  are ignored as neighbours, and cells outside the array are ignored as
  well, so that neither a coastline nor the border of the array erodes
  the foreground.
- Memory fix: the external pointer now has a finalizer that releases the
  block table and the block data. Before, only the struct was freed when
  an object was garbage-collected, and the blocks leaked.
  [`rm.spar()`](https://sbegueria.github.io/spar/reference/rm.spar.md)
  and
  [`optimize_bs()`](https://sbegueria.github.io/spar/reference/optimize_bs.md)
  clear the pointer, so that memory is not freed twice.
- The block-size optimiser is exported as
  [`optimize_bs()`](https://sbegueria.github.io/spar/reference/optimize_bs.md)
  (it was [`optim()`](https://rdrr.io/r/stats/optim.html), which masked
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html)).
- Progress output to the console is disabled unless the package is
  compiled with `VERBOSE` defined.
- A vignette, `spar`, runs the pipeline on a synthetic cube. It was the
  first vignette of `segmntr`.
- Documentation completed and a test suite added. The tests compare the
  operators with brute-force implementations on dense arrays.

### Bug fixes

These defects were found while writing the tests. Each fix has a test
that failed before it. None of them affects the default pipeline
([`spar()`](https://sbegueria.github.io/spar/reference/spar.md),
[`spar.thres()`](https://sbegueria.github.io/spar/reference/spar.thres.md)
on the lower tail,
[`open()`](https://sbegueria.github.io/spar/reference/open.md),
[`close()`](https://sbegueria.github.io/spar/reference/close.md),
[`segment()`](https://sbegueria.github.io/spar/reference/segment.md)
without periodic boundaries), whose labels and component table are
unchanged.

- [`sbind()`](https://sbegueria.github.io/spar/reference/sbind.md)
  failed with “Range and data size doesn’t match”. The new data are now
  written in the range that is added along the binding dimension.
- [`seqRead()`](https://sbegueria.github.io/spar/reference/seqRead.md)
  returned a wrong first value and raised an out-of-bounds warning.
  Positions are 1-based and the result has `j - i + 1` values.
- `x[i, j, k, as.spar = TRUE]` returned the wrong number of slices when
  `k` was not a contiguous range.
- `spar(m)` with a two-dimensional matrix and no `dim` stopped with an
  error. A matrix is now taken as one slice, as documented.
- `optimize_bs(x)` invalidated `x`. The argument is now left unchanged.
- The argument `lower` of
  [`spar.thres()`](https://sbegueria.github.io/spar/reference/spar.thres.md)
  had no effect. `lower = TRUE`, which is now the default, flags the
  cells at or below the threshold, as before. `lower = FALSE` flags the
  cells at or above it. Code that passed `lower = FALSE` and relied on
  the lower tail being flagged has to drop the argument.
- [`spar_stream()`](https://sbegueria.github.io/spar/reference/spar_stream.md)
  stored missing cells as background (0). It now keeps them as `NA`, so
  that it gives the same result as
  [`spar()`](https://sbegueria.github.io/spar/reference/spar.md)
  followed by
  [`spar.thres()`](https://sbegueria.github.io/spar/reference/spar.thres.md),
  also after
  [`open()`](https://sbegueria.github.io/spar/reference/open.md),
  [`close()`](https://sbegueria.github.io/spar/reference/close.md) and
  [`segment()`](https://sbegueria.github.io/spar/reference/segment.md).
- An index of zero or `NA`, as in `x[0, 1, 1]`, printed a message and
  returned
  0.  It is now an error.
- With a periodic third dimension,
  [`erode()`](https://sbegueria.github.io/spar/reference/erode.md) and
  [`dilate()`](https://sbegueria.github.io/spar/reference/dilate.md)
  read slices that had already been released, and gave wrong values in
  the last slices.
- The help page of
  [`spar.duplicate()`](https://sbegueria.github.io/spar/reference/spar.duplicate.md)
  warned of a defect that does not exist.
- Messages from the compiled code go through `REprintf()` and no longer
  write to `stderr` directly.

### New in this round of fixes

- [`periodic()`](https://sbegueria.github.io/spar/reference/periodic.md)
  sets or reads the dimensions along which the array wraps around. The
  morphological operators honour it, and
  [`segment()`](https://sbegueria.github.io/spar/reference/segment.md)
  uses it as the default of its argument `is.periodic`. Objects are not
  periodic unless it is set, so the default behaviour is unchanged.

### Known issues

- The centroid columns returned by
  [`segment()`](https://sbegueria.github.io/spar/reference/segment.md)
  are the mean cell index truncated to a whole cell, not rounded.
- [`spar.load()`](https://sbegueria.github.io/spar/reference/spar.load.md)
  does not read compressed files.
