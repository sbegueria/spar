# spar: sparse, out-of-core 3D arrays for R

The `spar` package provides an S4 class and a set of methods to store
and operate on very large three-dimensional arrays (typically space x
space x time geospatial data cubes) that may be larger than the
available RAM.

## Details

Data are held by a C++ backend (see `../C/spar.cpp`) in a block-sparse
representation: the cube is split into cubic blocks of side `bs`, and
only the blocks that contain non-default values are actually allocated.
A "default" value (typically `NA`, the background) costs no memory. This
makes the structure efficient for data cubes that are mostly background,
such as a thresholded field where only the cells matching certain
criteria are stored.

The R layer (`spar` S4 class) is a thin wrapper around an `externalptr`
to the C++ object. All the heavy lifting (indexing, morphology,
segmentation, I/O) is delegated to the compiled `spar*` functions
exposed via Rcpp.

Main entry points:

- [`spar()`](https://sbegueria.github.io/spar/reference/spar.md) -
  construct a spar object from an array, matrix or vector.

- `[` / `[<-` - extract and replace points, contiguous blocks or
  arbitrary index sets (see the extract/replace methods below).

- [`spar.thres()`](https://sbegueria.github.io/spar/reference/spar.thres.md) -
  in-place thresholding (event / background mask).

- [`erode()`](https://sbegueria.github.io/spar/reference/erode.md),
  [`dilate()`](https://sbegueria.github.io/spar/reference/dilate.md),
  [`open()`](https://sbegueria.github.io/spar/reference/open.md),
  [`close()`](https://sbegueria.github.io/spar/reference/close.md) -
  binary morphology.

- [`segment()`](https://sbegueria.github.io/spar/reference/segment.md) -
  3D connected-component labelling of the cube.

- [`spar.save()`](https://sbegueria.github.io/spar/reference/spar.save.md)
  /
  [`spar.load()`](https://sbegueria.github.io/spar/reference/spar.load.md) -
  persist to / read from disk.

Note that most in-place operators (`spar.thres`, `erode`, `dilate`,
`open`, `close`, `reset`, `redim`, `sbind`) modify the underlying C++
object *by reference*: they change `x` itself rather than returning a
copy. This is deliberate, to avoid duplicating multi-GB objects.

## See also

Useful links:

- <https://github.com/sbegueria/spar>

- <https://sbegueria.github.io/spar/>

- Report bugs at <https://github.com/sbegueria/spar/issues>

## Author

Borja Latorre and Santiago Beguería
