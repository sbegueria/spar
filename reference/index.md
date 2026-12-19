# Package index

## The spar object

- [`spar()`](https://sbegueria.github.io/spar/reference/spar.md) :
  Create a spar object
- [`spar-class`](https://sbegueria.github.io/spar/reference/spar-class.md)
  : The spar S4 class
- [`initialize(`*`<spar>`*`)`](https://sbegueria.github.io/spar/reference/initialize-spar-method.md)
  : Initialize a spar object
- [`coerce-array-spar`](https://sbegueria.github.io/spar/reference/coerce-array-spar.md)
  : Coerce an array to a spar object
- [`as.spar.integer()`](https://sbegueria.github.io/spar/reference/as.spar.integer.md)
  : Coerce a vector to a spar object
- [`spar_stream()`](https://sbegueria.github.io/spar/reference/spar_stream.md)
  : Stream-construct a sparse binary mask, one slice at a time
  (out-of-core)
- [`spar.duplicate()`](https://sbegueria.github.io/spar/reference/spar.duplicate.md)
  : Duplicate a spar object

## Access and inspection

- [`` `[`( ``*`<spar>`*`)`](https://sbegueria.github.io/spar/reference/sub-spar-method.md)
  : Extract values from a spar object
- [`` `[<-`( ``*`<spar>`*`)`](https://sbegueria.github.io/spar/reference/subset-spar-method.md)
  : Replace values in a spar object
- [`dim(`*`<spar>`*`)`](https://sbegueria.github.io/spar/reference/dim-spar-method.md)
  : Dimensions of a spar object
- [`head(`*`<spar>`*`)`](https://sbegueria.github.io/spar/reference/head-spar-method.md)
  : First cells of a spar object
- [`show(`*`<spar>`*`)`](https://sbegueria.github.io/spar/reference/show-spar-method.md)
  : Print a spar object
- [`summary(`*`<spar>`*`)`](https://sbegueria.github.io/spar/reference/summary-spar-method.md)
  : Summary of a spar object
- [`size()`](https://sbegueria.github.io/spar/reference/size.md) :
  Memory footprint of a spar object
- [`bsize()`](https://sbegueria.github.io/spar/reference/bsize.md) :
  Block size of a spar object
- [`seqRead()`](https://sbegueria.github.io/spar/reference/seqRead.md) :
  Sequential read of a spar object

## Thresholding and morphology

- [`spar.thres()`](https://sbegueria.github.io/spar/reference/spar.thres.md)
  : Threshold a spar object
- [`diamond`](https://sbegueria.github.io/spar/reference/diamond.md) :
  Default structuring element: a 3-cell 3D diamond
- [`erode()`](https://sbegueria.github.io/spar/reference/erode.md) :
  Erode a spar object
- [`dilate()`](https://sbegueria.github.io/spar/reference/dilate.md) :
  Dilate a spar object
- [`open()`](https://sbegueria.github.io/spar/reference/open.md) :
  Morphological opening
- [`close()`](https://sbegueria.github.io/spar/reference/close.md) :
  Morphological closing

## Segmentation and periodic boundaries

- [`segment()`](https://sbegueria.github.io/spar/reference/segment.md) :
  Segment a spar object into 3D connected components
- [`periodic()`](https://sbegueria.github.io/spar/reference/periodic.md)
  : Periodic boundaries of a spar object

## Storage management and input/output

- [`optimize_bs()`](https://sbegueria.github.io/spar/reference/optimize_bs.md)
  : Optimize the block size of a spar object
- [`redim()`](https://sbegueria.github.io/spar/reference/redim.md) :
  Resize a spar object
- [`reset()`](https://sbegueria.github.io/spar/reference/reset.md) :
  Reset a spar object to its default value
- [`sbind()`](https://sbegueria.github.io/spar/reference/sbind.md) :
  Append data to a spar object along a dimension
- [`rm.spar()`](https://sbegueria.github.io/spar/reference/rm.spar.md) :
  Free a spar object's memory
- [`spar.save()`](https://sbegueria.github.io/spar/reference/spar.save.md)
  : Save a spar object to disk
- [`spar.load()`](https://sbegueria.github.io/spar/reference/spar.load.md)
  : Load a spar object from disk

## Package

- [`spar-package`](https://sbegueria.github.io/spar/reference/spar-package.md)
  : spar: sparse, out-of-core 3D arrays for R
