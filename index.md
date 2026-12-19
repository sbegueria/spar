# spar

`spar` provides block-sparse, three-dimensional integer arrays for R
that are held in C++ memory and modified in place. On top of that
storage it implements the operations needed to extract events from a
gridded space-time field: thresholding, binary mathematical morphology
(erosion, dilation, opening, closing) with an arbitrary structuring
element, and labelling of connected components in three dimensions, with
optional periodic boundaries.

The array is divided into cubic blocks, and only the blocks that are not
uniform are allocated. A thresholded field, which is mostly background,
therefore takes a small fraction of the memory of the dense array, and
the operators work on it without making copies.

Missing cells (`NA`, for example the ocean in a land-only field) are
neutral in the morphological operators: they are never flagged, and they
do not erode the cells next to them.

`spar` is not specific to any variable. The companion package
[`segmntr`](https://github.com/sbegueria/segmntr) adds the geophysical
layer: reading netCDF cubes, computing area, volume and severity of each
event on the sphere, and mapping.

## Installation

`spar` contains C++ code and needs a C++17 compiler (Rtools on Windows,
the Xcode command line tools on macOS).

``` r

# install.packages("remotes")
remotes::install_github("sbegueria/spar")
```

## Example

``` r

library(spar)

# A synthetic field: noise plus one anomaly that grows and decays over time
set.seed(1)
d <- c(40, 30, 20)
z <- array(rnorm(prod(d)), d)
for (t in 1:d[3])
  z[, , t] <- z[, , t] - 3 * exp(-(t - 10)^2 / 18) *
    outer(exp(-((1:d[1]) - 20)^2 / 50), exp(-((1:d[2]) - 15)^2 / 50))

# Values are stored as integers, so scale before constructing the object
x <- spar(z * 1000)

spar.thres(x, -1280)   # 1 where the value is at or below the threshold, 0 elsewhere
open(x)                # removes isolated cells and narrow connections
close(x)               # fills small gaps
events <- segment(x)   # labels connected components; x now holds the event ids

head(events[order(-events$size), c("id", "size", "z_min", "z_max")], 3)
x[, , 10]              # one time slice of the label cube, as a base R array
```

All the operators above modify `x` in place and return nothing useful,
except
[`segment()`](https://sbegueria.github.io/spar/reference/segment.md),
which returns one row per event (number of cells, bounding box and
centroid, in cell indices).

[`open()`](https://sbegueria.github.io/spar/reference/open.md) and
[`close()`](https://sbegueria.github.io/spar/reference/close.md) mask
the base R functions of the same name while the package is attached. Use
[`base::open()`](https://rdrr.io/r/base/connections.html) and
[`base::close()`](https://rdrr.io/r/base/connections.html) for
connections.

## Documentation

- Function reference:
  [`help(package = "spar")`](https://sbegueria.github.io/spar/reference).
- Articles on the data structure, the morphological operators and the
  labelling are in `vignettes/articles/` and are built into the package
  website with
  [`pkgdown::build_site()`](https://pkgdown.r-lib.org/reference/build_site.html).
- A worked example on a synthetic cube is in the vignette
  [`vignette("spar", package = "spar")`](https://sbegueria.github.io/spar/articles/spar.md).

## Known limitations

- Values are stored as 32-bit integers. Real-valued fields have to be
  scaled (for example multiplied by 1000) before construction.
- The operators assume a binary mask with values 0, 1 and `NA`.
- See `NEWS.md` for a list of known issues in this version.

## Citation

If you use `spar`, please cite it as:

> Latorre, B. and Beguería, S. (2026). *spar: Sparse, Out-of-Core 3D
> Arrays with In-Place Morphology and Segmentation*. R package version
> 0.2.0. <https://doi.org/10.5281/zenodo.25402119>

The DOI resolves to the latest archived version, and each release has
its own DOI on the Zenodo record. The same citation is available in R
with `citation("spar")`, with a BibTeX entry, and in machine-readable
form in [`CITATION.cff`](https://sbegueria.github.io/spar/CITATION.cff).

The underlying C storage library was written by Borja Latorre
(<https://github.com/B0RJA/spar>). That library is kept unchanged in the
`legacy/` folder of this repository.

## Use of AI tools

AI coding assistants were used to help write documentation and tests and
to review the code. The authors reviewed all the work and are
responsible for it.

## Licence

GPL-3. See `LICENSE.md`.
