# Segment a spar object into 3D connected components

Labels the connected components (events) of a binary `spar` cube:
contiguous runs of foreground cells in space and time are assigned a
unique integer id, written back into `x` in place. Returns a table with
one row per event.

## Usage

``` r
segment(x, is.periodic = periodic(x))
```

## Arguments

- x:

  A `spar` object (binary mask); modified in place to hold the labels.

- is.periodic:

  Logical length-3 vector marking which dimensions wrap around. Defaults
  to the setting stored on the object (see
  [`periodic()`](https://sbegueria.github.io/spar/reference/periodic.md)),
  which is no periodic dimension unless it has been set.

## Value

A data frame of per-event metadata (see Details).

## Details

Connectivity may wrap around any dimension via `is.periodic` (e.g. set
the longitude dimension periodic for global data so events can cross the
antimeridian).

The returned data frame has columns: `id`, `size` (number of cells), the
bounding box (`x_min,y_min,z_min,x_max,y_max,z_max`) and the centroid
(`x_centroid,y_centroid,z_centroid`). All coordinate columns are
converted from the backend's 0-based indices to R's 1-based indexing.
