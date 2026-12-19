# Threshold a spar object

Applies a threshold in place, turning the cube into a binary (event /
background) mask: cells passing the threshold become 1 (active cells),
the rest become the background value. Far more efficient in RAM and time
than base R logical operations on the materialized array. (After
[`segment()`](https://sbegueria.github.io/spar/reference/segment.md) the
active cells that form each labelled component are its "event cells".)

## Usage

``` r
spar.thres(x, thres, lower = TRUE)
```

## Arguments

- x:

  A `spar` object.

- thres:

  Threshold value (in the same scaled units as the stored data, e.g.
  SEDI \* 1000).

- lower:

  Logical. If `TRUE` (default), the cells at or below `thres` are
  flagged (the lower tail, as for drought). If `FALSE`, the cells at or
  above `thres` are flagged (the upper tail, as for heatwaves or wet
  spells).
