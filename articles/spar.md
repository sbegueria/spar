# Introduction to \`spar\`

Abstract

A self-contained walkthrough of the `spar` sparse-array class and its
segmentation operators. `spar` identifies spatio-temporal events
(objects) in any binary field: a continuous variable thresholded into 1
(event present) / 0 (absent). This document builds a small **synthetic**
space-time cube with a few planted events in a noisy background, then
runs the complete pipeline (threshold -\> morphological cleaning -\> 3D
segmentation -\> per-event table) live. Because the data are generated
here, the document is fully reproducible and needs no external download.

## What this is

`spar` performs **object-based segmentation of spatio-temporal events**.
Given a continuous variable defined over a space-time grid, and a rule
that turns it into a binary field — **1 where an event is present, 0 (or
background) otherwise** — it identifies the contiguous space-time
**events (objects)**, labels each with a unique id, and characterizes
them in grid units (size, extent, duration).

The method is **not specific to any phenomenon**. The binary field can
come from any thresholded indicator: droughts (a drought index below a
threshold), heatwaves and marine heatwaves (temperature above a
threshold), extreme-precipitation spells, wind-gust episodes, or
**compound events** (e.g. hot-and-dry, by intersecting two criteria).
Throughout this introduction we use the neutral word *event*; in the
companion package `segmntr` the events happen to be **droughts** (a
drought index $`\le -1.28`$), but nothing in `spar` depends on that.

## Why `spar`?

Object-based segmentation of a continuous spatio-temporal field requires
the *entire* data cube to be available at once: an event is a connected
component in space **and** time, so it cannot be found by processing the
data in independent chunks. Real cubes (e.g. a global daily climate
field) are easily larger than RAM.

`spar` solves this with a **block-sparse, out-of-core** representation:
the cube is split into small cubic blocks, and only the blocks that
contain non-default (non-background) values are stored. For a
thresholded field — mostly background, with active cells sparse — this
is dramatically cheaper than a dense array, while still presenting the
familiar `x[i, j, k]` interface.

We demonstrate the full workflow on a small **synthetic** cube so the
whole thing runs in seconds and is perfectly reproducible.

## A synthetic space-time cube

We build a cube with two spatial dimensions (`nx` x `ny`) and a time
dimension (`nz` time steps). The background is spatially-correlated
noise; on top of it we plant three anomalies that switch on, peak, and
fade over time, each moving slightly in space. We use *negative*
departures here (as in a drought or cold-spell indicator) and later
threshold the lower tail; for upper-tail phenomena such as heatwaves or
extreme rainfall you would threshold the upper tail instead
(`lower = FALSE`). Values are interpreted as standardized anomalies
(z-units).

``` r

nx <- 120; ny <- 90; nz <- 60         # ~ 0.65 M cells, 60 time steps

# spatially smooth background: smooth white noise with a small moving-average
smooth2d <- function(m, k=2) {
  out <- m
  for (a in -k:k) for (b in -k:k) {
    out <- out + m[ ((row(m)-1+a) %% nrow(m)) + 1 +
                    nrow(m) * (((col(m)-1+b) %% ncol(m))) ]
  }
  out / ((2*k+1)^2 + 1)
}
z <- array(0, c(nx, ny, nz))
for (t in 1:nz) z[,,t] <- smooth2d(matrix(rnorm(nx*ny), nx, ny))
# rescale each slice back to ~unit variance
z <- z / sd(as.vector(z))

# a 3D Gaussian event anomaly centred at (cx,cy,ct), drifting in space
plant <- function(z, cx, cy, ct, amp=-3, sx=8, sy=6, st=4, drift=0) {
  for (t in 1:dim(z)[3]) {
    mx <- cx + drift*(t-ct); my <- cy
    gx <- exp(-((1:nx - mx)^2)/(2*sx^2))
    gy <- exp(-((1:ny - my)^2)/(2*sy^2))
    gt <- exp(-((t - ct)^2)/(2*st^2))
    z[,,t] <- z[,,t] + amp * outer(gx, gy) * gt
  }
  z
}
z <- plant(z, cx=35, cy=35, ct=16, amp=-3.6, sx=12, sy=9, st=6, drift=0.8) # big, moving
z <- plant(z, cx=80, cy=60, ct=24, amp=-3.0, sx=12, sy=9, st=7, drift=0  ) # medium, static
z <- plant(z, cx=55, cy=22, ct=50, amp=-2.9, sx=8,  sy=8, st=4)            # small, brief

dim(z)
## [1] 120  90  60
range(z)
## [1] -6.240286  4.460552
```

A small helper to display one time slice (blue = strong negative
anomaly):

``` r

plot_slice <- function(m, main='', col=NULL) {
  # spar's x[,,t] returns an nx-by-ny-by-1 array; drop to a 2D matrix
  if (length(dim(m)) == 3) m <- m[,,1]
  if (is.null(col)) col <- hcl.colors(20, 'Blue-Red 3')
  image(1:nrow(m), 1:ncol(m), m, main=main, xlab='x', ylab='y',
        col=col, useRaster=TRUE)
}
plot_slice(z[,,20], main='Synthetic anomaly field, t = 20')
```

![](spar_files/figure-html/plotHelper-1.png)

## Build a `spar` object

The backend stores values as integers, so to keep three decimals of
precision we multiply by 1000 before construction. Values are truncated
to integers, so that a field stored without this scaling would lose its
decimals, and the threshold has to be scaled in the same way. We name
the object `events` — it will hold the indicator field, then the binary
event mask, then the event labels, as the pipeline progresses. The
constructor reports its memory footprint via
[`summary()`](https://rdrr.io/r/base/summary.html).

``` r

events <- spar(z * 1000)
summary(events)
## Object of class 'spar'
## Using 2773800  bytes (2.6 MB)
## Dimensions: 120,90,60
## Block size: 4
dim(events)
## [1] 120  90  60
```

Indexing returns ordinary R arrays, so a `spar` object can be plotted or
analysed like any cube:

``` r

plot_slice(events[,,20] / 1000, main='Same slice, read back from the spar object')
```

![](spar_files/figure-html/sparIndex-1.png)

## Thresholding

We flag the **active cells** as those with anomaly $`\le -1.28`$ (≈ the
1-in-10 lower tail). `spar.thres` rewrites the object **in place** as a
binary mask (1 = active cell, background otherwise) — far cheaper than
materializing a logical array. (Once segmented, the active cells making
up each labelled component become that event’s *event cells*.) By
default `spar.thres` flags the lower tail, that is, the cells at or
below the threshold. For a phenomenon defined by the upper tail, use
`spar.thres(x, thres, lower = FALSE)`, which flags the cells at or above
the threshold.

``` r

thres <- -1.28
spar.thres(events, thres * 1000)
plot_slice(events[,,20], main='Thresholded mask, t = 20 (1 = active cell)',
           col=c('grey90','steelblue'))
```

![](spar_files/figure-html/threshold-1.png)

Note the random speckle: thresholding white noise leaves many isolated
single active cells that will not form real events. We remove them next.

## Morphological cleaning

An **opening** (erode then dilate) removes small specks and thin
protrusions; a **closing** (dilate then erode) fills small holes.
Together they simplify object shapes without a net gain or loss of mass.
Here we use a **5x5x3 diamond** (eroding two cells per side in space,
one in time): small enough relative to the now-larger events to leave
them intact, while still clearing the random noise. Pick the structuring
element to match the scale of the noise, not the scale of the events.

``` r

# a (5,5,3) diamond-shaped structuring element
dia_553 <- array(0, dim=c(5,5,3))
dia_553[,,1] <- c(0,0,0,0,0, 0,0,1,0,0, 0,1,1,1,0, 0,0,1,0,0, 0,0,0,0,0)
dia_553[,,2] <- c(0,0,1,0,0, 0,1,1,1,0, 1,1,1,1,1, 0,1,1,1,0, 0,0,1,0,0)
dia_553[,,3] <- c(0,0,0,0,0, 0,0,1,0,0, 0,1,1,1,0, 0,0,1,0,0, 0,0,0,0,0)

open(events,  gen=dia_553)   # erode + dilate, in place
close(events, gen=dia_553)   # dilate + erode, in place

plot_slice(events[,,20], main='After open + close, t = 20',
           col=c('grey90','steelblue'))
```

![](spar_files/figure-html/morphology-1.png)

## Segmentation

[`segment()`](https://sbegueria.github.io/spar/reference/segment.md)
labels the 3D connected components: every contiguous run of active cells
in space and time becomes one **event (object)** with a unique `id`,
written back into `events`. It returns a table with one row per event
(id, size in cells, bounding box and centroid; coordinates are 1-based).

``` r

seg <- segment(events)
nrow(seg)
## [1] 6
head(seg[order(-seg$size), ])
##   id size x_min y_min z_min x_max y_max z_max x_centroid y_centroid z_centroid
## 1  1 4068    18    22     9    49    48    24         34         35         16
## 2  2 3266    66    43    15    96    71    32         80         59         23
## 6  6  861    45    16    47    64    30    55         55         22         50
## 4  4   34    43    37    26    48    42    28         45         39         27
## 3  3   23    89    68    22    93    72    24         91         70         23
## 5  5   23   106    42    43   110    46    45        108         44         44
```

The label field can be displayed too — each event is a different colour:

``` r

plot_slice(events[,,20], main='Event labels, t = 20',
           col=c('grey90', hcl.colors(max(1, nrow(seg)), 'Dark 3')))
```

![](spar_files/figure-html/plotLabels-1.png)

## Per-event metrics

We add the inclusive extents in each dimension. `z_ext` is the event’s
**duration** (in time steps); `size` is its space-time volume in cells.
Lacking real cell areas here, we use a simple **magnitude** =
$`\log_{10}(\text{size})`$. The package `segmntr` computes the areas in
km² and defines the magnitude of an event from its largest area.

``` r

seg$x_ext <- seg$x_max - seg$x_min + 1
seg$y_ext <- seg$y_max - seg$y_min + 1
seg$z_ext <- seg$z_max - seg$z_min + 1          # duration, in time steps
seg$magnitude <- log10(seg$size)

seg <- seg[order(-seg$magnitude), ]
rownames(seg) <- NULL
seg[, c('id','size','x_ext','y_ext','z_ext','magnitude')]
##   id size x_ext y_ext z_ext magnitude
## 1  1 4068    32    27    16  3.609381
## 2  2 3266    31    29    18  3.514016
## 3  6  861    20    15     9  2.935003
## 4  4   34     6     6     3  1.531479
## 5  3   23     5     5     3  1.361728
## 6  5   23     5     5     3  1.361728
```

The three planted events stand out as the largest, longest-lived
objects; any remaining tiny objects are noise survivors that the
morphology did not fully remove.

``` r

barplot(sort(seg$magnitude, decreasing=TRUE),
        names.arg=seg$id[order(-seg$magnitude)],
        col='steelblue', xlab='event id', ylab='magnitude  (log10 size)',
        main='Event magnitudes')
```

![](spar_files/figure-html/magnitudePlot-1.png)

## Following a single event

We isolate the three largest events and look at how the number of event
cells they cover evolves over time — the building block of the per-event
reports of `segmntr`.

``` r

ev <- seg$id[1]
ncells <- sapply(1:nz, function(t) sum(events[,,t] == ev, na.rm=TRUE))
plot(1:nz, ncells, type='h', lwd=3, col='steelblue',
     xlab='time step', ylab='event cells',
     main=paste('Extent over time - event', ev))
```

![](spar_files/figure-html/oneEvent-1.png)

``` r

ev <- seg$id[2]
ncells <- sapply(1:nz, function(t) sum(events[,,t] == ev, na.rm=TRUE))
plot(1:nz, ncells, type='h', lwd=3, col='steelblue',
     xlab='time step', ylab='event cells',
     main=paste('Extent over time - event', ev))
```

![](spar_files/figure-html/oneEvent_2-1.png)

``` r

ev <- seg$id[3]
ncells <- sapply(1:nz, function(t) sum(events[,,t] == ev, na.rm=TRUE))
plot(1:nz, ncells, type='h', lwd=3, col='steelblue',
     xlab='time step', ylab='event cells',
     main=paste('Extent over time - event', ev))
```

![](spar_files/figure-html/oneEvent_3-1.png)

## Persistence

`spar` objects are written to / read from disk with
[`spar.save()`](https://sbegueria.github.io/spar/reference/spar.save.md)
/
[`spar.load()`](https://sbegueria.github.io/spar/reference/spar.load.md)
(compress the file afterwards to save space):

``` r

f <- tempfile(fileext='.spar')
spar.save(events, f)
events2 <- spar.load(f)
dim(events2)
## [1] 120  90  60
identical(events[,,20], events2[,,20])
## [1] TRUE
unlink(f)
```

## Summary

This synthetic example exercised the whole `spar` pipeline:

1.  build a `spar` cube from an array,
2.  [`spar.thres()`](https://sbegueria.github.io/spar/reference/spar.thres.md)
    to a binary event mask,
3.  [`open()`](https://sbegueria.github.io/spar/reference/open.md) /
    [`close()`](https://sbegueria.github.io/spar/reference/close.md)
    morphological cleaning,
4.  [`segment()`](https://sbegueria.github.io/spar/reference/segment.md)
    into labelled 3D events (objects),
5.  derive per-event measures in grid units (extent, duration,
    magnitude),
6.  save / load.

The same steps apply unchanged to any thresholded indicator. To attach
coordinates and dates to the events and to compute their area, volume
and severity in physical units, see the package `segmntr`
(<https://sbegueria.github.io/segmntr/>), whose first vignette applies
these steps to a regional crop of a drought index.
