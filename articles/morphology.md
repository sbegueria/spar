# Mathematical morphology

> This article is adapted from the manuscript that describes `spar` and
> `segmntr`. The text is the authors’; only the format and the
> cross-references were changed.

## The operators

Thresholding alone yields a noisy mask: isolated speckle cells that are
artefacts rather than events, and small gaps that spuriously sever what
should be a single object. `spar` cleans the mask with binary
mathematical morphology before labelling. The four operators are the
standard ones – erosion, dilation, and their compositions opening (erode
then dilate) and closing (dilate then erode) – each parameterised by a
**structuring element**: an odd-sized 3D array of 0s and 1s that defines
the neighbourhood. The default is a $`3\times3\times3`$ diamond,
i.e. the six face-adjacent neighbours in three dimensions.

Erosion removes boundary cells, deleting objects smaller than the
structuring element and thin protrusions; dilation adds boundary cells,
filling pits and bridging narrow gaps. Opening therefore removes small
spurious objects while preserving the extent of larger ones, and closing
fills small holes and reconnects objects fragmented by sub-threshold
cells. Applied in sequence (opening to despeckle, then closing to
consolidate), they turn a ragged threshold mask into coherent space-time
objects without materially changing the size of genuine events (Figure
1). As with every other operation, morphology runs in C++ over the
block-sparse representation and modifies the cube in place.

![](figures/fig_morphology.png)

**Figure 1.** Effect of binary mathematical morphology on a noisy
threshold mask: opening despeckles, closing reconnects (Sect. 2.4).

Because the third axis is time, the structuring element couples space
and time: a non-degenerate temporal extent in the kernel means an event
must persist across neighbouring time steps to survive erosion, and
brief single-step interruptions are bridged by closing. Morphology is
thus also where the analyst encodes how much temporal intermittency is
tolerated within one event.

## Missing cells

> This section was written for the package documentation and is not part
> of the manuscript. It describes the behaviour of version 0.2.0, as
> verified by the test suite.

Cells with a missing value (`NA`), such as the ocean in a field defined
over land, are neutral in the four operators:

- a missing cell stays missing after any operator;
- a missing cell is ignored when it falls under the structuring element,
  so that it neither erodes a neighbouring foreground cell nor is
  counted as foreground in a dilation;
- cells outside the array are ignored in the same way, so that the
  border of the array does not erode the foreground either.

A foreground cell is therefore removed by an erosion only if some cell
under the structuring element is a valid background cell (0). Without
this rule an opening would remove a strip of cells along every
coastline, as wide as the radius of the structuring element.

``` r

a <- array(1L, c(5, 5, 5)); a[3, 3, 2] <- NA   # all foreground, one missing cell
x <- spar(a); erode(x)
identical(x[, , ], a)                           # TRUE: nothing is eroded

a[3, 3, 2] <- 0L                                # the same cell as background
x <- spar(a); erode(x)
x[3, 3, 3]                                      # 0: the neighbour is eroded
```

Two points to keep in mind. First,
[`spar_stream()`](https://sbegueria.github.io/spar/reference/spar_stream.md)
keeps missing cells as `NA`, so that the streaming path and the in-core
path give the same result next to missing cells. Second, the operators
treat every axis as not periodic unless the periodic dimensions have
been declared on the object with
[`periodic()`](https://sbegueria.github.io/spar/reference/periodic.md),
in which case the structuring element wraps around those dimensions.
