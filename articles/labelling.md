# Connected-component labelling

> This article is adapted from the manuscript that describes `spar` and
> `segmntr`. The text is the authors’; only the format and the
> cross-references were changed.

## Three-dimensional connected-component segmentation with periodic boundaries

The cleaned binary mask is partitioned into events by `segment`, which
labels the connected components of the 3D cube: every maximal set of
foreground cells that are contiguous in space and time receives a unique
integer id, written back into the cube in place so that the array itself
becomes the label field.

Labelling uses a single raster scan over the cube. When the scan meets a
foreground cell that has not yet been assigned, that cell seeds a new
component and the region is grown by a flood fill (`sparGrow`): the
seed’s foreground neighbours are pushed onto an explicit FIFO queue (a
linked list, so recursion depth is never a limit even for
continent-sized components) and drained until the component is
exhausted, each visited cell being labelled and its neighbours enqueued.
Growth uses 6-connectivity – the six face-adjacent neighbours – so cells
touching only at an edge or corner belong to different events. As it
grows, the routine accumulates the component’s cell count, its inclusive
bounding box and the running sums needed for its centroid, so no second
pass over the data is required to compute per-component geometry. Labels
are marked negative during growth to distinguish explored from
unexplored cells and made positive in a final pass; the routine returns
a table of id, size, bounding box and centroid, converted from the
backend’s 0-based indices to R’s 1-based convention.

Connectivity can **wrap around any axis**, set per-dimension through the
`is.periodic` argument. This is essential for global fields on a
longitude grid: an event straddling the antimeridian occupies cells at
both the first and last longitude columns, and without a periodic
connection along that axis it would be incorrectly split into two
events. Setting the longitude dimension periodic makes the flood fill
treat the last column as adjacent to the first, so trans-antimeridian
events are recovered as single objects – a correctness property that
raster tools operating slice-by-slice on a flat grid do not provide
(Figure 1).

![](figures/fig_segmentation.png)

**Figure 1.** Connected-component segmentation of the cleaned mask on a
representative $`(x,y)`$ slice, coloured by event id, without (a) and
with (b) periodicity in the longitude ($`x`$) axis. The two blobs at
opposite $`x`$-edges are labelled as separate events without wrapping
but recovered as a single event with it (five events versus four); the
bridged central blob (see the article [Mathematical
morphology](https://sbegueria.github.io/spar/articles/morphology.md)) is
one event throughout (Sect. 2.5).

![](figures/fig_segmentation_time.png)

**Figure 2.** The segmentation is genuinely three-dimensional: two
features that are spatially separate at one time step (a) but grow
together at a later one (b) form a single space-time event. They are
therefore assigned the *same* id even in the earlier slice where they
appear disconnected (both drawn in one colour) – their connection runs
through the time axis (Sect. 2.5).
