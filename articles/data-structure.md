# Data structure and storage

> This article is adapted from the manuscript that describes `spar` and
> `segmntr`. The text is the authors’; only the format and the
> cross-references were changed.

## Why a sparse array for event extraction

The operation is intrinsically **three-dimensional**. An event is a
connected region in two space dimensions *and* time, so identifying
events is a 3D connected-component problem on a lon $`\times`$ lat
$`\times`$ time cube, with two further requirements that general-purpose
image tools rarely satisfy together. First, raw threshold masks are
noisy – isolated speckle and one-step gaps – and must be regularised by
mathematical morphology (opening to despeckle, closing to reconnect)
before labelling, in three dimensions so that the cleaning couples space
and time. Second, global fields live on a **periodic** longitude axis:
an event crossing the antimeridian occupies both the first and last
longitude columns and must be recognised as one object, not two. A tool
that segments each time slice independently and links objects across
time afterwards – the detect-then-track paradigm of feature-tracking
codes such as TempestExtremes ([Ullrich and Zarzycki
2017](#ref-ullrich2017)) – solves a different problem; it excels for
fast-propagating, merging and splitting features (cyclones, atmospheric
rivers) but imposes ad hoc linking rules on the persistent,
quasi-stationary anomalies (droughts, heatwaves) that are naturally a
single contiguous object in space-time.

The obstacle is that at modern resolutions the cube does not fit in
memory. A global daily field at 0.25° over several decades is tens to
hundreds of gigabytes; even monthly multi-decadal cubes reach tens of
gigabytes. Holding such an array densely – and then producing the
several intermediate copies that thresholding, morphology and labelling
each imply – exceeds the RAM of the commodity hardware most researchers
actually use. The existing software landscape forces a compromise here.
In R, the language of much of the applied climate and hydrology
community, no single tool spans the whole pipeline: `terra` and `stars`
([Pebesma 2021](#ref-pebesma2021)) handle large rasters out-of-core but
as 2D layers with a time attribute, without arbitrary-3D
connected-component labelling or periodic wrap; morphology packages
(`mmand`, Clayden ([2023](#ref-clayden2023)); `EBImage`, Pau et al.
([2010](#ref-pau2010))) operate only on in-memory arrays; and the
out-of-core array backends (`ff`, `bigmemory`) are dense and
morphology-unaware. The Python ecosystem supplies the pieces –
`dask`/`xarray` ([Rocklin 2015](#ref-rocklin2015); [Hoyer and Hamman
2017](#ref-hoyer2017)) for chunked out-of-core arrays and
`scipy.ndimage` ([Virtanen et al. 2020](#ref-virtanen2020)) for
morphology and connected components – but they must be assembled by hand
into a pipeline, and, more fundamentally, they stream the *dense* domain
in chunks rather than exploiting the one property that makes the problem
easy: after thresholding, an event field is almost entirely empty.
Nothing in these stacks lets memory scale with the amount of event,
rather than with the size of the world.

Here we present **`spar`** and **`segmntr`**, an R framework that makes

## Design

The framework separates a domain-agnostic engine from a geophysical
workflow, and the split is deliberate. `spar` is a sparse, out-of-core
three-dimensional array with a complete in-array image-analysis pipeline
– indexing, thresholding, mathematical morphology and
connected-component labelling – none of which knows anything about
geography, time or physical units. `segmntr` is the thin scientific
layer that turns

`spar`, attaches real coordinates and dates, and computes per-event
physical metrics (affected area, space-time volume, severity).

**The interface between the two is the labelled-component table.**
`spar` takes a field and a threshold and returns a cube in which every
cell carries the integer id of the connected component it belongs to,
plus a table with one row per component giving its size, bounding box
and centroid *in grid coordinates*. `segmntr` consumes that table, maps
grid indices to longitude, latitude and calendar dates, weights cells by
their true area, and emits a scientific catalogue. Everything upstream
of the table is generic image analysis; everything downstream is
geophysics.

This is why connected-component labelling (`segment`) lives in `spar`,
not in `segmntr`: labelling contiguous foreground runs in a 3D binary
array is a domain-agnostic image primitive, no more geophysical than
erosion or thresholding. Keeping it in `spar` leaves the engine
self-contained – a reusable “sparse morphological image engine for large
3D arrays” – and lets `segmntr` remain purely the layer that assigns
physical meaning. A user working on a non-geophysical 3D array (a
tomography volume, a video cube) can use all of `spar` and simply not
load `segmntr`.

All of `spar`’s heavy operations are implemented in C++ (via Rcpp) and
act **in place**, by reference, on the underlying object: thresholding,
morphology and labelling mutate the cube rather than returning a copy.
On multi-gigabyte cubes, copy-on-modify semantics would be fatal, so the
R layer is a thin S4 wrapper around an external pointer to the C++
structure and the pipeline never duplicates the array (Figure 1).

### Block-sparse, out-of-core storage

The central data structure is a cube of size
$`n_x \times n_y \times n_z`$ partitioned into cubic **blocks** of side
$`b`$ (the block size), giving a block grid of
$`\lceil n_x/b \rceil \times \lceil n_y/b \rceil \times \lceil n_z/b \rceil`$.
Each block is in one of two states. A block that is entirely filled with
the *default* value – the background, `NA` by convention – stores
nothing but that single fill value; its data payload is a null pointer
and costs no memory. A block that contains at least one non-default cell
allocates a dense array of $`b^3`$ values. Memory therefore scales with
the number of *occupied* blocks, not with the domain volume:

``` math
  \text{peak storage} \;\approx\; (\text{number of non-empty blocks}) \times b^3 \times
  (\text{bytes per cell}).
```

For the fields this framework targets, that distinction is decisive. A
thresholded geophysical field is overwhelmingly background – only the
grid cells that satisfy the event criterion are retained – so after
thresholding the vast majority of blocks are empty and disappear from
the memory budget. The same cube that is intractable as a dense array
becomes small once it is a sparse mask, and it is on that sparse mask
that the morphology and segmentation run.

Values are stored as 32-bit integers, with a reserved sentinel encoding
the default/`NA` state. Continuous fields are therefore pre-scaled to
integers before storage (for example, an index in $`[-4, 4]`$ is
multiplied by 1000 to retain three decimal places); this keeps the
per-cell footprint small and the block arithmetic exact. The block size
$`b`$ is a tunable parameter: small blocks track sparse, filamentary
structure tightly but add per-block overhead, while large blocks
amortise overhead but waste memory on partially filled blocks. Its
effect is quantified in the article
[Performance](https://sbegueria.github.io/spar/articles/performance.md).

The structure is *out-of-core* in that a cube can be built, processed
and stored without ever holding the dense array in RAM.
`spar.save`/`spar.load` serialise the block-sparse representation
directly to a compact binary file (further compressible with gzip). Most
important for large inputs, `spar_stream` builds the event mask by
**streaming**: given a function that returns one slice at a time (e.g. a
NetCDF time step read as a hyperslab), it thresholds each slice as it
arrives and writes only the resulting active cells – as
run-length-encoded block writes, so only blocks that actually contain
events are allocated. At no point is more than a single dense 2D slice
in memory, so the size of cube that can be ingested is bounded by its
sparse event content, not by what fits densely; this is the path
benchmarked in the article
[Performance](https://sbegueria.github.io/spar/articles/performance.md).
(The in-core
[`spar()`](https://sbegueria.github.io/spar/reference/spar.md)
constructor, by contrast, needs the whole dense array at once and so
caps the cube at dense-RAM size.)

### Thresholding

Event extraction begins by reducing a continuous anomaly field to a
binary mask. `spar.thres` applies a threshold in place: cells passing
the criterion are set to the foreground value (1) and all others to the
background, converting the stored field into the sparse binary mask on
which every subsequent step operates. Performing the comparison inside
the C++ backend, block by block, avoids materialising the dense logical
array that the equivalent base-R expression would create, and it is the
step that *produces* the sparsity the rest of the pipeline exploits:
whole blocks that contain no passing cell collapse to the empty state
and release their memory (Figure 2).

![](figures/fig_threshold.png)

**Figure 2.** From a continuous anomaly field to a binary event mask by
thresholding (Sect. 2.3).

### Implementation

`spar`’s backend is a single C++ translation unit compiled through Rcpp;
the R layer is an S4 class (`spar`) wrapping an external pointer,
exposing construction, `[`/`[<-` indexing, the pipeline operators above,
and binary I/O. `segmntr`

## References

Clayden, Jon. 2023. *mmand: Mathematical Morphology in Any Number of
Dimensions*.

Hoyer, Stephan, and Joseph Hamman. 2017. “xarray: N-D Labeled Arrays and
Datasets in Python.” *Journal of Open Research Software* 5 (1): 10.

Pau, Gregoire, Florian Fuchs, Oleg Sklyar, Michael Boutros, and Wolfgang
Huber. 2010. “EBImage—an R Package for Image Processing with
Applications to Cellular Phenotypes.” *Bioinformatics* 26 (7): 979–81.
<https://doi.org/10.1093/bioinformatics/btq046>.

Pebesma, Edzer. 2021. *stars: Spatiotemporal Arrays, Raster and Vector
Data Cubes*.

Rocklin, Matthew. 2015. “Dask: Parallel Computation with Blocked
Algorithms and Task Scheduling.” *Proceedings of the 14th Python in
Science Conference*, 126–32.

Ullrich, Paul A., and Colin M. Zarzycki. 2017. “TempestExtremes: A
Framework for Scale-Insensitive Pointwise Feature Tracking on
Unstructured Grids.” *Geoscientific Model Development* 10 (3): 1069–90.
<https://doi.org/10.5194/gmd-10-1069-2017>.

Virtanen, Pauli, Ralf Gommers, Travis E. Oliphant, et al. 2020. “SciPy
1.0: Fundamental Algorithms for Scientific Computing in Python.” *Nature
Methods* 17 (3): 261–72. <https://doi.org/10.1038/s41592-019-0686-2>.
