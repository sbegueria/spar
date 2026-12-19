# Performance and design notes

> This article is adapted from the manuscript that describes `spar` and
> `segmntr`. The text is the authors’; only the format and the
> cross-references were changed.

> The timings and memory figures below are those reported in the
> manuscript, for the machine and the package version described in the
> section Design. They have not been rerun for version 0.2.0.

Three results carry the framework’s claim: **peak memory tracks the
sparse event content, not the size of the domain**; **streaming
ingestion segments cubes that do not fit densely in the machine’s RAM at
all**; and this costs only a modest amount of extra compute time, not
memory. We show them on synthetic fields with controlled sparsity,
benchmarked against the standard dense-R baseline.

## Design

The synthetic field is a sum of anisotropic 3D Gaussian “blobs” placed
by a seeded random generator; thresholding it yields spatially clustered
space-time events, as in real data (rather than white-noise speckle).
Sparsity is swept by varying the number of blobs, and the achieved
active-cell fraction is measured, not prescribed. The same field drives
three implementations of the identical pipeline – threshold →
morphological opening and closing with a $`3\times3\times3`$ diamond →
6-connectivity 3D segmentation: (i) **dense**, a full R array with
`mmand` (the standard in-memory R tool for morphology and connected
components); (ii) **spar (in-core)**, built from the dense field then
thresholded, mirroring the analysis driver; and (iii) **spar
(streaming)**, ingested slice-by-slice via `spar_stream` so the dense
cube is never held. Because `spar`’s data live in C-managed memory
invisible to R’s accounting, peak resident memory is measured at the
operating-system level (`/usr/bin/time -l`), each case in a fresh
process. All runs are on an Apple M3 Max laptop (64 GB RAM, macOS). As a
correctness control, the three implementations return **identical event
counts in every case** – `spar`’s C++ flood-fill, the streaming build,
and `mmand`’s labelling agree cell-for-cell.

## Memory tracks event content, not domain size

On a global-scale cube of $`720\times360\times480 \approx 124`$ million
cells, the working set of the block-sparse representation scales with
the active-cell fraction while the dense array is fixed at the domain
size (Figure 1). Across event fractions from 0.6% to 56%, the `spar`
working set (`sparMemory`) grows from 8 MB to 146 MB; the dense array is
a flat 949 MB regardless. In peak process memory the gap is an order of
magnitude: the dense pipeline peaks at 6.9–11.7 GB (rising as denser
masks force larger morphology copies), the in-core `spar` path at
3.8–5.1 GB, and the streaming path at just **0.33–1.0 GB** (Table 1).

![](figures/E1_memory_vs_sparsity.png)

**Figure 1.** Peak resident memory versus active-cell fraction on a
fixed $`720\times360\times480`$ (\$\$124 M-cell) domain, for the dense
(`mmand`), spar in-core, and spar streaming pipelines.

**Table 1.** Peak resident memory (GB) on 124 M cells, by active-cell
fraction.

| Active fraction | Dense (`mmand`) | spar (in-core) | spar (streaming) |
|-----------------|-----------------|----------------|------------------|
| 0.6%            | 6.9             | 3.8            | 0.33             |
| 2.3%            | 7.0             | 4.2            | 0.66             |
| 7.2%            | 7.0             | 4.9            | 0.79             |
| 25%             | 9.4             | 4.4            | 1.00             |
| 56%             | 11.7            | 5.1            | 0.97             |

## Streaming ingestion segments cubes larger than dense RAM

Growing the domain at fixed sparsity exposes the decisive difference
(Figure 2). As the cube grows from 31 to 249 million cells, dense peak
memory rises roughly linearly, from 4.2 GB to **17.0 GB**; the in-core
spar path, holding a single dense copy at build with no copy-on-modify
duplication, rises from 1.5 to 8.7 GB; but the streaming path stays
**flat at 0.6–1.0 GB** throughout, because it never materialises the
dense cube. At 249 million cells streaming uses 1.0 GB against dense’s
17.0 GB – a **16.8$`\times`$ reduction** – while returning the identical
52 events. The practical consequence is machine-relative: on a commodity
8 GB laptop the dense pipeline is already infeasible beyond
\$$`100 million cells and the in-core build beyond`$\$250 million,
whereas the streaming path segments a quarter-billion-cell cube in about
a gigabyte, and its ceiling is set by the sparse event content rather
than by what fits densely.

![](figures/E2_memory_vs_domain.png)

**Figure 2.** Peak resident memory versus domain size at fixed sparsity,
for the dense, spar in-core, and spar streaming pipelines. Streaming
stays flat as the domain grows past dense-RAM capacity.

## The cost is compute time, not memory

`spar` buys this memory efficiency with compute time, not accuracy
(Figure 3). On the 124 M-cell case, morphology (opening + closing) takes
82 s on the sparse representation against 28 s for `mmand` on the dense
array, and segmentation 8.9 s against 11.9 s; the streaming and in-core
spar paths are identical in compute, and streaming’s fused
read-and-threshold ingestion adds negligible overhead. In other words,
`spar`’s block-sparse morphology is roughly three times slower than a
tuned dense routine – an acceptable price, because on the cubes this
framework targets memory, not time, is the binding constraint: the dense
routine is faster only on cubes small enough to fit, and cannot run at
all on the ones that do not. These timings are moreover single-threaded,
and the gap is not fundamental: thresholding and morphology act on the
blocks independently (morphology needs only a one-cell halo from
neighbouring blocks), so both are amenable to shared-memory parallelism,
which the design invites (the section on limits and extensions) and
which would recover much of the difference. Segmentation is the one
stage that resists this (the section on limits and extensions), but it
is also the smaller cost here – 9 s against 82 s for morphology – so the
part that cannot be parallelised is minor.

![](figures/E3_runtime_breakdown.png)

**Figure 3.** Wall-clock time by pipeline stage (threshold / open /
close / segment) for the dense and spar pipelines on the 124 M-cell
case.

## Block size

The block size `bs` trades two competing costs, and both are minimised
at a small value (Figure 4). On the 124 M-cell case the working set is
lowest at `bs = 4` (82 MB) and rises in both directions: small blocks
(`bs = 2`) pay a heavy per-block bookkeeping overhead – 15 million block
records inflate the footprint to 198 MB – while large blocks (`bs = 16`)
waste memory on partially filled blocks (270 MB). Compute time follows
the same U-shape but more steeply at the top: opening + closing +
segmentation take 34 s at `bs = 4` but 605 s at `bs = 16`, as per-block
work grows with $`b^3`$. A block side of 4–8 cells is a good default at
this resolution; the very large blocks that a dense intuition might
favour are the worst choice on both axes.

![](figures/E4_blocksize.png)

**Figure 4.** Peak working set and wall-clock time versus block size
`bs` on the 124 M-cell case, showing the memory–time trade-off and the
optimum at `bs = 4--8`.

## Limits and extensions

The approach has clear limits. It is single-node and, at present,
single-threaded, and its orchestration is R-bound; its block-sparse
morphology is several times slower than a tuned dense routine, trading
compute time for memory – a worthwhile trade only when memory is the
binding constraint, as it is on large cubes. Values are stored as scaled
integers. And while segmentation is fully out-of-core, computing
physical metrics still reads the source field per event, so a streaming
metrics path would close the last gap to end-to-end out-of-core
processing.

The most immediate extension is parallelism, and here the data structure
points the way. Because the cube lives in the C memory of a single
process, the block-parallel stages – thresholding and morphology, where
blocks are independent up to a one-cell halo – map naturally onto
shared-memory threads (OpenMP). This is a better fit than R’s own
`parallel` back-ends, which distribute work across separate processes
that cannot share the C-backed object without copying it: the same
design choice that avoids copy-on-modify within a process also makes
thread-level, rather than process-level, parallelism the appropriate
route. Segmentation is the exception, and instructively so.
Connected-component labelling is a global problem with forward
dependencies: a cell’s event membership cannot be decided from its
neighbourhood, because two regions disconnected so far may yet prove to
be one via a path not yet traversed – a conflict discovered only after
the fact, forcing a merge-and-relabel pass. The periodic longitude
sharpens this: because connectivity wraps across the antimeridian, no
partition of the cube is guaranteed to respect events – in the limit a
single event spans the entire horizontal extent, and the whole
three-dimensional domain can belong to one component – so any tiling
must pay for a global merge. The other stages carry no such dependency:
thresholding is per-cell, morphology is block-local up to a one-cell
halo, and metrics are per-event once the catalogue exists.
Single-threadedness is therefore a scoping choice concentrated on the
one stage that genuinely resists partitioning, not a property of the
framework, and it is orthogonal to the memory result on which the paper
rests. Beyond parallelism, natural extensions include tracking events as
they move and merge through time, hierarchies of nested thresholds, and
additional block-wise reducers. The immediate contribution is a
practical one: event catalogues that previously required a high-memory
workstation, or were simply infeasible, can now be built on a laptop.
