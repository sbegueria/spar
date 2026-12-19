# Save a spar object to disk

Writes the object in the backend's binary format. The resulting file can
be gzip-compressed afterwards (and gunzipped before loading) since
[`spar.load()`](https://sbegueria.github.io/spar/reference/spar.load.md)
does not yet read connections directly.

## Usage

``` r
spar.save(x, con)
```

## Arguments

- x:

  A `spar` object.

- con:

  Path to the output file.
