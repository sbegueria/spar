# Free a spar object's memory

Releases the C++ memory backing the object, leaving the external pointer
unusable. Intended to be followed by removing the R handle.

## Usage

``` r
rm.spar(x)
```

## Arguments

- x:

  A `spar` object.
