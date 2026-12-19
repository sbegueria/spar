# The spar S4 class

An S4 class that wraps an `externalptr` to a block-sparse 3D array held
by the C++ backend. Objects are normally created with the
[`spar()`](https://sbegueria.github.io/spar/reference/spar.md)
constructor rather than with `new()` directly.

## Slots

- `.xData`:

  External pointer to the underlying C++ spar object.
