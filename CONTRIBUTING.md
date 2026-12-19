# Contributing to spar

Bug reports and suggestions are welcome as GitHub issues at
<https://github.com/sbegueria/spar/issues>. Please include a small
reproducible example (a few lines that build a small array and show the
problem) and the output of
[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html).

Pull requests are welcome for bug fixes and documentation. For a change
in behaviour or a new feature, please open an issue first to discuss it.

- Add a test in `tests/testthat/` for any change in behaviour. The
  existing tests compare the compiled operators with simple reference
  implementations in `tests/testthat/helper-reference.R`.
- Documentation is written with roxygen2 (markdown) in `R/spar.R`. Run
  `roxygen2::roxygenise()` after editing it.
- After changing the exported C++ functions, run
  [`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html).
- Check the package with `R CMD check` before submitting.

By contributing you agree that your contribution is licensed under
GPL-3.
