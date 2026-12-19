test_that("spar.thres flags values at or below the threshold and keeps NA", {
  set.seed(21)
  v <- array(round(rnorm(9 * 8 * 7) * 1000), c(9, 8, 7))
  v[sample(length(v), 60)] <- NA
  x <- spar(v); spar.thres(x, -500)
  expect_identical(x[, , ], array(as.integer(v <= -500), dim(v)))
})

test_that("a value equal to the threshold is flagged", {
  z <- spar(array(c(-1L, 0L, 1L, NA, 0L, 2L, -3L, 0L), c(2, 2, 2)))
  spar.thres(z, 0)
  expect_identical(as.vector(z[, , ]), c(1L, 1L, 0L, NA, 1L, 0L, 1L, 1L))
})

test_that("spar_stream builds the same foreground as the in-core path", {
  set.seed(22)
  v <- array(round(rnorm(8 * 7 * 6) * 1000), c(8, 7, 6))
  v[sample(length(v), 20)] <- NA
  s <- spar_stream(dim(v), function(z) v[, , z], thr = -500)
  expect_identical(s[, , ], array(as.integer(v <= -500), dim(v)))      # NA where v is NA
  up <- spar_stream(dim(v), function(z) v[, , z], thr = 500, lower = FALSE)
  expect_identical(up[, , ], array(as.integer(v >= 500), dim(v)))
  expect_error(spar_stream(c(8, 7), function(z) v[, , z], thr = 0), "length-3")
  expect_error(spar_stream(dim(v), function(z) v[1:2, , z], thr = 0), "must return")
})
