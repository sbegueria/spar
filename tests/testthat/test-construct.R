test_that("a dense integer array survives the round trip, NA included", {
  set.seed(11)
  a <- array(sample(c(NA, -5:5), 6 * 5 * 7, TRUE), c(6, 5, 7))
  for (bs in c(2, 3, 4, 8)) {
    x <- spar(a, bs = bs)
    expect_s4_class(x, "spar")
    expect_identical(dim(x), c(6L, 5L, 7L))
    expect_identical(bsize(x), as.integer(bs))
    expect_identical(x[, , ], a)
  }
})

test_that("values are stored as integers, truncated towards zero", {
  y <- spar(array(c(1.4, 1.6, -1.4, -1.6, NA, 0, 2.999, -0.5), c(2, 2, 2)))
  expect_identical(as.vector(y[, , ]), c(1L, 1L, -1L, -1L, NA, 0L, 2L, 0L))
})

test_that("an empty cube is filled with the default value", {
  expect_true(all(is.na(spar(dim = c(3, 4, 5))[, , ])))
  expect_identical(unique(as.vector(spar(dim = c(3, 4, 5), def = 0L)[, , ])), 0L)
})

test_that("vectors need dim, and a 3-D dim is required", {
  expect_identical(spar(1:8, c(2, 2, 2))[, , ], array(1:8, c(2, 2, 2)))
  expect_error(spar(1:8), "dim")
  expect_error(spar(), "data or dim")
  expect_error(spar(dim = c(2, 2)), "3-valued")
})

test_that("coercion helpers agree with the constructor", {
  a <- array(1:24, c(2, 3, 4))
  expect_identical(as(a, "spar")[, , ], a)
  expect_identical(as.spar.integer(as.vector(a), dim(a))[, , ], a)
})

test_that("extraction matches base R indexing", {
  set.seed(12)
  a <- array(sample(c(NA, 0:9), 6 * 5 * 7, TRUE), c(6, 5, 7))
  x <- spar(a)
  expect_identical(x[6, 5, 7], a[6, 5, 7])                          # point
  expect_identical(x[2:4, 1:3, 5:7], a[2:4, 1:3, 5:7])              # contiguous block
  expect_identical(x[c(1, 3, 6), c(2, 5), c(1, 7)],
                   a[c(1, 3, 6), c(2, 5), c(1, 7), drop = FALSE])   # arbitrary sets
  expect_identical(x[-1, , ], a[-1, , ])                            # negative
  expect_identical(x[c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE), , ], a[c(1, 3, 5), , ])
  expect_identical(x[, , 3], a[, , 3, drop = FALSE])                # dimensions are not dropped
  expect_error(x[7, 1, 1], "out of bounds")
  expect_identical(dim(head(x)), c(5L, 5L, 5L))
})

test_that("extraction as a spar object keeps the values", {
  set.seed(13)
  a <- array(sample(c(NA, 0:9), 6 * 5 * 7, TRUE), c(6, 5, 7))
  x <- spar(a)
  expect_identical(x[, , , as.spar = TRUE][, , ], a)
  expect_identical(x[2:5, 2:4, 1:6, as.spar = TRUE][, , ], a[2:5, 2:4, 1:6])
  expect_identical(x[c(1, 4), c(2, 5), , as.spar = TRUE][, , ], a[c(1, 4), c(2, 5), , drop = FALSE])
  expect_identical(spar.duplicate(x)[, , ], a)
})

test_that("replacement writes in place and matches base R", {
  set.seed(14)
  a <- array(sample(c(NA, 0:9), 6 * 5 * 7, TRUE), c(6, 5, 7))
  x <- spar(a); b <- a
  x[2, 3, 4] <- 99L;                    b[2, 3, 4] <- 99L
  expect_identical(x[, , ], b)
  x[1:2, 1:2, 1:2] <- 1:8;              b[1:2, 1:2, 1:2] <- 1:8
  expect_identical(x[, , ], b)
  x[c(1, 3), c(2, 5), 7] <- 11:14;      b[c(1, 3), c(2, 5), 7] <- 11:14
  expect_identical(x[, , ], b)
  x[1, 1, 1] <- NA;                     b[1, 1, 1] <- NA
  expect_identical(x[, , ], b)
  expect_error(x[1:2, 1, 1] <- 1:3, "dimensions")
})

test_that("a duplicate is independent of the original", {
  a <- array(1:27, c(3, 3, 3))
  x <- spar(a); y <- spar.duplicate(x)
  y[1, 1, 1] <- 100L
  expect_identical(x[1, 1, 1], 1L)
  expect_identical(y[1, 1, 1], 100L)
})

test_that("save and load round-trip the object", {
  set.seed(15)
  a <- array(sample(c(NA, -3:3), 7 * 6 * 5, TRUE), c(7, 6, 5))
  x <- spar(a, bs = 2)
  f <- tempfile(fileext = ".spar"); on.exit(unlink(f))
  spar.save(x, f)
  y <- spar.load(f)
  expect_identical(y[, , ], a)
  expect_identical(bsize(y), 2L)
  expect_error(spar.load(tempfile()), "does not exist")
})

test_that("redim, reset and rm.spar behave as documented", {
  set.seed(16)
  a <- array(sample(0:9, 6 * 5 * 7, TRUE), c(6, 5, 7))
  x <- spar(a); redim(x, c(8, 5, 7))
  expect_identical(dim(x), c(8L, 5L, 7L))
  expect_identical(x[1:6, , ], a)
  expect_true(all(is.na(x[7:8, , ])))
  x <- spar(a); redim(x, c(4, 4, 4))
  expect_identical(x[, , ], a[1:4, 1:4, 1:4])
  x <- spar(a); reset(x)
  expect_true(all(is.na(x[, , ])))
  x <- spar(a); rm.spar(x)
  expect_error(dim(x), "not valid")
})

test_that("block-size optimisation keeps the data", {
  set.seed(17)
  a <- array(sample(c(NA, 0:3), 8 * 8 * 8, TRUE, prob = c(0.8, rep(0.05, 4))), c(8, 8, 8))
  x <- spar(a, bs = 2)
  o <- optimize_bs(x)
  expect_identical(o[, , ], a)
})

test_that("size reports a positive footprint and sparse storage is smaller", {
  empty <- spar(dim = c(64, 64, 64))
  full  <- spar(array(1:(64^3), c(64, 64, 64)))
  e <- as.numeric(size(empty, "B", FALSE)); f <- as.numeric(size(full, "B", FALSE))
  expect_gt(e, 0)
  expect_gt(f, 10 * e)
  expect_match(size(empty, "KB"), "KB$")
  expect_output(summary(empty), "Dimensions: 64,64,64")
})
