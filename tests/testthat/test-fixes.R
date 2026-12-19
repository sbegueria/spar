# Regression tests for the defects fixed in 0.2.0 (see NEWS.md). Each of these
# failed before the fix.

test_that("sbind appends along each dimension", {
  set.seed(31)
  a <- array(sample(0:9, 4 * 3 * 2, TRUE), c(4, 3, 2))
  b3 <- array(sample(0:9, 4 * 3 * 3, TRUE), c(4, 3, 3))
  x <- spar(a); sbind(x, b3)
  expect_identical(dim(x), c(4L, 3L, 5L))
  expect_identical(x[, , 1:2], a); expect_identical(x[, , 3:5], b3)
  b1 <- array(sample(0:9, 2 * 3 * 2, TRUE), c(2, 3, 2))
  x <- spar(a); sbind(x, b1, along = 1)
  expect_identical(x[1:4, , ], a); expect_identical(x[5:6, , ], b1)
  b2 <- array(c(NA, 1:7), c(4, 1, 2))
  x <- spar(a); sbind(x, spar(b2), along = 2)
  expect_identical(x[, 1:3, ], a); expect_identical(x[, 4, ], b2)
  expect_error(sbind(spar(a), array(0L, c(3, 3, 1))), "do not coincide")
})

test_that("seqRead returns the values in linear order, 1-based", {
  set.seed(32)
  a <- array(sample(c(NA, 0:9), 5 * 4 * 3, TRUE), c(5, 4, 3))
  x <- spar(a)
  expect_identical(seqRead(x, 1, length(a)), as.vector(a))
  expect_identical(seqRead(x, 1, 1), a[1])
  expect_identical(seqRead(x, 7, 23), as.vector(a)[7:23])
  expect_identical(seqRead(x, length(a), length(a)), a[length(a)])
  expect_error(seqRead(x, 0, 3), "out of object bounds")
  expect_error(seqRead(x, 1, length(a) + 1), "out of object bounds")
})

test_that("extraction as a spar object works for any index set", {
  set.seed(33)
  a <- array(sample(c(NA, 0:9), 6 * 5 * 7, TRUE), c(6, 5, 7))
  x <- spar(a)
  expect_identical(x[, , c(1, 3, 6), as.spar = TRUE][, , ], a[, , c(1, 3, 6)])
  expect_identical(x[c(2, 5), , c(2, 7), as.spar = TRUE][, , ], a[c(2, 5), , c(2, 7)])
  expect_identical(x[c(1, 6), c(1, 3, 5), c(4, 5, 7), as.spar = TRUE][, , ], a[c(1, 6), c(1, 3, 5), c(4, 5, 7)])
  expect_identical(dim(x[, , c(1, 7), as.spar = TRUE]), c(6L, 5L, 2L))
})

test_that("a matrix without dim is taken as a single slice", {
  m <- matrix(c(1L, NA, 3L, 4L, 5L, 6L), 2, 3)
  x <- spar(m)
  expect_identical(dim(x), c(2L, 3L, 1L))
  expect_identical(x[, , ], array(m, c(2, 3, 1)))
  expect_error(spar(array(1L, c(2, 2, 2, 2))), "matrix or a 3-dimensions array")
})

test_that("optimize_bs leaves its argument valid and unchanged", {
  set.seed(34)
  a <- array(sample(c(NA, 0:3), 8 * 8 * 8, TRUE, prob = c(0.8, rep(0.05, 4))), c(8, 8, 8))
  x <- spar(a, bs = 2)
  o <- optimize_bs(x)
  expect_identical(o[, , ], a)
  expect_identical(x[, , ], a)
  expect_identical(bsize(x), 2L)
  o[1, 1, 1] <- 99L
  expect_identical(x[1, 1, 1], a[1, 1, 1])
})

test_that("spar.thres flags the upper tail when lower = FALSE", {
  set.seed(35)
  v <- array(round(rnorm(9 * 8 * 7) * 1000), c(9, 8, 7))
  v[sample(length(v), 60)] <- NA
  x <- spar(v); spar.thres(x, 500, lower = FALSE)
  expect_identical(x[, , ], array(as.integer(v >= 500), dim(v)))
  x <- spar(v); spar.thres(x, -500, lower = TRUE)
  expect_identical(x[, , ], array(as.integer(v <= -500), dim(v)))
  x <- spar(v); y <- spar(v); spar.thres(x, -500); spar.thres(y, -500, lower = TRUE)
  expect_identical(x[, , ], y[, , ])                       # the default is the lower tail
  expect_error(spar.thres(spar(v), 0, lower = NA), "TRUE or FALSE")
})

test_that("spar_stream keeps missing cells and agrees with the in-core path", {
  set.seed(36)
  v <- array(round(rnorm(12 * 10 * 9) * 1000), c(12, 10, 9))
  v[sample(length(v), 250)] <- NA; v[1:4, 1:3, ] <- NA      # scattered and blocky missing cells
  g <- diamond_r(1)
  for (lw in c(TRUE, FALSE)) {
    thr <- if (lw) -300 else 300
    core <- spar(v); spar.thres(core, thr, lower = lw)
    st <- spar_stream(dim(v), function(z) v[, , z], thr = thr, lower = lw)
    expect_identical(st[, , ], core[, , ])                 # 1, 0 and NA in the same cells
    open(core, g); close(core, g); open(st, g); close(st, g)
    expect_identical(st[, , ], core[, , ])                 # same morphology next to missing cells
    a <- segment(core); b <- segment(st)
    expect_identical(a, b)
    expect_identical(st[, , ], core[, , ])
  }
})

test_that("zero and missing subscripts are errors", {
  x <- spar(array(1:24, c(4, 3, 2)))
  expect_error(x[0, 1, 1], "non-zero")
  expect_error(x[1, 0, 1], "non-zero")
  expect_error(x[1, 1, 0], "non-zero")
  expect_error(x[c(0, 1), , ], "non-zero")
  expect_error(x[NA_integer_, 1, 1], "non-zero")
  expect_identical(as.vector(x[-1, 1, 1]), 2:4)            # negative subscripts still drop
})

test_that("spar.duplicate reproduces missing cells", {
  a <- array(c(NA, 1L, 0L, NA, 5L, NA, NA, 2L), c(2, 2, 2))
  expect_identical(spar.duplicate(spar(a))[, , ], a)
  e <- spar(dim = c(3, 3, 3))
  expect_true(all(is.na(spar.duplicate(e)[, , ])))
})

test_that("periodic() sets and reads the periodic dimensions", {
  x <- spar(array(0L, c(4, 4, 4)))
  expect_identical(periodic(x), c(FALSE, FALSE, FALSE))
  periodic(x, c(TRUE, FALSE, TRUE))
  expect_identical(periodic(x), c(TRUE, FALSE, TRUE))
  expect_identical(periodic(spar.duplicate(x)), c(TRUE, FALSE, TRUE))
  expect_error(periodic(x, c(TRUE, FALSE)), "length 3")
})

test_that("morphology is not periodic unless it is asked for", {
  a <- rand_mask(c(7, 6, 5), p = 0.6, na = 0.1, seed = 37)
  for (g in list(diamond_r(1), diamond_r(2))) for (op in c("erode", "dilate")) {
    x <- spar(a); if (op == "erode") erode(x, g) else dilate(x, g)
    expect_identical(x[, , ], ref_morph(a, g, op))
  }
})

test_that("morphology wraps around the dimensions declared periodic", {
  for (per in list(c(TRUE, FALSE, FALSE), c(FALSE, TRUE, FALSE), c(FALSE, FALSE, TRUE), c(TRUE, TRUE, TRUE))) {
    for (sd in 38:39) {
      a <- rand_mask(c(8, 7, 6), p = 0.6, na = 0.1, seed = sd)
      for (g in list(diamond_r(1), diamond_r(2))) {
        for (op in c("erode", "dilate")) {
          x <- spar(a); periodic(x, per)
          if (op == "erode") erode(x, g) else dilate(x, g)
          expect_identical(x[, , ], ref_morph(a, g, op, periodic = per))
        }
        x <- spar(a); periodic(x, per); open(x, g); close(x, g)
        r <- ref_morph(ref_morph(a, g, "erode", per), g, "dilate", per)
        r <- ref_morph(ref_morph(r, g, "dilate", per), g, "erode", per)
        expect_identical(x[, , ], r)
      }
    }
  }
})

test_that("segment uses the periodicity stored on the object by default", {
  a <- array(0L, c(6, 3, 2)); a[1, 2, 1] <- 1L; a[6, 2, 1] <- 1L
  x <- spar(a); expect_identical(nrow(segment(x)), 2L)
  x <- spar(a); periodic(x, c(TRUE, FALSE, FALSE)); expect_identical(nrow(segment(x)), 1L)
  x <- spar(a); periodic(x, c(TRUE, FALSE, FALSE))
  expect_identical(nrow(segment(x, is.periodic = c(FALSE, FALSE, FALSE))), 2L)
})
