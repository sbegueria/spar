test_that("the default structuring element is the 7-cell diamond", {
  expect_identical(dim(diamond), c(3L, 3L, 3L))
  expect_equal(sum(diamond), 7)
  expect_equal(unname(diamond), unname(array(as.numeric(diamond_r(1)), c(3, 3, 3))))
  expect_equal(sum(diamond_r(2)), 25)
})

test_that("erosion and dilation match the brute-force reference", {
  cases <- list(list(d = c(9, 8, 7),  bs = 4, na = 0),
                list(d = c(12, 10, 9), bs = 2, na = 0),
                list(d = c(6, 6, 6),  bs = 4, na = 0),
                list(d = c(13, 11, 5), bs = 3, na = 0),
                list(d = c(8, 8, 8),  bs = 8, na = 0))
  for (i in seq_along(cases)) {
    cs <- cases[[i]]
    for (p in c(0.6, 0.9)) {
      a <- rand_mask(cs$d, p = p, na = cs$na, seed = 100 + i)
      for (gen in list(diamond, diamond_r(2))) for (op in c("erode", "dilate")) {
        x <- spar(a, bs = cs$bs)
        if (op == "erode") erode(x, gen) else dilate(x, gen)
        expect_identical(x[, , ], ref_morph(a, gen, op),
                         info = sprintf("case %d p %.1f %s size %d", i, p, op, dim(gen)[1]))
      }
    }
  }
})

test_that("missing cells are neutral in erosion and dilation", {
  for (i in 1:4) {
    d <- list(c(9, 8, 7), c(12, 10, 9), c(10, 9, 8), c(7, 13, 6))[[i]]
    a <- rand_mask(d, p = 0.85, na = 0.2, seed = 200 + i)
    for (gen in list(diamond, diamond_r(2))) for (op in c("erode", "dilate")) {
      x <- spar(a, bs = c(4, 2, 3, 4)[i])
      if (op == "erode") erode(x, gen) else dilate(x, gen)
      got <- x[, , ]
      expect_identical(is.na(got), is.na(a))                  # NA stays NA
      expect_identical(got, ref_morph(a, gen, op), info = paste(i, op, dim(gen)[1]))
    }
  }
  # a foreground cell whose only non-foreground neighbours are NA is not eroded
  a <- array(1L, c(5, 5, 5)); a[3, 3, 2] <- NA; a[1, 1, 1] <- NA
  x <- spar(a); erode(x)
  expect_identical(x[, , ], a)
  # the same cells as background (0) do erode their neighbours
  b <- a; b[is.na(b)] <- 0L
  x <- spar(b); erode(x)
  expect_identical(x[3, 3, 3], 0L)
  expect_identical(x[, , ], ref_morph(b, diamond, "erode"))
})

test_that("the array border does not erode the foreground", {
  a <- array(1L, c(6, 5, 4))
  x <- spar(a); erode(x, diamond_r(2))
  expect_identical(x[, , ], a)
})

test_that("opening and closing are the compositions of erosion and dilation", {
  for (i in 1:3) {
    a <- rand_mask(c(11, 10, 9), p = c(0.55, 0.75, 0.9)[i], na = c(0, 0.1, 0.2)[i], seed = 300 + i)
    for (gen in list(diamond, diamond_r(2))) {
      x <- spar(a); open(x, gen)
      expect_identical(x[, , ], ref_open(a, gen))
      x <- spar(a); close(x, gen)
      expect_identical(x[, , ], ref_close(a, gen))
    }
  }
})

test_that("opening is anti-extensive and idempotent, closing is extensive", {
  a <- rand_mask(c(12, 11, 10), p = 0.8, seed = 401)
  x <- spar(a); open(x); o1 <- x[, , ]
  expect_true(all(o1 <= a))
  open(x)
  expect_identical(x[, , ], o1)
  y <- spar(a); close(y)
  expect_true(all(y[, , ] >= a))
})

test_that("edge cases: empty, single cell and full cubes", {
  z <- array(0L, c(6, 6, 6))
  x <- spar(z); erode(x); expect_identical(x[, , ], z)
  x <- spar(z); dilate(x); expect_identical(x[, , ], z)
  one <- z; one[3, 3, 3] <- 1L
  x <- spar(one); erode(x); expect_identical(x[, , ], z)             # a single cell is removed
  x <- spar(one); dilate(x)
  expect_equal(sum(x[, , ]), 7)                                      # and dilated into the diamond
  expect_identical(x[, , ], ref_morph(one, diamond, "dilate"))
  corner <- z; corner[1, 1, 1] <- 1L
  x <- spar(corner); dilate(x)
  expect_equal(sum(x[, , ]), 4)                                      # clipped at the corner
  x <- spar(one); open(x); expect_identical(x[, , ], z)
})

test_that("the structuring element is validated", {
  x <- spar(array(1L, c(4, 4, 4)))
  expect_error(erode(x, array(1, c(2, 3, 3))), "odd dimensions")
  expect_error(dilate(x, array(2, c(3, 3, 3))), "ones and zeros")
  expect_error(erode(x, matrix(1, 3, 3)), "3 dimensions")
  expect_error(open(x, 1), "array")
})
