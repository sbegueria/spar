test_that("labelling matches a flood-fill reference (6 neighbours)", {
  for (i in 1:5) {
    d <- list(c(9, 8, 7), c(12, 10, 6), c(6, 6, 6), c(15, 4, 5), c(8, 9, 10))[[i]]
    a <- rand_mask(d, p = c(0.2, 0.3, 0.45, 0.25, 0.35)[i], seed = 500 + i)
    x <- spar(a, bs = c(4, 2, 3, 4, 8)[i])
    s <- segment(x)
    lab <- x[, , ]; ref <- ref_label(a)
    expect_true(same_partition(lab, ref), info = paste("case", i))
    expect_equal(nrow(s), max(ref))
    expect_setequal(s$id, seq_len(max(ref)))
  }
})

test_that("the event table reports size, bounding box and centroid", {
  a <- rand_mask(c(10, 9, 8), p = 0.3, seed = 601)
  x <- spar(a); s <- segment(x); lab <- x[, , ]
  expect_named(s, c("id", "size", "x_min", "y_min", "z_min", "x_max", "y_max", "z_max",
                    "x_centroid", "y_centroid", "z_centroid"))
  for (r in seq_len(nrow(s))) {
    w <- which(lab == s$id[r], arr.ind = TRUE)
    expect_equal(s$size[r], nrow(w))
    expect_equal(unlist(s[r, c("x_min", "y_min", "z_min")], use.names = FALSE), unname(apply(w, 2, min)))
    expect_equal(unlist(s[r, c("x_max", "y_max", "z_max")], use.names = FALSE), unname(apply(w, 2, max)))
    # centroid: mean cell index, truncated to a whole cell (1-based)
    expect_equal(unlist(s[r, c("x_centroid", "y_centroid", "z_centroid")], use.names = FALSE),
                 unname(floor(colMeans(w - 1)) + 1))
  }
})

test_that("diagonal neighbours are separate events, face neighbours are joined", {
  b <- array(0L, c(5, 5, 3))
  b[1, 1, 1] <- 1L; b[2, 2, 1] <- 1L                   # diagonal: two events
  b[4, 4, 1] <- 1L; b[4, 5, 1] <- 1L; b[4, 4, 2] <- 1L # joined in space and in time
  b[5, 5, 3] <- 1L                                     # diagonal in time: separate
  x <- spar(b); s <- segment(x)
  expect_equal(nrow(s), 4)
  expect_equal(sort(s$size), c(1, 1, 1, 3))
})

test_that("periodic axes join events across the border", {
  b <- array(0L, c(4, 4, 4))
  b[1, 1, 1] <- 1L; b[4, 1, 1] <- 1L; b[1, 4, 1] <- 1L; b[1, 1, 4] <- 1L
  n <- function(p) { x <- spar(b); nrow(segment(x, p)) }
  expect_equal(n(c(FALSE, FALSE, FALSE)), 4)
  expect_equal(n(c(TRUE, FALSE, FALSE)), 3)
  expect_equal(n(c(FALSE, TRUE, FALSE)), 3)
  expect_equal(n(c(FALSE, FALSE, TRUE)), 3)
  expect_equal(n(c(TRUE, TRUE, TRUE)), 1)
  a <- rand_mask(c(8, 7, 6), p = 0.3, seed = 701)
  x <- spar(a); invisible(segment(x, c(TRUE, FALSE, FALSE)))
  expect_true(same_partition(x[, , ], ref_label(a, c(TRUE, FALSE, FALSE))))
})

test_that("missing cells are kept and never belong to an event", {
  a <- rand_mask(c(9, 8, 7), p = 0.4, na = 0.15, seed = 801)
  x <- spar(a); s <- segment(x); lab <- x[, , ]
  expect_identical(is.na(lab), is.na(a))
  expect_true(same_partition(lab, ref_label(a)))
  expect_equal(sum(s$size), sum(a == 1, na.rm = TRUE))
})

test_that("edge cases: no event, one cell, one event filling the cube", {
  x <- spar(array(0L, c(4, 4, 4))); s <- segment(x)
  expect_equal(nrow(s), 0)
  expect_equal(ncol(s), 11)
  one <- array(0L, c(4, 4, 4)); one[4, 4, 4] <- 1L
  x <- spar(one); s <- segment(x)
  expect_equal(nrow(s), 1)
  expect_equal(unlist(s[1, ], use.names = FALSE), c(1, 1, 4, 4, 4, 4, 4, 4, 4, 4, 4))
  x <- spar(array(1L, c(5, 4, 3))); s <- segment(x)
  expect_equal(nrow(s), 1)
  expect_equal(s$size, 60)
})

test_that("the full pipeline agrees with the dense reference", {
  set.seed(901)
  v <- array(round(rnorm(14 * 12 * 10) * 1000), c(14, 12, 10))
  v[sample(length(v), 150)] <- NA
  m <- array(as.integer(v <= 300), dim(v))
  x <- spar(v); spar.thres(x, 300); open(x); close(x); s <- segment(x)
  ref <- ref_close(ref_open(m, diamond), diamond)
  lab <- x[, , ]
  expect_identical(!is.na(lab) & lab > 0, !is.na(ref) & ref == 1)
  expect_true(same_partition(lab, ref_label(ref)))
  expect_equal(nrow(s), max(ref_label(ref), na.rm = TRUE))
})
