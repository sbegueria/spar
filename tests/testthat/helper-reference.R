# Independent, brute-force reference implementations on dense base R arrays.
# They are deliberately simple (triple loops) so that they can be checked by eye.

# Binary erosion / dilation of a 0/1/NA array with a 0/1 structuring element.
# Conventions tested against the package:
#   * NA cells stay NA and are neutral: they are ignored as neighbours.
#   * Neighbours outside the array are ignored as well (no implicit background).
#   * erosion keeps a foreground cell only if every (valid) neighbour under the
#     element is foreground; dilation sets a cell to 1 if any neighbour is 1.
#   * along a periodic axis the neighbour index wraps around instead.
ref_morph <- function(a, gen, op, periodic = c(FALSE, FALSE, FALSE)) {
  d <- dim(a); h <- (dim(gen) - 1) / 2
  off <- which(gen == 1, arr.ind = TRUE)
  off <- sweep(off, 2, h + 1)
  out <- a
  for (i in seq_len(d[1])) for (j in seq_len(d[2])) for (k in seq_len(d[3])) {
    if (is.na(a[i, j, k])) next
    v <- integer(0)
    for (r in seq_len(nrow(off))) {
      p <- c(i, j, k) + off[r, ]
      for (ax in 1:3) if (periodic[ax]) p[ax] <- (p[ax] - 1) %% d[ax] + 1
      if (any(p < 1) || any(p > d)) next
      w <- a[p[1], p[2], p[3]]
      if (!is.na(w)) v <- c(v, w)
    }
    out[i, j, k] <- if (op == "erode") as.integer(a[i, j, k] == 1 && all(v == 1))
                    else as.integer(a[i, j, k] == 1 || any(v == 1))
  }
  out
}
ref_open  <- function(a, gen) ref_morph(ref_morph(a, gen, "erode"), gen, "dilate")
ref_close <- function(a, gen) ref_morph(ref_morph(a, gen, "dilate"), gen, "erode")

# Connected components (6-neighbour, optional periodic axes) by flood fill.
# Returns an integer array of labels (0 = background, NA kept).
ref_label <- function(a, periodic = c(FALSE, FALSE, FALSE)) {
  d <- dim(a); lab <- array(0L, d); lab[is.na(a)] <- NA
  fg <- !is.na(a) & a == 1
  nb <- rbind(c(1, 0, 0), c(-1, 0, 0), c(0, 1, 0), c(0, -1, 0), c(0, 0, 1), c(0, 0, -1))
  id <- 0L
  for (s in which(fg)) {
    if (lab[s] != 0L) next
    id <- id + 1L
    stack <- list(as.vector(arrayInd(s, d)))
    while (length(stack)) {
      p <- stack[[length(stack)]]; stack[[length(stack)]] <- NULL
      if (lab[p[1], p[2], p[3]] != 0L) next
      lab[p[1], p[2], p[3]] <- id
      for (r in 1:6) {
        q <- p + nb[r, ]
        for (ax in 1:3) if (periodic[ax]) q[ax] <- (q[ax] - 1) %% d[ax] + 1
        if (any(q < 1) || any(q > d)) next
        if (fg[q[1], q[2], q[3]] && lab[q[1], q[2], q[3]] == 0L) stack[[length(stack) + 1]] <- q
      }
    }
  }
  lab
}

# TRUE if two labelings define the same partition of the foreground.
same_partition <- function(l1, l2) {
  if (!identical(is.na(l1), is.na(l2))) return(FALSE)
  f1 <- !is.na(l1) & l1 > 0; f2 <- !is.na(l2) & l2 > 0
  if (!identical(f1, f2)) return(FALSE)
  if (!any(f1)) return(TRUE)
  tab <- table(l1[f1], l2[f1])
  all(rowSums(tab > 0) == 1) && all(colSums(tab > 0) == 1)
}

# A 3-D diamond (L1 ball) of the given radius.
diamond_r <- function(r) {
  n <- 2 * r + 1; g <- array(0L, c(n, n, n))
  for (i in 1:n) for (j in 1:n) for (k in 1:n)
    if (abs(i - r - 1) + abs(j - r - 1) + abs(k - r - 1) <= r) g[i, j, k] <- 1L
  g
}

rand_mask <- function(d, p = 0.6, na = 0, seed = 1) {
  set.seed(seed)
  a <- array(as.integer(runif(prod(d)) < p), d)
  if (na > 0) a[sample(prod(d), round(na * prod(d)))] <- NA
  a
}
