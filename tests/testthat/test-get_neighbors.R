test_that("get_neighbors does not wrap around the image edges", {
  dimg = c(3, 3, 3)
  img = array(1, dim = dimg)
  res = get_neighbors(img, nvoxels = 1, rep.value = 0)
  expect_equal(dim(res$neighbors), c(prod(dimg), 27))
  # a corner voxel only has 2 x 2 x 2 voxels within the image
  corners = c(1, prod(dimg))
  n_inside = rowSums(res$neighbors[corners, ] != 0)
  expect_equal(n_inside, c(8, 8))
  # the center voxel has all of its neighbors in the image
  expect_equal(sum(res$neighbors[14, ] != 0), 27)
})

test_that("local_moment returns one image per moment", {
  img = array(stats::rnorm(5^3), dim = c(5, 5, 5))
  res = local_moment(img, nvoxels = 1, moment = 1:2,
                     center = c(FALSE, TRUE))
  expect_length(res, 2)
  expect_equal(dim(res[[1]]), c(5, 5, 5))
})

test_that("get_neighbors matches a direct neighborhood mean (asymmetric)", {
  set.seed(20261207)
  d = c(3, 4, 5)
  img = array(stats::rnorm(prod(d)), dim = d)
  res = get_neighbors(img, nvoxels = 1, rep.value = NA)
  mn = rowMeans(res$neighbors, na.rm = TRUE)
  direct = vapply(seq(prod(d)), function(k) {
    ij = arrayInd(k, d)
    r = lapply(1:3, function(j) max(1, ij[j] - 1):min(d[j], ij[j] + 1))
    mean(img[r[[1]], r[[2]], r[[3]]])
  }, numeric(1))
  expect_equal(mn, direct)
})
