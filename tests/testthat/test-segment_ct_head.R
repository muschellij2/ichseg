test_that("segment_ct_head returns the masked head image", {
  img = ct_template("image")
  # add an object that is not connected to the head
  img[1:5, 1:5, 1:5] = 500
  head_img = segment_ct_head(img)
  expect_s4_class(head_img, "nifti")
  expect_equal(dim(head_img), dim(img))
  expect_true(all(head_img[1:5, 1:5, 1:5] == -1024))
  expect_false(isTRUE(all.equal(c(head_img), c(img))))
})
