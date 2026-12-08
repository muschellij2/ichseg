test_that("CT_Skull_Strip runs with FSL", {
  skip_on_cran()
  skip_if_not(fslr::have.fsl(), "FSL not found")
  img = ct_template("image")
  maskfile = tempfile(fileext = ".nii.gz")
  ss = CT_Skull_Strip(img, maskfile = maskfile, verbose = FALSE)
  expect_s4_class(ss, "nifti")
  expect_equal(dim(ss), dim(img))
  mask = neurobase::readnii(maskfile)
  n_brain = sum(mask > 0)
  expect_gt(n_brain, 0)
  expect_lt(n_brain, sum(img > -1024))
})

test_that("CT_Skull_Stripper_mask works with retimg = FALSE", {
  skip_on_cran()
  skip_if_not(fslr::have.fsl(), "FSL not found")
  img = ct_template("image")
  outfile = tempfile(fileext = ".nii.gz")
  res = CT_Skull_Stripper_mask(img, outfile = outfile, retimg = FALSE,
                               verbose = FALSE)
  expect_type(res$mask, "character")
  expect_true(file.exists(res$mask))
})
