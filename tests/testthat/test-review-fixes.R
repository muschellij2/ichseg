test_that("ich_predict works with its default model when candidates exist", {
  d = c(10, 10, 10)
  nim = oro.nifti::nifti(array(0, d))
  cn = c("moment1", "moment2", "skew", "kurtosis", "value", "thresh",
         "zscore1", "zscore2", "zscore3", "win_z", "pct_thresh", "prob_img",
         "pct_zero_neighbor", "any_zero_neighbor", "dist_centroid",
         "smooth5", "smooth10", "smooth20", "zscore_template",
         "flipped_value", "perona_malik")
  df = as.data.frame(matrix(0, nrow = prod(d), ncol = length(cn),
                            dimnames = list(NULL, cn)))
  df$mask = TRUE
  df$multiplier = FALSE
  df$multiplier[555] = TRUE
  # model omitted: the default is the first choice, "rf"
  res = ich_predict(df, nim, native = FALSE, verbose = FALSE)
  expect_true(file.exists(res$outfile))
  ref = ich_predict(df, nim, model = "rf", native = FALSE, verbose = FALSE)
  expect_equal(c(res$registered_prediction$probability_image),
               c(ref$registered_prediction$probability_image))
})

test_that("mean_image does not wrap across volume edges", {
  d = c(6, 7, 8)
  x = array(0, d)
  x[1, 4, 4] = 1
  m = mean_image(x, nvoxels = 1, verbose = FALSE)
  expect_equal(dim(m), d)
  # the opposite face gets nothing from a voxel on the first face
  expect_equal(max(abs(m[d[1], , ])), 0, tolerance = 1e-12)
  expect_equal(m[1, 4, 4], 1 / 27)
  expect_equal(m[2, 4, 4], 1 / 27)
  expect_equal(m[3, 4, 4], 0, tolerance = 1e-12)
})

test_that("mean_image is the zero-padded neighbourhood mean", {
  set.seed(20261208)
  d = c(5, 6, 4)
  x = array(rnorm(prod(d)), d)
  brute = function(x, n) {
    out = array(0, dim(x))
    for (i in seq(d[1])) for (j in seq(d[2])) for (k in seq(d[3])) {
      ii = (i - n):(i + n); jj = (j - n):(j + n); kk = (k - n):(k + n)
      ii = ii[ii >= 1 & ii <= d[1]]
      jj = jj[jj >= 1 & jj <= d[2]]
      kk = kk[kk >= 1 & kk <= d[3]]
      out[i, j, k] = sum(x[ii, jj, kk]) / (2 * n + 1)^3
    }
    out
  }
  expect_equal(mean_image(x, nvoxels = 1, verbose = FALSE), brute(x, 1))
  expect_equal(mean_image(x, nvoxels = 2, verbose = FALSE), brute(x, 2))
})

test_that("the registration cache key depends on the scan and settings", {
  a = oro.nifti::nifti(array(1:1000, c(10, 10, 10)))
  b = oro.nifti::nifti(array(1000:1, c(10, 10, 10)))
  key_a = ichseg:::ich_cache_key(a, args = list(outprefix = "x_"))
  expect_identical(key_a,
                   ichseg:::ich_cache_key(a, args = list(outprefix = "x_")))
  expect_false(identical(
    key_a, ichseg:::ich_cache_key(b, args = list(outprefix = "x_"))))
  expect_false(identical(
    key_a, ichseg:::ich_cache_key(a, mask = a > 500,
                                  args = list(outprefix = "x_"))))
  expect_false(identical(
    key_a, ichseg:::ich_cache_key(a, args = list(outprefix = "x_",
                                                 template.file = "t.nii.gz"))))
  f = tempfile(fileext = ".nii.gz")
  on.exit(unlink(f))
  neurobase::writenii(a, f)
  expect_identical(ichseg:::ich_cache_key(f),
                   ichseg:::ich_cache_key(f))
})

test_that("the Keras version is found without tf.keras.__version__", {
  skip_if_not_installed("reticulate")
  # TensorFlow 2.14 and 2.15 bundle Keras 2 but have no
  # tf.keras.__version__; an R list stands in for the module here
  for (v in c("2.14.1", "2.15.0", "2.15.0rc1")) {
    tf = list(keras = list(), `__version__` = v)
    expect_identical(ichseg:::deepbleed_keras_version(tf), "2", info = v)
  }
})

test_that("a saved registration is not reused for another scan", {
  outdir = tempfile()
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE), add = TRUE)
  calls = new.env()
  calls$preprocess = 0
  calls$overwrite = logical(0)
  local_mocked_bindings(
    have.fsl = function(...) TRUE,
    ich_preprocess = function(img, mask = NULL, outprefix, ...) {
      calls$preprocess = calls$preprocess + 1
      tx = paste0(outprefix, "0GenericAffine.mat")
      writeLines("affine", tx)
      list(transformed_image = img, transformed_roi = NULL,
           transformed_mask = img > 0,
           fwdtransforms = tx, invtransforms = tx,
           interpolator = "linear")
    },
    make_predictors = function(img, ..., overwrite = FALSE) {
      calls$overwrite = c(calls$overwrite, overwrite)
      list(df = data.frame(value = c(img)))
    },
    .package = "ichseg"
  )
  a = oro.nifti::nifti(array(1, c(4, 4, 4)))
  b = oro.nifti::nifti(array(2, c(4, 4, 4)))
  run = function(img) {
    ich_process_predictors(img, save_imgs = TRUE, outdir = outdir,
                           stub = "scan", verbose = FALSE)
  }
  run(a)
  res_b = run(b)
  # scan B is registered again and its predictors rebuilt, not read
  # back from scan A's files
  expect_equal(calls$preprocess, 2)
  expect_equal(unique(c(res_b$img.pred$df$value)), 2)
  expect_identical(calls$overwrite, c(TRUE, TRUE))
  # the same scan again uses its cache and its saved predictors
  res_b2 = run(b)
  expect_equal(calls$preprocess, 2)
  expect_identical(calls$overwrite[3], FALSE)
  expect_equal(unique(c(res_b2$img.pred$df$value)), 2)
  # a corrupt sidecar is rebuilt instead of aborting the run
  writeLines("not an rds file", file.path(outdir, "scan_transforms.rds"))
  expect_no_error(run(b))
  expect_equal(calls$preprocess, 3)
  expect_identical(calls$overwrite[4], TRUE)
})

test_that("the cache key depends on erode_mask and file contents", {
  a = oro.nifti::nifti(array(1:1000, c(10, 10, 10)))
  expect_false(identical(
    ichseg:::ich_cache_key(a, erode_mask = TRUE),
    ichseg:::ich_cache_key(a, erode_mask = FALSE)))
  # a template replaced at the same path changes the key
  template = tempfile(fileext = ".nii.gz")
  on.exit(unlink(template))
  writeLines("first template", template)
  key1 = ichseg:::ich_cache_key(a, args = list(template.file = template))
  writeLines("second template", template)
  key2 = ichseg:::ich_cache_key(a, args = list(template.file = template))
  expect_false(identical(key1, key2))
})

test_that("a changed erode_mask rebuilds the cache", {
  outdir = tempfile()
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE), add = TRUE)
  calls = new.env()
  calls$preprocess = 0
  local_mocked_bindings(
    have.fsl = function(...) TRUE,
    ich_preprocess = function(img, mask = NULL, outprefix, ...) {
      calls$preprocess = calls$preprocess + 1
      tx = paste0(outprefix, "0GenericAffine.mat")
      writeLines("affine", tx)
      list(transformed_image = img, transformed_roi = NULL,
           transformed_mask = img > 0, fwdtransforms = tx,
           invtransforms = tx, interpolator = "linear")
    },
    make_predictors = function(img, ..., overwrite = FALSE) list(),
    .package = "ichseg"
  )
  a = oro.nifti::nifti(array(1, c(4, 4, 4)))
  run = function(erode_mask) {
    ich_process_predictors(a, save_imgs = TRUE, outdir = outdir,
                           stub = "scan", verbose = FALSE,
                           erode_mask = erode_mask)
  }
  run(TRUE)
  run(TRUE)
  expect_equal(calls$preprocess, 1)
  run(FALSE)
  expect_equal(calls$preprocess, 2)
  # a saved file replaced by another writer is not trusted
  neurobase::writenii(oro.nifti::nifti(array(9, c(4, 4, 4))),
                      file.path(outdir, "scan_image.nii.gz"))
  run(FALSE)
  expect_equal(calls$preprocess, 3)
  expect_false(dir.exists(file.path(outdir, "scan.lock")))
})

test_that("the outdir/stub lock waits for a live run and clears a dead one", {
  prefix = tempfile()
  lockdir = paste0(prefix, ".lock")
  on.exit(unlink(lockdir, recursive = TRUE))
  # held by a live process (this one): another run times out
  lock = ichseg:::ich_lock(prefix, verbose = FALSE)
  expect_true(dir.exists(lockdir))
  expect_error(ichseg:::ich_lock(prefix, verbose = FALSE, timeout = 0),
               "another run is using")
  ichseg:::ich_unlock(lock)
  expect_false(dir.exists(lockdir))
  skip_on_os("windows")
  # left by a process that no longer exists: removed and taken over
  dir.create(lockdir)
  dead = dead_pid()
  writeLines(c(Sys.info()[["nodename"]], dead, "old-token"),
             file.path(lockdir, "owner"))
  lock = ichseg:::ich_lock(prefix, verbose = FALSE, timeout = 5)
  expect_identical(readLines(file.path(lockdir, "owner"))[2],
                   as.character(Sys.getpid()))
  ichseg:::ich_unlock(lock)
})

test_that("a stale lock is not removed once another run has replaced it", {
  skip_on_os("windows")
  prefix = tempfile()
  lockdir = paste0(prefix, ".lock")
  on.exit(unlink(c(lockdir, paste0(lockdir, ".break")), recursive = TRUE))
  host = Sys.info()[["nodename"]]
  dead_owner = c(host, as.character(dead_pid()), "dead-token")
  # waiter 1 saw this dead owner ...
  dir.create(lockdir)
  writeLines(dead_owner, file.path(lockdir, "owner"))
  # ... then waiter 2 broke the stale lock and took a new one
  expect_true(ichseg:::ich_break_stale_lock(lockdir, dead_owner))
  live = ichseg:::ich_lock(prefix, verbose = FALSE, timeout = 0)
  # waiter 1 now acts on what it saw: the live lock must survive
  expect_false(ichseg:::ich_break_stale_lock(lockdir, dead_owner))
  expect_true(dir.exists(lockdir))
  expect_identical(readLines(file.path(lockdir, "owner"))[3], live$token)
  expect_error(ichseg:::ich_lock(prefix, verbose = FALSE, timeout = 0),
               "another run is using")
  # a run whose lock was taken over does not release the new owner's lock
  ichseg:::ich_unlock(list(lockdir = lockdir, token = "dead-token"))
  expect_true(dir.exists(lockdir))
  ichseg:::ich_unlock(live)
  expect_false(dir.exists(lockdir))
})

test_that("a missing outdir is an error, not a wait for another run", {
  prefix = file.path(tempfile(), "scan")
  expect_error(ichseg:::ich_lock(prefix, verbose = FALSE, timeout = 60),
               "does not exist")
})

test_that("returned transforms do not change when outdir is overwritten", {
  outdir = tempfile()
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE), add = TRUE)
  local_mocked_bindings(
    have.fsl = function(...) TRUE,
    ich_preprocess = function(img, mask = NULL, outprefix, ...) {
      tx = paste0(outprefix, "0GenericAffine.mat")
      writeLines(paste("affine for", img[1]), tx)
      list(transformed_image = img, transformed_roi = NULL,
           transformed_mask = img > 0, fwdtransforms = tx,
           invtransforms = tx, interpolator = "linear")
    },
    make_predictors = function(img, ..., overwrite = FALSE) list(),
    .package = "ichseg"
  )
  run = function(value) {
    ich_process_predictors(oro.nifti::nifti(array(value, c(4, 4, 4))),
                           save_imgs = TRUE, outdir = outdir,
                           stub = "scan", verbose = FALSE)
  }
  res_a = run(1)
  # scan B then overwrites the transform in outdir
  run(2)
  expect_false(any(startsWith(res_a$preprocess$invtransforms, outdir)))
  expect_identical(readLines(res_a$preprocess$invtransforms),
                   "affine for 1")
  expect_identical(readLines(file.path(outdir, "scan_0GenericAffine.mat")),
                   "affine for 2")
})

test_that("the written NIfTI file is found whatever its extension", {
  stub = tempfile()
  on.exit(unlink(paste0(stub, c(".nii", ".nii.gz"))))
  writeLines("x", paste0(stub, ".nii"))
  expect_identical(ichseg:::ich_written_nifti(paste0(stub, ".nii.gz")),
                   paste0(stub, ".nii"))
  expect_identical(ichseg:::ich_written_nifti(paste0(stub, ".nii")),
                   paste0(stub, ".nii"))
  unlink(paste0(stub, ".nii"))
  writeLines("x", paste0(stub, ".nii.gz"))
  expect_identical(ichseg:::ich_written_nifti(paste0(stub, ".nii")),
                   paste0(stub, ".nii.gz"))
})
