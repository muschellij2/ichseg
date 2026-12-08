# ichseg 0.21.1

## Bug fixes

* `ct_process_dcm2nii()` (and `ct_dcm2nii()`) read every converted file
  in each iteration, instead of only the current file. With more than one
  output file, every element of the result was a list of all images. Each
  file is now read once.
* `ct_process_dcm2nii()` no longer sets a broken `names` attribute on a
  single `nifti` result; the file names are still in `attr(img, "files")`.
* `ct_dcm2nii(cleanup = TRUE)` no longer fails if the `copy_files` default of
  `dcm2niir::dcm2nii()` cannot be found.
* `segment_ct_head()` returned the input image instead of the masked head
  image.
* `ich_cnn_preprocess()` checked `robust` instead of `skull_strip` when
  `skull_strip` was passed.
* `CT_Skull_Stripper_mask(retimg = FALSE)` errored because `mask` was never
  defined. It now returns the mask file name.
* `CT_Skull_Strip_smooth(add_1024 = TRUE)` no longer gives empty thresholds
  when `lthresh`/`uthresh` are not specified (the defaults of
  `CT_Skull_Strip_robust()` are used). It also respects a user-specified
  `maskfile`.
* `CT_Skull_Strip_smooth(retimg = FALSE)` errored when `add_1024 = FALSE`
  because `outfile` was not defined.
* `get_neighbors()` (used by `local_moment()` and `make_predictors()`) let
  voxel neighborhoods wrap around the image edges: the bounds check used the
  opposite direction from the `magic::ashift()` shift, and an operator
  precedence bug skipped the lower bound. Wrapped neighbors are now set to
  `rep.value`. This changes predictor values for voxels near the image
  border only.
* `make_predictors()` errored when it re-used a saved Perona-Malik image
  (`overwrite = FALSE`). It also no longer runs an unused FSL smoothing of the
  mask.
* `ich_predict()` now gets the models and cutoffs from the namespace, so it
  works when `ichseg` is not attached (e.g. `ichseg::ich_segment()`).
* `ich_segment()`/`ich_process_predictors()` errored with `shiny = TRUE` and
  `verbose = FALSE`, and errored reading saved images when `roi = NULL`.
* `dil_ero()` no longer fails when only one voxel of the mask touches the
  image edge.
* `register_deepbleed()` explicitly returns its result.
* `ich_process_predictors()`/`ich_segment()` with `save_imgs = TRUE` re-used
  saved images without the transforms needed to project predictions back to
  native space. The transforms are now written to `outdir` with the images
  (`<stub>_transforms.rds`), and the saved images are only re-used when the
  transforms are available.
* The saved images in `outdir` are only re-used for the scan they were made
  from: `<stub>_transforms.rds` records a hash of the image, mask and ROI,
  of the settings passed to `ich_preprocess()` (a file setting, such as a
  template, by its contents as well as its path), of `erode_mask`, and the
  ichseg version, plus a hash of each saved image and transform file.
  Before, a second scan written with the same `outdir` and `stub` got the
  first scan's image and mask, and changing `erode_mask` or replacing a
  template file re-used the old results. A corrupt or unreadable
  `<stub>_transforms.rds` now re-runs the registration instead of aborting,
  and a re-run registration rebuilds the saved predictors instead of
  reading older ones. Caches saved by earlier versions are rebuilt once.
* Runs that share an `outdir` and `stub` no longer write the same files at
  once, which could mix two scans' outputs: a run holds the lock directory
  `<outdir>/<stub>.lock` until its predictors are saved, and other runs
  wait for it. A lock left by a run that died on the same machine is
  removed; otherwise a run waits up to `getOption("ichseg.lock_timeout")`
  seconds (default 6 hours) and then errors. Each lock carries a unique
  owner token, and a dead run's lock is only removed under a second,
  short-lived lock after checking it still has the same owner, so two
  waiters cannot both take over the same stale lock. A missing `outdir` is
  an immediate error instead of a wait for another run.
* The transforms returned by `ich_process_predictors()` (and used by
  `ich_segment()` for native-space projection) are private copies in a
  temporary directory, so another run that later overwrites the files in
  `outdir` cannot change them.
* `CT_Skull_Strip()`, `CT_Skull_Strip_robust()` and
  `CT_Skull_Stripper_mask()` with `retimg = FALSE` return the file that was
  actually written: the extension FSL uses (`FSLOUTPUTTYPE`) or that
  `writenii()` uses could differ from the requested one, so a non-existent
  path such as `mask.nii.gz` was returned when `mask.nii` was written.
* `ich_predict()` errored for all models when no voxels were candidates; it
  now returns an empty segmentation.
* `ich_predict()` without `model` errored ("EXPR must be a length 1 vector")
  when there were candidate voxels; `model` defaults to `"rf"`.
* `mean_image()` (the probability smoothing in `ich_predict()`, and
  `dil_ero()`) no longer wraps around the image edges: its FFT convolution
  was circular, so a voxel on one face contributed to the opposite face. The
  volume is now zero-padded. This changes smoothed probabilities near the
  image border only, but `ich_predict()` segmentations can change further
  in: the smoothed segmentation keeps components of at least 100 voxels,
  so a component that loses border voxels can drop below that size and be
  removed entirely, including interior voxels whose probabilities did not
  change. `dil_ero()` with its default `zeropad = TRUE` is unchanged.
* `CT_Skull_Strip_robust()` filled holes in the brain mask (`nvoxels > 0`) in
  memory but left the unfilled mask on disk, so the mask file (and the mask
  from `CT_Skull_Stripper_mask()`) disagreed with the skull-stripped image.
  The filled mask is now written to `maskfile`. **This changes the mask file**
  (it is slightly larger; the skull-stripped image is unchanged), which
  affects `CT_Skull_Stripper_mask(robust = TRUE)` and `ich_preprocess()`
  when it skull strips. A warning is given once per session (silence with
  `options(ichseg.warn_robust_mask = FALSE)`). The new `update_mask`
  argument restores the previous mask with `update_mask = FALSE`, which is
  deprecated and will be removed in a future release.
* `load_deepbleed_model()` gives an informative error with Keras 3, which
  cannot load the DeepBleed checkpoint; `requirements.txt` now pins
  `tensorflow < 2.16`. The check no longer errors with TensorFlow 2.14 and
  2.15, which have no `tf.keras.__version__`: the Keras version then comes
  from the TensorFlow version or the `keras`/`tf_keras` module.
* The getting-started vignette's DICOM sorting example used an undefined
  `dir`, deleted `.zip` and `.rar` archives without extracting them, and
  removed the pre-existing subdirectories of the DICOM folder. It now sorts
  a copy (`<dicom_directory>_sorted`, next to the folder even if the path
  ends in `/`), extracts zip archives in the copy, leaves the original
  folder unchanged, and afterwards removes only directories that sorting
  left empty, so a series sorted into a directory name that already
  existed is kept.

## Other changes

* Added GitHub Actions `R-CMD-check`, which installs the needed FSL tools
  from the FSL conda channel on Linux and macOS. Removed Travis CI.
* Added `testthat` tests; they need `testthat` 3.1.8 or later.
* `LazyDataCompression` is now `gzip` instead of `xz`: compressing the
  546 MB `big_rf_modlist` forest with xz took about 10 minutes of every
  install, build and check.
* Removed `neurobase` and `fslr` from `Remotes` (the CRAN releases meet the
  required versions) and `extrantsr` (installed from r-universe).
* DeepBleed examples are now `\dontrun{}`, as they need Python/TensorFlow
  and external downloads.
* Added package anchors to cross-package Rd links.
* Added `rmarkdown` to `Suggests`, as it is needed to build the vignette.
* Removed `ANTsX/ANTsRCore` from `Remotes`, as it is not a direct dependency
  and binaries are available from <https://antsx.r-universe.dev>.
* Documentation generated with `roxygen2` 8.1.1, with markdown enabled so
  links such as `[dcm2niir::check_dcm2nii()]` render correctly (and `%` is
  escaped in the `est.cutoffs` docs).

# ichseg 0.21.0

* Added `ct_process_dcm2nii()` to process the output of
  `dcm2niir::dcm2nii()` separately from the conversion.
* Added `cleanup` argument to `ct_dcm2nii()` to remove temporary directories
  created during conversion (requires `copy_files = TRUE`).
* Requires `dcm2niir` (>= 0.8.1).
* `ct_ear_mask()` no longer re-uses indices from the left ear for the right
  ear if one side is not found in the registered mask.
* `ct_dcm2nii()` reads images with `check_nifti(fast = TRUE)` and adds the
  file names as the `"files"` attribute of the output.

# ichseg 0.20.4

* Added `fail_on_error` documentation to `ct_dcm2nii()`.

# ichseg 0.20.3

* Added `uncorrected` argument to `ct_dcm2nii()`, passed to
  `dcm2niir::check_dcm2nii()`.
* Requires `dcm2niir` (>= 0.8.0).

# ichseg 0.20.2

* `CT_Skull_Strip_robust()` now applies the final (filled) brain mask to the
  original image rather than the intermediate skull-stripped image.

# ichseg 0.20.1

* Added `ignore_roi_if_multiple` and `fail_on_error` arguments to
  `ct_dcm2nii()`. The `dcm2nii` exit code is stored in the
  `"dcm2nii_result"` attribute of the output.

# ichseg 0.20.0

* Added `segment_human()` to segment the human (body) from a CT scan.
* Added a `pkgdown` site.

# ichseg 0.19.0

* `ct_dcm2nii()` now passes `merge_files` to `dcm2nii()`; previously it was
  always `TRUE`. A warning is given when `merge_files = FALSE`.
* Added `ss.template.file` and `ss.template.mask` arguments to
  `ich_preprocess()`, passed to `CT_Skull_Strip_robust()`.

# ichseg 0.18.0

* Added `interpolator` argument to `register_deepbleed()`.
* Fixed import of `extrantsr::double_remove_neck()`.

# ichseg 0.17.5

* Added DeepBleed model: `download_deepbleed_model()`,
  `load_deepbleed_model()`, `register_deepbleed()`, and
  `predict_deepbleed()`, which use `reticulate`.

# ichseg 0.17.4

* Added `remover` argument to `CT_Skull_Strip_robust()`,
  `CT_Skull_Strip_register()`, and `CT_Skull_Strip_smooth()` to use
  `extrantsr::double_remove_neck()` for neck removal.
* Fixed `retimg` handling in `CT_Skull_Strip_smooth()`.

# ichseg 0.17.3.1

* Removed `RNifti` dependency.

# ichseg 0.17.3

* `CT_Skull_Strip()` and `CT_Skull_Strip_robust()` error if there are no
  positive values after thresholding.
* Fixed neck removal in `CT_Skull_Strip_register()`.

# ichseg 0.17.2

* `CT_Skull_Strip_robust()` no longer overwrites the skull-stripped image
  when re-running with a new center of gravity
  (<https://github.com/muschellij2/ichseg/issues/2>).

# ichseg 0.17.1

* `ich_preprocess()` prints the registration step when `verbose = TRUE`.

# ichseg 0.17.0

* Added a `NEWS.md` file to track changes to the package.
* Added `add_1024` argument to `CT_Skull_Strip_smooth` for adding 1024 
before running.
* Added `mask_to_background` argument to `CT_Skull_Strip_robust()`.
