#' @title Predict ICH Segmentation
#' @description Will preprocess and predict the ICH voxels
#'
#' @param img CT image, object of class \code{nifti} or
#' character filename
#' @param mask binary brain mask, object of class \code{nifti} or
#' character filename
#' @param model model to use for prediction,
#' either the random forest (rf) or logistic
#' @param save_imgs Logical to save all images that are created as
#' predictors
#' @param outdir Output directory of saved images, needs to be set
#' if \code{save_imgs = TRUE}
#' @param stub Basename to write image names if \code{save_imgs = TRUE}
#' @param verbose Print diagnostic output
#' @param shiny Should shiny progress be called?
#' @param roi Filename of ROI, which will be transformed
#' @param erode_mask Should the brain mask be eroded?
#' @param outfile filename for native-space, smoothed,
#' thresholded image.
#' @param ... Additional options passsed to \code{\link{ich_preprocess}}
#'
#' @return List of output prediction/probability images
#' @export
#' @importFrom fslr have.fsl
ich_segment = function(img,
                       ...,
                       verbose = TRUE,
                       shiny = FALSE,
                       model = c("rf", "logistic", "big_rf"),
                       outfile = NULL) {

  model = match.arg(model)

  L = ich_process_predictors(
    img = img,
    ...,
    verbose = verbose,
    roi = NULL)
  df = L$img.pred$df
  nim = L$img.pred$nim
  L$img.pred = NULL
  preprocess = L$preprocess
  rm(list = "L");   gc()


  # data(MOD)
  ##############################################################
  # Making prediction images
  ##############################################################
  # grabbing the environment to extract exported stuff
  msg = "# Running ich_predict"
  if (verbose) {
    message(msg)
  }
  if (shiny) {
    shiny::setProgress(message = msg, value = 3/3 - 0.3)
  }
  L = ich_predict(df = df,
                  nim = nim,
                  model = model,
                  native_img = img,
                  native = TRUE,
                  verbose = verbose,
                  transformlist = preprocess$invtransforms,
                  interpolator = preprocess$interpolator,
                  shiny = shiny,
                  outfile = outfile)
  L$preprocess = preprocess
  if (shiny) {
    shiny::setProgress(value = 3/3)
  }
  return(L)

}


#' @rdname ich_segment
#' @export
ich_process_predictors = function(
  img,
  mask = NULL,
  save_imgs = FALSE,
  outdir = NULL,
  stub = NULL,
  verbose = TRUE,
  shiny = FALSE,
  roi = NULL,
  erode_mask = TRUE,
  ...) {

  if (!have.fsl()) {
    stop("FSL Path Not Found!")
  }

  msg = "# Processing The Data"
  if (verbose) {
    message(msg)
  }
  if (shiny) {
    shiny::setProgress(message = msg, value = 0)
  }
  if (save_imgs) {
    if (is.character(img)) {
      if (is.null(stub)) {
        stub = paste0(nii.stub(img, bn = TRUE), "_reg_")
      }
    }
  }

  if (save_imgs) {
    stopifnot(!is.null(outdir))
    stopifnot(!is.null(stub))
  }
  if (is.null(outdir)) {
    outdir = tempdir()
  }

  trans_fname = trans_mask_fname = trans_roi_fname = ""
  trans_rds = ""
  if (save_imgs) {
    trans_fname = file.path(outdir, paste0(stub, "_", "image.nii.gz"))
    if (!is.null(roi)) {
      trans_roi_fname = file.path(outdir, paste0(stub, "_", "roi.nii.gz"))
    } else {
      trans_roi_fname = NULL
    }
    trans_mask_fname = file.path(outdir, paste0(stub, "_", "mask.nii.gz"))
    # the transforms are needed to project predictions back to native space
    trans_rds = file.path(outdir, paste0(stub, "_", "transforms.rds"))
  }

  args = list(...)
  if (save_imgs && is.null(args$outprefix)) {
    # keep the transforms with the saved images, not in a temporary file
    args$outprefix = file.path(outdir, paste0(stub, "_"))
  }
  # The saved files are only reused if they were made from this image,
  # mask and ROI with these settings: another scan written with the same
  # outdir and stub must not be returned for this one.
  cache_key = NULL
  if (save_imgs) {
    cache_key = ich_cache_key(img = img, mask = mask, roi = roi,
                              args = args)
  }
  fnames = c(trans_fname, trans_roi_fname, trans_mask_fname, trans_rds)
  use_cache = save_imgs && all(file.exists(fnames))
  if (use_cache) {
    # a corrupt or unreadable sidecar means the cache cannot be used
    transforms = tryCatch(readRDS(trans_rds), error = function(e) NULL)
    use_cache = is.list(transforms) &&
      identical(transforms$cache_key, cache_key) &&
      length(transforms$invtransforms) > 0 &&
      !is.null(transforms$interpolator) &&
      all(file.exists(transforms$invtransforms))
    if (!use_cache && verbose) {
      message("# Saved registration in outdir does not match this ",
              "image and settings, re-running")
    }
  }

  if (!use_cache) {
    if (save_imgs) {
      # the sidecar marks a complete cache, so it is only written back
      # once the predictors made from this registration are saved too
      unlink(trans_rds)
    }
    args$img = img
    args$mask = mask
    args$verbose = verbose
    args$shiny = shiny
    args$roi = roi
    preprocess = do.call(ich_preprocess, args = args)
    rm(list = "args")

    timg = preprocess$transformed_image
    troi = preprocess$transformed_roi
    tmask = preprocess$transformed_mask > 0.5

    if (save_imgs) {
      writenii(timg, trans_fname)
      if (!is.null(troi)) {
        writenii(troi, trans_roi_fname)
      }
      writenii(tmask, trans_mask_fname)
    }
  } else {
    timg = readnii(trans_fname)
    if (!is.null(trans_roi_fname) && file.exists(trans_roi_fname)) {
      troi = readnii(trans_roi_fname)
    } else {
      troi = NULL
    }
    tmask = readnii(trans_mask_fname)
    preprocess = list(
      transformed_roi = troi,
      transformed_image = timg,
      transformed_mask = tmask,
      fwdtransforms = transforms$fwdtransforms,
      invtransforms = transforms$invtransforms,
      interpolator = transforms$interpolator
    )
  }


  L = list(
    preprocess = preprocess
  )
  rm(list = "preprocess"); gc()

  msg = "# Making Predictors"
  if (verbose) {
    message(msg)
  }
  if (shiny) {
    shiny::setProgress(message = msg, value = 1/3)
  }

  img.pred = make_predictors(
    timg, mask = tmask,
    roi = troi,
    save_imgs = save_imgs,
    stub = stub,
    outdir = outdir,
    verbose = verbose,
    shiny = shiny,
    erode_mask = erode_mask,
    # predictors saved from an earlier registration are not reused
    overwrite = !use_cache)
  if (save_imgs && !use_cache) {
    transforms = list(
      fwdtransforms = L$preprocess$fwdtransforms,
      invtransforms = L$preprocess$invtransforms,
      interpolator = L$preprocess$interpolator,
      cache_key = cache_key
    )
    saveRDS(transforms, trans_rds)
  }
  L$img.pred = img.pred
  rm(list = "img.pred")
  gc()

  if (shiny) {
    shiny::setProgress(value = 2/3)
  }
  return(L)
}


# Identify what a saved registration was made from: the contents of the
# image, mask and ROI (a file is hashed by its bytes, an image in memory
# by its serialized object) and the arguments passed to ich_preprocess.
ich_cache_key = function(img, mask = NULL, roi = NULL, args = list()) {
  hash_one = function(x) {
    if (is.null(x)) {
      return(NA_character_)
    }
    if (is.character(x) && length(x) == 1 && file.exists(x)) {
      return(unname(tools::md5sum(x)))
    }
    tfile = tempfile(fileext = ".rds")
    on.exit(unlink(tfile))
    saveRDS(x, tfile, compress = FALSE)
    unname(tools::md5sum(tfile))
  }
  args$img = args$mask = args$roi = NULL
  c(img = hash_one(img), mask = hash_one(mask), roi = hash_one(roi),
    args = hash_one(args))
}
