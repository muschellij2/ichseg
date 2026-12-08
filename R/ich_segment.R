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
    # Only one run at a time may use this outdir and stub: two runs
    # writing the same files at once could mix their outputs.  The lock
    # is held until the predictors are saved.
    lock = ich_lock(file.path(outdir, stub), verbose = verbose)
    on.exit(ich_unlock(lock), add = TRUE)
    cache_key = ich_cache_key(img = img, mask = mask, roi = roi,
                              args = args, erode_mask = erode_mask)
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
      all(file.exists(transforms$invtransforms)) &&
      all(file.exists(transforms$fwdtransforms)) &&
      # the saved files are the ones this sidecar was written for
      identical(transforms$file_md5,
                ich_file_md5(c(fnames[fnames != trans_rds],
                               transforms$fwdtransforms,
                               transforms$invtransforms)))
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
      cache_key = cache_key,
      file_md5 = ich_file_md5(c(fnames[fnames != trans_rds],
                                L$preprocess$fwdtransforms,
                                L$preprocess$invtransforms))
    )
    saveRDS(transforms, trans_rds)
  }
  if (save_imgs) {
    # return transforms that stay the same after the lock is released
    L$preprocess = ich_private_transforms(L$preprocess)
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
# by its serialized object), the arguments passed to ich_preprocess (a
# file argument, such as a template, by its contents as well as its
# path), erode_mask, and the ichseg version, whose bundled templates and
# defaults the saved files also depend on.
ich_cache_key = function(img, mask = NULL, roi = NULL, args = list(),
                         erode_mask = TRUE) {
  hash_one = function(x) {
    if (is.null(x)) {
      return(NA_character_)
    }
    if (is_file(x)) {
      return(unname(tools::md5sum(x)))
    }
    tfile = tempfile(fileext = ".rds")
    on.exit(unlink(tfile))
    saveRDS(x, tfile, compress = FALSE)
    unname(tools::md5sum(tfile))
  }
  is_file = function(x) {
    is.character(x) && length(x) == 1 && !is.na(x) &&
      file.exists(x) && !dir.exists(x)
  }
  args$img = args$mask = args$roi = NULL
  args = lapply(args, function(x) {
    if (is_file(x)) list(path = x, md5 = hash_one(x)) else x
  })
  c(img = hash_one(img), mask = hash_one(mask), roi = hash_one(roi),
    args = hash_one(args), erode_mask = hash_one(erode_mask),
    version = as.character(utils::packageVersion("ichseg")))
}

# MD5 of each file, NA for a missing one
ich_file_md5 = function(files) {
  files = as.character(unlist(files))
  out = rep(NA_character_, length(files))
  ok = file.exists(files)
  out[ok] = unname(tools::md5sum(files[ok]))
  out
}

# A lock directory for <prefix>, so concurrent runs that share an outdir
# and stub do not use the same files at once.  dir.create() is atomic, so
# only one run can create it; the others wait.  The lock's owner file
# holds the host, pid and a token unique to this acquisition.
#
# A lock left by a run that died on this machine is removed, but only
# while holding a second lock (<prefix>.lock.break), and only if the owner
# is still the one seen dead: otherwise two waiters could both see the
# dead owner, and the slower one would delete the lock the faster one had
# just taken.  Any other lock is waited for until `timeout` seconds
# (option ichseg.lock_timeout, default 6 hours).
ich_lock = function(prefix, verbose = TRUE,
                    timeout = getOption("ichseg.lock_timeout", 6 * 3600)) {
  lockdir = paste0(prefix, ".lock")
  if (!dir.exists(dirname(lockdir))) {
    stop("Cannot lock ", lockdir, ": the directory ", dirname(lockdir),
         " does not exist")
  }
  host = Sys.info()[["nodename"]]
  token = paste0(Sys.getpid(), "-", format(Sys.time(), "%Y%m%d%H%M%OS6"),
                 "-", paste(sample(c(letters, 0:9), 12, replace = TRUE),
                            collapse = ""))
  start = Sys.time()
  told = FALSE
  repeat {
    if (dir.create(lockdir, showWarnings = FALSE)) {
      writeLines(c(host, Sys.getpid(), token), ich_lock_owner_file(lockdir))
      return(list(lockdir = lockdir, token = token))
    }
    if (!dir.exists(lockdir)) {
      # dir.create() failed for another reason than an existing lock
      if (dir.exists(dirname(lockdir))) {
        stop("Cannot create the lock directory ", lockdir,
             ": check that ", dirname(lockdir), " is writable")
      }
      stop("Cannot lock ", lockdir, ": the directory ", dirname(lockdir),
           " does not exist")
    }
    owner = ich_lock_owner(lockdir)
    if (length(owner) == 3 && identical(owner[1], host) &&
        !ich_pid_alive(as.integer(owner[2]))) {
      ich_break_stale_lock(lockdir, owner)
      next
    }
    waited = as.numeric(difftime(Sys.time(), start, units = "secs"))
    if (waited > timeout) {
      stop("Timed out waiting for ", lockdir, ": another run is using this ",
           "outdir and stub.  If no run is, delete ", lockdir)
    }
    if (verbose && !told) {
      message("# Waiting for another run using this outdir and stub (",
              lockdir, ")")
      told = TRUE
    }
    Sys.sleep(1)
  }
}

ich_lock_owner_file = function(lockdir) {
  file.path(lockdir, "owner")
}

# The owner lines of a lock, or NULL if unreadable (for example, just
# created and not yet written)
ich_lock_owner = function(lockdir) {
  suppressWarnings(tryCatch(readLines(ich_lock_owner_file(lockdir)),
                            error = function(e) NULL))
}

# Remove the lock `lockdir` if its owner is still `dead_owner`.  Only one
# run at a time may do this, under <lockdir>.break; a break lock is held
# for milliseconds, so one older than a minute was left by a run that
# died while holding it.
ich_break_stale_lock = function(lockdir, dead_owner) {
  breakdir = paste0(lockdir, ".break")
  if (!dir.create(breakdir, showWarnings = FALSE)) {
    age = as.numeric(difftime(Sys.time(), file.info(breakdir)$mtime,
                              units = "secs"))
    if (!is.na(age) && age > 60) {
      unlink(breakdir, recursive = TRUE)
    }
    Sys.sleep(0.1)
    return(invisible(FALSE))
  }
  on.exit(unlink(breakdir, recursive = TRUE))
  if (identical(ich_lock_owner(lockdir), dead_owner)) {
    unlink(lockdir, recursive = TRUE)
    return(invisible(TRUE))
  }
  invisible(FALSE)
}

# Release a lock, only if this run still owns it
ich_unlock = function(lock) {
  if (is.null(lock)) {
    return(invisible(NULL))
  }
  owner = ich_lock_owner(lock$lockdir)
  if (length(owner) == 3 && identical(owner[3], lock$token)) {
    unlink(lock$lockdir, recursive = TRUE)
  }
  invisible(NULL)
}

# Copy the transforms to a new temporary directory, so they cannot change
# after the outdir/stub lock is released: another run may then overwrite
# the ones in outdir, which native-space projection would otherwise use.
ich_private_transforms = function(preprocess) {
  tdir = tempfile("ich_transforms_")
  dir.create(tdir)
  copy = function(files) {
    if (length(files) == 0) {
      return(files)
    }
    out = file.path(tdir, basename(files))
    for (i in seq_along(files)) {
      if (!file.exists(out[i]) && !file.copy(files[i], out[i])) {
        stop("Could not copy transform ", files[i])
      }
    }
    out
  }
  preprocess$fwdtransforms = copy(preprocess$fwdtransforms)
  preprocess$invtransforms = copy(preprocess$invtransforms)
  preprocess
}

# Is a process on this machine still running?  On Windows this cannot be
# checked without ending the process, so it is assumed to be running.
ich_pid_alive = function(pid) {
  if (is.na(pid) || .Platform$OS.type == "windows") {
    return(TRUE)
  }
  if (pid == Sys.getpid()) {
    return(TRUE)
  }
  isTRUE(tools::pskill(pid, signal = 0L))
}
