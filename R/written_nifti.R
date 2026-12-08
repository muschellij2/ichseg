# The NIfTI file actually written for `file`.  FSL writes the extension
# set by FSLOUTPUTTYPE and writenii() gzips by default, so the extension
# in the requested name need not be the one on disk.  The name as given
# is preferred, then FSL's extension, then .nii.gz, .nii and .hdr; if
# none exists, the name is returned unchanged.
#' @importFrom fslr get.imgext
#' @importFrom neurobase nii.stub
#' @noRd
ich_written_nifti = function(file) {
  if (file.exists(file)) {
    return(file)
  }
  stub = nii.stub(file)
  candidates = unique(paste0(stub, c(get.imgext(), ".nii.gz", ".nii",
                                     ".hdr")))
  found = candidates[file.exists(candidates)]
  if (length(found) > 0) found[1] else file
}
