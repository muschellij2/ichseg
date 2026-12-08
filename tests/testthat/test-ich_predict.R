test_that("ich_predict gives an empty segmentation with no candidate voxels", {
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
  for (model in c("rf", "logistic", "big_rf")) {
    res = ich_predict(df, nim, model = model, native = FALSE,
                      verbose = FALSE)
    pred = res$registered_prediction
    expect_equal(sum(pred$prediction_image), 0, info = model)
    expect_equal(sum(pred$probability_image), 0, info = model)
    expect_true(file.exists(res$outfile), info = model)
  }
})
