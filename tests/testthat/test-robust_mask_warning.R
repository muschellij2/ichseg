test_that("robust mask change warns once per session", {
  env = ichseg:::.ichseg_env
  old_warned = env$warned_robust_mask
  on.exit(env$warned_robust_mask <- old_warned, add = TRUE)
  old_opts = options(ichseg.warn_robust_mask = NULL)
  on.exit(options(old_opts), add = TRUE)

  env$warned_robust_mask = NULL
  expect_warning(ichseg:::.warn_robust_mask(TRUE), "hole-filled")
  expect_no_warning(ichseg:::.warn_robust_mask(TRUE))

  env$warned_robust_mask = NULL
  options(ichseg.warn_robust_mask = FALSE)
  expect_no_warning(ichseg:::.warn_robust_mask(TRUE))
})

test_that("update_mask = FALSE is deprecated", {
  expect_warning(ichseg:::.warn_robust_mask(FALSE), "deprecated")
  # always warns, even after the once-per-session warning
  expect_warning(ichseg:::.warn_robust_mask(FALSE), "deprecated")
})

test_that("update_mask is validated before any processing", {
  expect_error(CT_Skull_Strip_robust("not_a_file", update_mask = NA))
  expect_error(CT_Skull_Strip_robust("not_a_file", update_mask = "yes"))
})
