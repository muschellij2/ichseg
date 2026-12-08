test_that("ct_template_fname finds all templates", {
  types = eval(formals(ct_template_fname)$type)
  for (type in types) {
    fname = ct_template_fname(type)
    expect_true(file.exists(fname), info = type)
  }
})
