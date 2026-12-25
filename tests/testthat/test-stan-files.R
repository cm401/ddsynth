# Syntax check only (no C++ compile), so it is cheap enough for CI and catches
# functions dropped by newer Stan releases.
test_that("all Stan files pass stanc on the installed rstan", {
  files <- list.files(system.file("stan", package = "ddsynth"), "\\.stan$", full.names = TRUE)
  expect_length(files, 4L)
  for (f in files) expect_true(rstan::stanc(f)$status, info = basename(f))
})

test_that("order-statistic ranks are identical and fractional in all Stan files", {
  files <- list.files(system.file("stan", package = "ddsynth"), "\\.stan$", full.names = TRUE)
  for (f in files) {
    code <- readLines(f)
    expect_false(any(grepl("%/%", code, fixed = TRUE)), info = basename(f))
    expect_equal(sum(grepl("real k_median = (n + 1) / 2.0;", code, fixed = TRUE)), 4L,
                 info = basename(f))
  }
})
