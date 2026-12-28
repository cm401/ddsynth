# Tests for dataset_format_group(), the I/S split used by the format covariate.

corpus <- list(
  CCHF = datasets_CCHF, CCHF_extended = datasets_CCHF_extended,
  Cholera = datasets_Cholera, COVID_19 = datasets_COVID_19,
  Dengue = datasets_Dengue, EVD = datasets_EVD, flu = datasets_flu,
  Lassa = datasets_Lassa, Measles = datasets_Measles, MERS = datasets_MERS,
  Mpox = datasets_Mpox, MVD = datasets_MVD, Nipah = datasets_Nipah,
  RVF = datasets_RVF, SARS = datasets_SARS, Smallpox = datasets_Smallpox,
  typhoid = datasets_typhoid, YFV = datasets_YFV, Zika = datasets_Zika
)
groups <- lapply(corpus, function(ds) vapply(ds, dataset_format_group, character(1)))

test_that("every corpus object is covered", {
  built_in <- grep("^datasets_", ls(asNamespace("ddsynth")), value = TRUE)
  expect_setequal(paste0("datasets_", names(corpus)), setdiff(built_in, "datasets_sensitivity"))
})

test_that("group counts per pathogen are as expected", {
  n_i <- vapply(groups, function(g) sum(g == "I"), integer(1))
  n_s <- vapply(groups, function(g) sum(g == "S"), integer(1))
  expect_equal(n_i, c(CCHF = 2L, CCHF_extended = 5L, Cholera = 9L, COVID_19 = 16L,
                      Dengue = 15L, EVD = 2L, flu = 8L, Lassa = 5L, Measles = 5L,
                      MERS = 4L, Mpox = 5L, MVD = 0L, Nipah = 5L, RVF = 1L,
                      SARS = 6L, Smallpox = 7L, typhoid = 15L, YFV = 3L, Zika = 1L))
  expect_equal(n_s, c(CCHF = 4L, CCHF_extended = 10L, Cholera = 6L, COVID_19 = 52L,
                      Dengue = 0L, EVD = 11L, flu = 8L, Lassa = 1L, Measles = 9L,
                      MERS = 4L, Mpox = 14L, MVD = 2L, Nipah = 4L, RVF = 1L,
                      SARS = 11L, Smallpox = 0L, typhoid = 5L, YFV = 0L, Zika = 1L))
})

test_that("groups follow the summary type except for the five group ranges", {
  group_ranges <- character(0)
  for (p in names(corpus)) {
    type <- suppressWarnings(prepare_stan_data_from_datasets(corpus[[p]]))$summary_type
    g <- groups[[p]]
    expect_true(all(g[type <= 3] == "S"), info = p)
    expect_true(all(g[type %in% c(4, 6)] == "I"), info = p)
    ranges <- names(g)[type == 5 & g == "S"]
    if (length(ranges)) group_ranges <- c(group_ranges, paste(p, ranges))
  }
  expect_setequal(group_ranges, c("Cholera d8", "Cholera d9", "Cholera d12",
                                  "Measles d12", "flu d14", "Lassa d6"))
})

test_that("group ranges keep their group when re-encoded as min and max", {
  expect_equal(dataset_format_group(list(n = 38, min = 12, max = 15)), "S")
})

test_that("small interval tables are not mistaken for group ranges", {
  iv <- function(l, u, n) list(freq_lower = l, freq_upper = u, freq_count = n)
  expect_equal(dataset_format_group(iv(c(0, 5), c(5, 10), c(10, 12))), "I")  # two bins
  expect_equal(dataset_format_group(iv(2, 6, 1)), "I")                       # one person
  expect_equal(dataset_format_group(iv(c(1, 2), c(5, 9), c(1, 2))), "I")     # two windows
  expect_equal(dataset_format_group(iv(4, 4, 6)), "I")                       # point value
  expect_equal(dataset_format_group(iv(c(1, 2), c(5, 9), c(8, 0))), "S")     # empty row ignored
})

test_that("line lists are individual-level and win over a bare min and max", {
  ll <- list(expo_lower = 0, expo_upper = 2, event_lower = 5, event_upper = 6, freq_count = 1)
  expect_equal(dataset_format_group(ll), "I")
  expect_equal(dataset_format_group(c(ll, truncation_time = 20)), "I")
  no_event <- list(expo_lower = 0, expo_upper = 2, freq_count = 1, truncation_time = 20)
  expect_equal(dataset_format_group(no_event), "I")
  expect_equal(dataset_format_group(list(freq_value = 1:3, freq_count = c(1, 4, 2),
                                         min = 1, max = 3)), "I")
})

test_that("format_group overrides the structure and is validated", {
  d <- list(median = 5, min = 1, max = 9, n = 10)
  expect_equal(dataset_format_group(d), "S")
  expect_equal(dataset_format_group(c(d, format_group = "I")), "I")
  expect_error(dataset_format_group(c(d, format_group = "summary")), "format_group")
  expect_error(dataset_format_group(list(n = 10, median = 5)), "no recognised")
  expect_error(dataset_format_group("d1"), "single dataset")
})
