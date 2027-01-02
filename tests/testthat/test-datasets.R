# Smoke tests for all built-in datasets.
# Checks: correct type, expected entry count, all recognised summary formats,
# and a round-trip through prepare_stan_data_from_datasets().

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

.check_recognised <- function(ds, ds_name) {
  for (nm in names(ds)) {
    d <- ds[[nm]]
    has_range <- !is.null(d$median) && !is.null(d$min)  && !is.null(d$max)
    has_iqr   <- !is.null(d$median) && !is.null(d$Q1)   && !is.null(d$Q3)
    has_mean  <- !is.null(d$mean)   && !is.null(d$sd)
    has_freq4 <- !is.null(d$freq_value) && !is.null(d$freq_count)
    has_freq5 <- !is.null(d$freq_lower) && !is.null(d$freq_upper) &&
                 !is.null(d$freq_count)
    has_line  <- !is.null(d$expo_lower) && !is.null(d$expo_upper) &&
                 !is.null(d$event_lower) && !is.null(d$event_upper) &&
                 !is.null(d$freq_count)
    expect_true(has_range || has_iqr || has_mean || has_freq4 || has_freq5 || has_line,
                info = paste(ds_name, nm, "has no recognised format"))
  }
}

.round_trip <- function(ds, expected_n, ds_name) {
  sd <- suppressWarnings(prepare_stan_data_from_datasets(ds, dist_type = 1))
  expect_equal(sd$n_datasets, expected_n,
               info = paste(ds_name, "n_datasets mismatch"))
  expect_true(all(sd$n_obs > 0),
              info = paste(ds_name, "has zero-n entry"))
}

# ---------------------------------------------------------------------------
# datasets_Nipah (10 entries)
# ---------------------------------------------------------------------------

test_that("datasets_Nipah is a named list with 10 entries", {
  expect_type(datasets_Nipah, "list")
  expect_equal(length(datasets_Nipah), 10L)
})

test_that("every datasets_Nipah entry has a recognised summary-stat format", {
  .check_recognised(datasets_Nipah, "datasets_Nipah")
})

test_that("datasets_Nipah round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_Nipah, 10L, "datasets_Nipah")
})

# ---------------------------------------------------------------------------
# datasets_MVD (2 entries)
# ---------------------------------------------------------------------------

test_that("datasets_MVD is a named list with 2 entries", {
  expect_type(datasets_MVD, "list")
  expect_equal(length(datasets_MVD), 2L)
})

test_that("every datasets_MVD entry has a recognised summary-stat format", {
  .check_recognised(datasets_MVD, "datasets_MVD")
})

test_that("datasets_MVD round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_MVD, 2L, "datasets_MVD")
})

# ---------------------------------------------------------------------------
# datasets_EVD (14 entries)
# ---------------------------------------------------------------------------

test_that("datasets_EVD is a named list with 14 entries", {
  expect_type(datasets_EVD, "list")
  expect_equal(length(datasets_EVD), 14L)
})

test_that("every datasets_EVD entry has a recognised summary-stat format", {
  .check_recognised(datasets_EVD, "datasets_EVD")
})

test_that("datasets_EVD round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_EVD, 14L, "datasets_EVD")
})

# ---------------------------------------------------------------------------
# datasets_SARS (18 entries)
# ---------------------------------------------------------------------------

test_that("datasets_SARS is a named list with 18 entries", {
  expect_type(datasets_SARS, "list")
  expect_equal(length(datasets_SARS), 18L)
})

test_that("every datasets_SARS entry has a recognised summary-stat format", {
  .check_recognised(datasets_SARS, "datasets_SARS")
})

test_that("datasets_SARS round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_SARS, 18L, "datasets_SARS")
})

# ---------------------------------------------------------------------------
# datasets_MERS (8 entries)
# ---------------------------------------------------------------------------

test_that("datasets_MERS is a named list with 8 entries", {
  expect_type(datasets_MERS, "list")
  expect_equal(length(datasets_MERS), 8L)
})

test_that("every datasets_MERS entry has a recognised summary-stat format", {
  .check_recognised(datasets_MERS, "datasets_MERS")
})

test_that("datasets_MERS round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_MERS, 8L, "datasets_MERS")
})

# ---------------------------------------------------------------------------
# datasets_Lassa (7 entries)
# ---------------------------------------------------------------------------

test_that("datasets_Lassa is a named list with 7 entries", {
  expect_type(datasets_Lassa, "list")
  expect_equal(length(datasets_Lassa), 7L)
})

test_that("every datasets_Lassa entry has a recognised summary-stat format", {
  .check_recognised(datasets_Lassa, "datasets_Lassa")
})

test_that("datasets_Lassa round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_Lassa, 7L, "datasets_Lassa")
})

# ---------------------------------------------------------------------------
# datasets_Measles (16 entries)
# ---------------------------------------------------------------------------

test_that("datasets_Measles is a named list with 16 entries", {
  expect_type(datasets_Measles, "list")
  expect_equal(length(datasets_Measles), 16L)
})

test_that("every datasets_Measles entry has a recognised summary-stat format", {
  .check_recognised(datasets_Measles, "datasets_Measles")
})

test_that("datasets_Measles round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_Measles, 16L, "datasets_Measles")
})

# ---------------------------------------------------------------------------
# datasets_Mpox (23 entries)
# ---------------------------------------------------------------------------

test_that("datasets_Mpox is a named list with 23 entries", {
  expect_type(datasets_Mpox, "list")
  expect_equal(length(datasets_Mpox), 23L)
})

test_that("every datasets_Mpox entry has a recognised summary-stat format", {
  .check_recognised(datasets_Mpox, "datasets_Mpox")
})

test_that("datasets_Mpox round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_Mpox, 23L, "datasets_Mpox")
})

# ---------------------------------------------------------------------------
# datasets_Cholera (15 entries)
# ---------------------------------------------------------------------------

test_that("datasets_Cholera is a named list with 15 entries", {
  expect_type(datasets_Cholera, "list")
  expect_equal(length(datasets_Cholera), 15L)
})

test_that("every datasets_Cholera entry has a recognised summary-stat format", {
  .check_recognised(datasets_Cholera, "datasets_Cholera")
})

test_that("datasets_Cholera round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_Cholera, 15L, "datasets_Cholera")
})

# ---------------------------------------------------------------------------
# datasets_RVF (3 entries)
# ---------------------------------------------------------------------------

test_that("datasets_RVF is a named list with 3 entries", {
  expect_type(datasets_RVF, "list")
  expect_equal(length(datasets_RVF), 3L)
})

test_that("every datasets_RVF entry has a recognised summary-stat format", {
  .check_recognised(datasets_RVF, "datasets_RVF")
})

test_that("datasets_RVF round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_RVF, 3L, "datasets_RVF")
})

# ---------------------------------------------------------------------------
# datasets_CCHF (6 entries)
# ---------------------------------------------------------------------------

test_that("datasets_CCHF is a named list with 6 entries", {
  expect_type(datasets_CCHF, "list")
  expect_equal(length(datasets_CCHF), 6L)
})

test_that("every datasets_CCHF entry has a recognised summary-stat format", {
  .check_recognised(datasets_CCHF, "datasets_CCHF")
})

test_that("datasets_CCHF round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_CCHF, 6L, "datasets_CCHF")
})

# ---------------------------------------------------------------------------
# datasets_COVID_19 (69 entries)
# ---------------------------------------------------------------------------

test_that("datasets_COVID_19 is a named list with 69 entries", {
  expect_type(datasets_COVID_19, "list")
  expect_equal(length(datasets_COVID_19), 69L)
})

test_that("every datasets_COVID_19 entry has a recognised summary-stat format", {
  .check_recognised(datasets_COVID_19, "datasets_COVID_19")
})

test_that("datasets_COVID_19 round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_COVID_19, 69L, "datasets_COVID_19")
})

# ---------------------------------------------------------------------------
# datasets_Dengue (15 entries)
# ---------------------------------------------------------------------------

test_that("datasets_Dengue is a named list with 15 entries", {
  expect_type(datasets_Dengue, "list")
  expect_equal(length(datasets_Dengue), 15L)
})

test_that("every datasets_Dengue entry has a recognised summary-stat format", {
  .check_recognised(datasets_Dengue, "datasets_Dengue")
})

test_that("datasets_Dengue round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_Dengue, 15L, "datasets_Dengue")
})

# ---------------------------------------------------------------------------
# datasets_YFV (3 entries)
# ---------------------------------------------------------------------------

test_that("datasets_YFV is a named list with 3 entries", {
  expect_type(datasets_YFV, "list")
  expect_equal(length(datasets_YFV), 3L)
})

test_that("every datasets_YFV entry has a recognised summary-stat format", {
  .check_recognised(datasets_YFV, "datasets_YFV")
})

test_that("datasets_YFV round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_YFV, 3L, "datasets_YFV")
})

# ---------------------------------------------------------------------------
# datasets_flu (17 entries)
# ---------------------------------------------------------------------------

test_that("datasets_flu is a named list with 17 entries", {
  expect_type(datasets_flu, "list")
  expect_equal(length(datasets_flu), 17L)
})

test_that("every datasets_flu entry has a recognised summary-stat format", {
  .check_recognised(datasets_flu, "datasets_flu")
})

test_that("datasets_flu round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_flu, 17L, "datasets_flu")
})

# ---------------------------------------------------------------------------
# datasets_typhoid (23 entries)
# ---------------------------------------------------------------------------

test_that("datasets_typhoid is a named list with 23 entries", {
  expect_type(datasets_typhoid, "list")
  expect_equal(length(datasets_typhoid), 23L)
})

test_that("every datasets_typhoid entry has a recognised summary-stat format", {
  .check_recognised(datasets_typhoid, "datasets_typhoid")
})

test_that("datasets_typhoid round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_typhoid, 23L, "datasets_typhoid")
})

# ---------------------------------------------------------------------------
# datasets_Smallpox (8 entries)
# ---------------------------------------------------------------------------

test_that("datasets_Smallpox is a named list with 8 entries", {
  expect_type(datasets_Smallpox, "list")
  expect_equal(length(datasets_Smallpox), 8L)
})

test_that("every datasets_Smallpox entry has a recognised summary-stat format", {
  .check_recognised(datasets_Smallpox, "datasets_Smallpox")
})

test_that("datasets_Smallpox round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_Smallpox, 8L, "datasets_Smallpox")
})

# ---------------------------------------------------------------------------
# datasets_Zika (2 entries)
# ---------------------------------------------------------------------------

test_that("datasets_Zika is a named list with 2 entries", {
  expect_type(datasets_Zika, "list")
  expect_equal(length(datasets_Zika), 2L)
})

test_that("every datasets_Zika entry has a recognised summary-stat format", {
  .check_recognised(datasets_Zika, "datasets_Zika")
})

test_that("datasets_Zika round-trips through prepare_stan_data_from_datasets", {
  .round_trip(datasets_Zika, 2L, "datasets_Zika")
})

# ---------------------------------------------------------------------------
# Source fields: all datasets
# ---------------------------------------------------------------------------

test_that("every source field that is present is a non-empty character string", {
  all_ds <- list(
    Nipah    = datasets_Nipah,
    MVD      = datasets_MVD,
    EVD      = datasets_EVD,
    SARS     = datasets_SARS,
    MERS     = datasets_MERS,
    Lassa    = datasets_Lassa,
    Measles  = datasets_Measles,
    Mpox     = datasets_Mpox,
    Cholera  = datasets_Cholera,
    RVF      = datasets_RVF,
    CCHF     = datasets_CCHF,
    COVID_19 = datasets_COVID_19,
    Dengue   = datasets_Dengue,
    YFV      = datasets_YFV,
    flu      = datasets_flu,
    typhoid  = datasets_typhoid,
    Smallpox = datasets_Smallpox,
    Zika     = datasets_Zika
  )
  for (ds_name in names(all_ds)) {
    for (nm in names(all_ds[[ds_name]])) {
      src <- all_ds[[ds_name]][[nm]]$source
      if (!is.null(src)) {
        expect_type(src, "character")
        expect_gt(nchar(src), 0,
                  label = paste(ds_name, nm, "source"))
      }
    }
  }
})

test_that("datasets_typhoid has no exact duplicate datasets", {
  strip <- function(d) d[intersect(names(d), c("freq_value", "freq_lower", "freq_upper", "freq_count",
                                               "median", "Q1", "Q3", "min", "max", "mean", "sd", "n"))]
  expect_false(any(duplicated(lapply(unname(datasets_typhoid), strip))))
})

test_that("Nipah line lists hold the published cases", {
  n <- vapply(datasets_Nipah[c("d5", "d6", "d8")], function(d) sum(d$freq_count), numeric(1))
  expect_equal(unname(n), c(20, 33, 42))
  sd <- prepare_stan_data_from_datasets(datasets_Nipah)
  expect_equal(sum(sd$n_obs), 182)
  expect_equal(as.integer(sd$summary_type), c(1L, 1L, 4L, 1L, 6L, 6L, 4L, 6L, 2L, 4L))
  expect_true(all(sd$resolution == 1))   # half-day window edges are not a finer resolution
  # single-day exposures in Figure S1 give the delays of Figure S2
  single <- function(d) (d$event_lower - d$expo_lower)[d$expo_lower == d$expo_upper]
  expect_equal(sort(unlist(lapply(datasets_Nipah[c("d5", "d6")], single), use.names = FALSE)),
               c(6, 7, 8, 8, 8, 9, 9, 11, 12, 12, 14))
})

test_that(".exposure_days() widens windows but not single days, and stops at onset", {
  d <- .exposure_days(first = c(1, 3, 2), last = c(4, 3, 9), onset = c(8, 9, 9))
  expect_equal(d$expo_lower, c(0.5, 3, 1.5))
  expect_equal(d$expo_upper, c(4.5, 3, 9))
  expect_equal(d$event_lower, d$event_upper)
  expect_equal(d$freq_count, rep(1, 3))
})

# ---------------------------------------------------------------------------
# Sensitivity-only datasets
# ---------------------------------------------------------------------------

test_that("sensitivity datasets are complete, usable and kept out of the corpus", {
  corpus <- mget(setdiff(grep("^datasets_", ls(asNamespace("ddsynth")), value = TRUE),
                         "datasets_sensitivity"), envir = asNamespace("ddsynth"))
  for (p in names(datasets_sensitivity)) {
    ds <- datasets_sensitivity[[p]]
    # one paper can report several pathogens, so compare within the pathogen
    own <- corpus[startsWith(tolower(names(corpus)), tolower(paste0("datasets_", p)))]
    expect_gt(length(own), 0)
    corpus_sources <- unlist(lapply(own, function(x) lapply(x, `[[`, "source")))
    .check_recognised(ds, p)
    .round_trip(ds, length(ds), p)
    expect_match(names(ds), "^s[0-9]+$")
    for (d in ds) {
      expect_gt(length(d$sensitivity), 0)
      expect_true(all(d$sensitivity %in% names(.SENSITIVITY_REASONS)))
      expect_true(nzchar(d$note) && nzchar(d$source) && nzchar(d$country))
      expect_false(d$source %in% corpus_sources)
    }
  }
  expect_true(all(vapply(corpus, function(p) all(vapply(p, function(d) is.null(d$sensitivity), TRUE)), TRUE)))
})

test_that("the with_sensitivity analysis is the headline plus the pathogen's entries", {
  head_ds <- datasets_Nipah[c("d1", "d3")]
  expect_named(.with_sensitivity_datasets(head_ds, "Nipah"), c("d1", "d3", "s1", "s2"))
  expect_null(.with_sensitivity_datasets(head_ds, "MVD"))
  expect_null(.with_sensitivity_datasets(NULL, "Nipah"))
  expect_error(.with_sensitivity_datasets(head_ds, "Nipah", list(d1 = head_ds$d1)), "reuse names")
})
